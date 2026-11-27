"""Exact radial recursion in z=(1-x)/2 and an independent finite-s comparison.

Run: python -B check_series.py --order 64
Axis data: alpha(w)=2/(3-w), beta(w)=6(w+2)/(5(w+4)).
Only the rational_jump module is shared with the finite-s calculation.
"""

import argparse
from math import comb
import platform

import mpmath
from mpmath import mp
import sympy
from sympy import QQ
from sympy.polys.rings import ring

from rational_jump import north_axis, rational_factor, south_axis


POLYS, z = ring("z", QQ)
AREA = z * (1 - z)
ZERO = QQ.zero


def rational_series(numerator, denominator, order):
    result = []
    for n in range(order + 1):
        value = QQ(numerator[n]) if n < len(numerator) else ZERO
        for j in range(1, min(n, len(denominator) - 1) + 1):
            value -= denominator[j] * result[n-j]
        result.append(value / denominator[0])
    return result


def polar_solution(ell, source, north):
    # (z(1-z)p')'+ell(ell+1)p = source. Fix p(0) first, then march
    # in angular power k. The last coefficient tests endpoint compatibility.
    top = max(ell, int(source.degree()) if source else 0)
    current = north
    coefficients = {}
    for k in range(top + 1):
        if current:
            coefficients[(k,)] = current
        current = (source.get((k,), ZERO) +
                   (k*(k+1) - ell*(ell+1)) * current) / (k+1)**2
    if current:
        raise ArithmeticError(f"non-terminating regular angular solution at ell={ell}")
    return POLYS.from_dict(coefficients)


class RadialField:
    def __init__(self, base):
        self.values, self.derivatives, self.laplacians = [], [], []
        self.append(base)

    def append(self, poly):
        n = len(self.values)
        angular = poly.diff(z)
        self.values.append(poly)
        self.derivatives.append(angular)
        self.laplacians.append((n+1)*(n+2)*poly + (AREA * angular).diff(z))

    def lower_residual(self, n, difference, gradient_sign):
        lap, radial, angular = POLYS.zero, POLYS.zero, POLYS.zero
        for i in range(1, n):
            j = n-i
            lap += difference[i] * self.laplacians[j]
            radial += (i+1)*(j+1) * self.values[i] * self.values[j]
            angular += self.derivatives[i] * self.derivatives[j]
        return lap + 2 * gradient_sign * (radial + AREA * angular)


def legendre_norm(poly):
    """Exact upper bound on the real interval using |P_l|<=1.

    P_l(1-2z) has coefficient (-1)^k binom(l,k) binom(l+k,k) at z^k.
    """
    if not poly:
        return ZERO
    degree = int(poly.degree())
    work = [poly.get((k,), ZERO) for k in range(degree+1)]
    total = ZERO
    for ell in range(degree, -1, -1):
        weight = work[ell] / ((-1)**ell * comb(2*ell, ell))
        total += abs(weight)
        for k in range(ell + 1):
            work[k] -= weight * ((-1)**k * comb(ell, k) * comb(ell+k, k))
    assert all(c == 0 for c in work)
    return total


def coefficient_run(order):
    u_north = rational_series([20, 5], [20, 17, 6], order)
    v_north = rational_series([0, 2], [3, -1], order)
    u_south = rational_series([20, -5], [20, 7, -6], order)
    v_south = rational_series([0, 2], [3, 5], order)
    u, v = RadialField(POLYS.one), RadialField(POLYS.zero)
    difference = [POLYS.one]
    bounds = []
    for n in range(1, order + 1):
        vn = polar_solution(n+1, -v.lower_residual(n, difference, 1), v_north[n])
        un = polar_solution(n-1, 2*vn - u.lower_residual(n, difference, -1), u_north[n])
        u.append(un)
        v.append(vn)
        difference.append(un-vn)
        assert un.get((0,), ZERO) == u_north[n] and vn.get((0,), ZERO) == v_north[n]
        assert sum(un.values()) == u_south[n] and sum(vn.values()) == v_south[n]
        assert max(un.degree(), vn.degree()) <= n+1
        lower = abs(v_south[n])
        upper = max(legendre_norm(un), legendre_norm(vn))
        assert lower <= upper
        bounds.append((lower, upper))
    return u.values, v.values, bounds


def mp_rational(value):
    return mp.mpf(int(value.numerator)) / int(value.denominator)


def partial_sums(polys, s, x, orders):
    coordinate = (1-x)/2
    value, power, samples = mp.mpf(0), mp.mpf(1), {}
    for n, poly in enumerate(polys):
        coeffs = [mp_rational(poly.get((k,), ZERO))
                  for k in range(int(poly.degree()), -1, -1)] if poly else [mp.mpf(0)]
        value += power * mp.polyval(coeffs, coordinate)
        power *= s
        if n in orders:
            samples[n] = value
    return samples


def finite_s_comparison(u, v, order):
    orders = (8, 16, order)
    cases = [("0.12", "0.85"), ("0.24", "1"), ("0.24", "0.75"), ("0.24", "0.0"),
             ("0.24", "-0.5"), ("0.24", "-0.98"), ("0.24", "-0.999999"),
             ("0.24", "-1"), ("0.30", "-0.999999"), ("0.30", "-1")]
    print(f"\nFinite-s comparisons. Errors are max(|dU|, |dV|); N = {orders}.")
    print(" s      x          U reference        V reference          error N=8    error N=16   error N=last")
    largest_defect, precision_change = mp.mpf(0), mp.mpf(0)
    for s_text, x_text in cases:
        s, x = mp.mpf(s_text), mp.mpf(x_text)
        if x == 1:
            ur, vr = north_axis(s)
        elif x == -1:
            ur, vr = south_axis(s)
        else:
            ur, vr, defect = rational_factor(s, x)
            largest_defect = max(largest_defect, defect)
            with mp.workdps(55):
                low_u, low_v, _ = rational_factor(mp.mpf(s_text), mp.mpf(x_text))
            precision_change = max(precision_change, abs(ur-low_u), abs(vr-low_v))
        us = partial_sums(u, s, x, orders)
        vs = partial_sums(v, s, x, orders)
        errors = [max(abs(us[n]-ur), abs(vs[n]-vr)) for n in orders]
        print(f"{s_text:5} {x_text:10} {float(mp.re(ur)): .12f}  {float(mp.re(vr)): .12f}   " +
              "   ".join(f"{float(e):.3e}" for e in errors))
        # Acceptance tolerance for this test case, using its measured radial
        # scale. The infinite tail bound is not assumed in the radius estimate.
        tolerance = max(mp.mpf("1e-53"), 2 * (s / mp.mpf("0.60"))**(order+1))
        assert errors[-1] < tolerance and errors[-1] < errors[0]
    print("largest 80-digit pole, coset, determinant or reality defect =", mp.nstr(largest_defect, 5))
    print("largest 55-to-80-digit change in either field =", mp.nstr(precision_change, 5))
    assert largest_defect < mp.mpf("1e-55") and precision_change < mp.mpf("1e-35")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=64)
    args = parser.parse_args()
    if args.order < 18:
        parser.error("--order must be at least 18 for the truncation comparisons")
    mp.dps = 80
    print(f"Python {platform.python_version()}, SymPy {sympy.__version__}, mpmath {mpmath.__version__}")
    print("alpha=2/(3-w), beta=6(w+2)/(5(w+4)); exact rational z-Taylor coefficients")
    u, v, bounds = coefficient_run(args.order)
    print(f"Both angular solves terminate, both axes match, degree <= n+1 for n=1..{args.order}.")
    print("Pair sup norm bounds L_n=|V_n(-1)|, B_n=max of the two Legendre l1 norms.")
    print(" n    degU   degV       L_n           B_n         B_n/L_n    B_(n-1)/B_n")
    selected = sorted({1, 2, 4, 8, 12, 16, 18, args.order//2, args.order-4, args.order-2, args.order})
    for n in selected:
        lower, upper = bounds[n-1]
        ratio = "-" if n == 1 else f"{float(bounds[n-2][1]/upper):.9f}"
        print(f"{n:3} {u[n].degree():6} {v[n].degree():6}   {float(lower):.5e}   {float(upper):.5e}" +
              f"   {float(upper/lower):.7f}   {ratio}")
    equal = [n for n, (lower, upper) in enumerate(bounds, 1) if lower == upper]
    print("Orders attaining the exact pair sup norm at the south V endpoint:", equal)
    start = args.order//2
    ratio_fit = (mp_rational(bounds[start-1][1]) / mp_rational(bounds[-1][1]))**(mp.mpf(1)/(args.order-start))
    print(f"Geometric radius estimate from upper envelope n={start}..{args.order}:", mp.nstr(ratio_fit, 12))
    print("Exact south V(s)=2s/(3+5s); its pole gives R_uniform <= 3/5.")
    finite_s_comparison(u, v, args.order)
    print("PASS")


if __name__ == "__main__":
    main()
