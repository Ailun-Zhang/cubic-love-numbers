"""Exact seed-stripped factorization and independent Weyl equations for axial RN tides.

Run with Python 3 and SymPy: python -B check_factorization.py --order 6 --ell-max 5
Every key is a monomial in INDEPENDENT axis amplitudes. The univariate ring is
Z[z], z=(1-x)/2. The Laurent loop variable is y=rho*tau/(2s). For efficiency
we store its coefficient at weight w, amplitude degree k, multiplied by
y**(w+k), in the ordinary ring Z[y,z]. This shift adds under multiplication.
The powers of s are tracked by w and the row/column offsets below.
"""

import argparse
import sys
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb

import sympy
from sympy import ZZ
from sympy.polys.rings import ring


loop, y, z = ring("y,z", ZZ)
angle, t = ring("z", ZZ)
Knum = z * (1 - z) + (1 - 2*z)*y - y**2  # y W/s
A = y + z                                 # W alpha
area = t*(1-t)
x = 1-2*t
offset = (0, -1, 1, 0)                     # physical M_ij = s**(w+offset) times polynomial


def zero_matrix(R):
    return (R.zero,) * 4


def identity(R):
    return (R.one, R.zero, R.zero, R.one)


def add(a, b):
    return tuple(i+j for i, j in zip(a, b))


def subtract(a, b):
    return tuple(i-j for i, j in zip(a, b))


def multiply(a, b):
    return (a[0]*b[0] + a[1]*b[2], a[0]*b[1] + a[1]*b[3],
            a[2]*b[0] + a[3]*b[2], a[2]*b[1] + a[3]*b[3])


def adjugate(a):
    return (a[3], -a[1], -a[2], a[0])


def trace_product(a, b):
    return a[0]*b[0] + a[1]*b[2] + a[2]*b[1] + a[3]*b[3]


def radial(a, weight):
    """Euler derivative of the physical matrix, including the restored powers of s."""
    return tuple((weight+j)*entry for j, entry in zip(offset, a))


def angular(a):
    return tuple(entry.diff(t) for entry in a)


def partitions(key):
    """All ordered factorizations of a commutative monomial, each exactly once."""
    counts = Counter(key)
    for powers in product(*(range(n+1) for n in counts.values())):
        left, right = [], []
        for (i, n), m in zip(counts.items(), powers):
            left.extend([i]*m)
            right.extend([i]*(n-m))
        yield tuple(left), tuple(right)


@lru_cache(maxsize=None)
def padded_power(power, pad):
    # y**pad * (W/s)**power. Every entry of the cleared jump obeys power <= pad.
    assert 0 <= power <= pad
    return y**(pad-power) * Knum**power


def jump_terms(modes):
    """Coefficients of the numerator J and denominator d of the stripped jump.

    B=sum b K**w, Q=sum a K**w, K=W/s, with each amplitude carrying s**w.
    The scalar denominator d=1-Q-BQ. The numerator has degree at most two.
    """
    terms = {}
    for i, (tower, ell, w) in enumerate(modes):
        pad = w+1
        km = padded_power(w-1, pad)
        if tower == "b":
            terms[i,] = ((loop.zero, -2*km, loop.zero, loop.zero), loop.zero)
        else:
            k = padded_power(w, pad)
            terms[i,] = (((4*A-3)*k, 2*(2*A-1)**2*km,
                          -2*padded_power(w+1, pad), (1-4*A)*k), -k)
    for i, (tower_i, _, wi) in enumerate(modes):
        for j, (tower_j, _, wj) in enumerate(modes):
            if tower_i == "b" and tower_j == "a":
                w = wi+wj
                k = padded_power(w, w+2)
                terms[tuple(sorted((i, j)))] = (
                    (k, 2*padded_power(w-1, w+2), loop.zero, k), -k)
    return terms


def spectral_split(matrix, pad):
    """R = U-V with U nonpositive in y and V strictly positive at this order."""
    upper, lower, constants = [], [], []
    for entry in matrix:
        nonpositive, positive, constant = {}, {}, {}
        for (j, n), value in entry.items():
            if j > pad:
                positive[j, n] = -value
            else:
                nonpositive[j, n] = value
                if j == pad:
                    constant[n,] = value
        lower.append(loop.from_dict(nonpositive))
        upper.append(loop.from_dict(positive))
        constants.append(angle.from_dict(constant))
    return tuple(lower), tuple(upper), tuple(constants)


def factor(modes, max_order):
    # J V = d U, i.e. dressed monodromy = U V^{-1}. V(0)=I.
    jump = jump_terms(modes)
    outside = {(): identity(loop)}
    inverse_inside = {(): identity(loop)}
    seed = (angle.one, -2*angle.one, angle.zero, angle.one)
    physical = {(): seed}
    weights = {(): 0}
    for degree in range(1, max_order+1):
        count = 0
        for key in combinations_with_replacement(range(len(modes)), degree):
            w = sum(modes[i][2] for i in key)
            weights[key] = w
            known_left, known_right = zero_matrix(loop), zero_matrix(loop)
            for left, right in partitions(key):
                if left in jump:
                    num, den = jump[left]
                    known_left = add(known_left, multiply(num, inverse_inside[right]))
                    if den:
                        known_right = add(known_right, tuple(den*v for v in outside[right]))
            u, v, constant = spectral_split(subtract(known_left, known_right), w+degree)
            assert add(known_left, v) == add(known_right, u), ("jump identity", key)
            if degree < max_order:
                outside[key], inverse_inside[key] = u, v
            physical[key] = multiply(seed, constant)
            count += 1
        assert count == comb(len(modes)+degree-1, degree)
        print(f"degree {degree}: J V = d U, {count} monomials", flush=True)
    return physical, weights


def fields(matrix, weights, modes):
    """Recover s*h, q/s and compare with the prescribed north-axis data."""
    h, q = {}, {}
    common = {}
    for key, m in matrix.items():
        assert m[0] == m[3], ("coset symmetry", key)
        for entry in (m[0] + int(not key), m[1], m[2]):
            assert all(c % 2 == 0 for c in entry.values())
        common[key] = (m[0] + int(not key)).quo_ground(2)
        hk, qk = (-m[1]).quo_ground(2), (-m[2]).quo_ground(2)
        for left, right in partitions(key):
            if left:
                hk -= common[left]*h[right]
                qk -= common[left]*q[right]
        h[key], q[key] = hk, qk
        b = len(key) == 1 and modes[key[0]][0] == "b"
        a = len(key) == 1 and modes[key[0]][0] == "a"
        assert hk.get((0,), 0) == int(not key or b), ("h north", key)
        assert qk.get((0,), 0) == int(a), ("q north", key)
        if key:
            assert weights[key] >= len(key)
    return h, q


def check_south_axis(matrix, modes):
    """At z=1, (I+N) M_axis(-s) (I+N) is the scaled physical matrix.

    Evaluate the original monodromy at K=-1 and clear its scalar denominator.
    These expressions are independent of the spectral projections.
    """
    seed = (1, -2, 0, 1)
    denominator = {(): 1}
    raw_numerator = {(): (1, 2, 0, 1)}
    for i, (tower, _, w) in enumerate(modes):
        sign = (-1)**w
        if tower == "b":
            raw_numerator[i,] = (0, 2*sign, 0, 0)
        else:
            denominator[i,] = -sign
            raw_numerator[i,] = (sign, 0, 2*sign, sign)
    for i, (tower_i, _, wi) in enumerate(modes):
        for j, (tower_j, _, wj) in enumerate(modes):
            if tower_i == "b" and tower_j == "a":
                key = tuple(sorted((i, j)))
                sign = (-1)**(wi+wj)
                denominator[key] = -sign
                raw_numerator[key] = (sign, 0, 0, sign)
    south = {k: tuple(sum(p.values()) for p in m) for k, m in matrix.items()}
    zeros = (0, 0, 0, 0)
    for key in matrix:
        lhs = zeros
        for left, right in partitions(key):
            if left in denominator:
                lhs = add(lhs, tuple(denominator[left]*v for v in south[right]))
        rhs = multiply(multiply(seed, raw_numerator.get(key, zeros)), seed)
        assert lhs == rhs, ("south-axis branch", key)


def check_equations(matrix, weights, keys, control=False):
    """Evaluate div(M^{-1} grad M), det M, both Weyl quadratures.

    The trace identity 2 f_AB = -tr[(partial_A adj M)(partial_B M)]
    uses det M=1, tested independently. D=s partial_s and t=(1-x)/2.
    """
    inv = {k: adjugate(m) for k, m in matrix.items()}
    dm = {k: radial(m, weights[k]) for k, m in matrix.items()}
    tm = {k: angular(m) for k, m in matrix.items()}
    di = {k: radial(m, weights[k]) for k, m in inv.items()}
    ti = {k: angular(m) for k, m in inv.items()}
    twice_dkappa = {}
    for key in keys:
        weight = weights[key]
        det = angle.zero
        jd = jt = zero_matrix(angle)
        fdd = fdt = ftt = angle.zero  # twice the covariant stress components
        for left, right in partitions(key):
            m, n = matrix[left], matrix[right]
            det += m[0]*n[3]-m[1]*n[2]
            jd = add(jd, multiply(inv[left], dm[right]))
            jt = add(jt, multiply(inv[left], tm[right]))
            fdd -= trace_product(di[left], dm[right])
            fdt -= trace_product(di[left], tm[right])
            ftt -= trace_product(ti[left], tm[right])
        assert det == int(not key), ("determinant", key)
        residual = tuple((weight+j+1)*d + (area*g).diff(t)
                         for j, d, g in zip(offset, jd, jt))
        if control:
            return residual
        assert residual == zero_matrix(angle), ("field equations", key, residual)
        stress = fdd - area*ftt
        kd = 4*area*(stress + x*fdt)
        kt = -2*x*stress + 8*area*fdt
        assert kd.diff(t) == weight*kt, ("angular quadrature", key)
        assert not kd.get((0,), 0) and sum(kd.values()) == 0, ("axis kappa", key)
        if not key:
            assert not kd and not kt, "background Weyl quadrature"
        twice_dkappa[key] = kd
    return twice_dkappa


def evaluate(poly, numerator, denominator):
    from fractions import Fraction
    point = Fraction(numerator, denominator)
    return sum((int(c)*point**j for (j,), c in poly.items()), Fraction())


def report_witness(key, modes, weights, h, q, kappa_d):
    print("Mixed witness", "*".join(f"{modes[i][0]}{modes[i][1]}" for i in key),
          "w =", weights[key])
    for label, znum in [("north x=1/2", 1), ("equator x=0", 2), ("south x=-1/2", 3)]:
        print(label, "H, Q, K =", evaluate(h[key], znum, 4), evaluate(q[key], znum, 4),
              evaluate(kappa_d[key], znum, 4)/(2*weights[key]))


def run(order, ell_max):
    modes = [("b", j, j+1) for j in range(ell_max+1)]
    modes += [("a", j, j-1) for j in range(2, ell_max+1)]
    print(f"Python {sys.version.split()[0]}, SymPy {sympy.__version__}")
    print("Independent axes:", " ".join(f"{tower}{ell}" for tower, ell, _ in modes))
    print("Working exactly over Z[y,z] and Z[z]; z=(1-x)/2. No interpolation or sampled parameters.")
    matrix, weights = factor(modes, order)
    h, q = fields(matrix, weights, modes)
    check_south_axis(matrix, modes)
    print("Recovered the prescribed north axis and the conjugated south-axis matrix at every monomial.",
          flush=True)
    kappa_d = check_equations(matrix, weights, matrix)
    arg = 1-2*sympy.Symbol("z")
    p = [angle.from_expr(sympy.legendre(j, arg).expand()) for j in range(ell_max+1)]
    for i, (tower, ell, weight) in enumerate(modes):
        hk, qk = h[i,], q[i,]
        if tower == "a":
            assert qk == p[ell] and (2*ell-1)*hk == p[ell]-p[ell-2]
        else:
            assert hk == p[ell] and not qk
        if weight == 1:
            assert 2*kappa_d[i,] + 8*(hk+qk) == 8
    print("All linear Legendre profiles match both towers; c[-1] = 8*(a2+b0).")
    print("k  tested  nonzero(sh,q/s,kappa)  weight(min,max)  max angular degree(sh,q/s,kappa)")
    for degree in range(order+1):
        keys = [k for k in matrix if len(k) == degree]
        counts = [sum(bool(field[k]) for k in keys) for field in (h, q, kappa_d)]
        degrees = [max((int(field[k].degree(t)) for k in keys if field[k]), default=-1)
                   for field in (h, q, kappa_d)]
        ws = [weights[k] for k in keys]
        print(degree, len(keys), counts, (min(ws), max(ws)), degrees)
    print("All four matrix divergences, det(M)-1, diagonal difference, both quadratures"
          " and axis-data residuals vanish identically, including the background.")
    print("Powers for a weight w monomial: h=s^(w-1)H(z), q=s^(w+1)Q(z),"
          " kappa=s^w K(z) for w>0. The coefficient ring contains no logarithms.")
    # A nonzero highest-order mixed field, sampled only AFTER the polynomial identities.
    for degree in sorted({min(5, order), order}):
        mixed = next((k for k in reversed(matrix) if len(k) == degree and h[k] and q[k]
                      and kappa_d[k] and len({modes[i][0] for i in k}) == 2), None)
        if mixed is not None:
            report_witness(mixed, modes, weights, h, q, kappa_d)
    digest = sha256()
    for key in matrix:
        for field in (h, q, kappa_d):
            digest.update(str((key, sorted(field[key].items()))).encode("ascii"))
    print("SHA-256 of ordered (sh, q/s, 2Dkappa) polynomial coefficients:", digest.hexdigest())
    # Change the upper-right field at the last order by z; it leaves north-axis data intact.
    key = (ell_max,)*order
    matrix[key] = add(matrix[key], (angle.zero, t, angle.zero, angle.zero))
    residual = check_equations(matrix, weights, [key], control=True)
    w = weights[key]
    expected = (w*(w-1)-2)*t+1
    assert residual == (angle.zero, expected, angle.zero, angle.zero)
    print("Negative control: adding z to M12 of the highest-weight pure b monomial gives",
          residual[1], "in divergence[1,2], as predicted.")
    print("PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, default=6)
    parser.add_argument("--ell-max", type=int, default=5)
    args = parser.parse_args()
    if not __debug__ or args.order < 1 or args.ell_max < 2:
        parser.error("run without -O, with order >= 1 and ell-max >= 2")
    run(args.order, args.ell_max)
