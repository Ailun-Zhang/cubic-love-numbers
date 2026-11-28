"""Cartesian checks of the full diagonal family using only polynomial arithmetic.

Run after the A5, B5 and Wolfram calculations listed in the report.
All angular polynomials live in Q[x,y,z,t]. The Laplacian here is the flat
Cartesian one. The solid harmonics are restricted to x^2+y^2+z^2=1.
"""
import json
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path

import sympy as sp


ROOT = Path(__file__).resolve().parent
x, y, z, t, u = sp.symbols("x y z t u", real=True)
GENS = (x, y, z, t)


def poly(expr):
    return sp.Poly(expr, *GENS, domain=sp.QQ)


r2 = poly(x*x + y*y + z*z)


def laplacian(p):
    return sum((p.diff(c).diff(c) for c in (x, y, z)), poly(0))


def project(p, degree, ell):
    """The degree-ell harmonic in the Fischer decomposition of P_degree."""
    assert ell <= degree and (degree-ell) % 2 == 0
    for k in range(1, (degree-ell)//2 + 1):
        p = laplacian(p).mul_ground(sp.Rational(1, 2*k*(2*ell+2*k+1)))
    # Harmonic projection of a degree-ell polynomial after taking the traces.
    result = p
    factor = sp.S.One
    for k in range(1, ell//2 + 1):
        p = laplacian(p)
        factor /= -2*k*(2*ell-2*k+1)
        result += (r2**k * p).mul_ground(factor)
    assert laplacian(result).is_zero
    return result


def real_pair(ell, m):
    """Homogenize e_l0 for m=0 or e_lm+e_l,-m for m>0, in the B basis."""
    dleg = sp.Poly(sp.diff(sp.legendre(ell, u), u, m), u)
    longitudinal = poly(0)
    for (k,), c in dleg.terms():
        longitudinal += poly(c*z**k) * r2**((ell-m-k)//2)
    transverse = (x+sp.I*y)**m + (x-sp.I*y)**m if m else 1
    return poly(sp.expand(transverse)) * longitudinal


def pole(p):
    return p.as_expr().subs({x: 0, y: 0, z: 1})


def fit(terms, target):
    # The triaxial t=0 and axisymmetric t=1 pole constraints fix both
    # constants. The returned result is checked again at every point and t.
    matrix = sp.Matrix([[pole(h).subs(t, s) for h in terms] for s in (0, 1)])
    assert matrix.det() != 0
    coeff = list(matrix.inv() * sp.Matrix([pole(target).subs(t, s) for s in (0, 1)]))
    assert sum((h.mul_ground(c) for h, c in zip(terms, coeff)), poly(0)) == target
    return coeff


def read_b(tag):
    data = json.loads((ROOT/"B5"/(tag+".json")).read_text(encoding="utf-8"))
    assert all(data["solvable_without_logs_levels_1_to_4"])
    return data


def check_b_modes(data, ell):
    """Reconstruct a real, reflection-even B field and check its invariant."""
    def parse(modes, m):
        return sp.sympify(modes.get(f"{ell},{m}", "0"), locals={"t": t})

    field = poly(0)
    for m in range(ell+1):
        val = parse(data["lambda"],m)
        assert sp.expand(val-parse(data["lambda"],-m)) == 0
        for h in (m,-m):
            assert sp.expand(parse(data["F2"],h)+24*val) == 0
        if m % 2:
            assert val == 0
        else:
            field += poly(val)*real_pair(ell,m)
    return field


def check_electric_gauge():
    chart_z, chart_w = sp.symbols("z w")
    jet = json.loads((ROOT/"B5"/"jet_tsymbolic_m0.json").read_text(encoding="utf-8"))
    def field(name):
        row = jet["levels"][name][1]
        return sp.sympify(row["p"])/(1+chart_z*chart_w)**row["K"]
    assert field("Hz") == field("Hw") == 0
    assert sp.cancel(field("Bz") - sp.diff(field("a"),chart_z)) == 0
    assert sp.cancel(field("Bw") - sp.diff(field("a"),chart_w)) == 0


def main():
    wl = json.loads((ROOT/"wolfram_quadrupole.json").read_text())
    angular = json.loads((ROOT/"A5"/"recoupling.json").read_text())
    factored = json.loads((ROOT/"A5"/"diagonal.json").read_text())["L"]
    assert wl["axis_all_components_zero"]
    b_family = read_b("tsymbolic_m0")
    b_triaxial = read_b("t0_m0")
    b_rn_monopole = read_b("t0_m-1")
    check_electric_gauge()
    eigenvalues = (1, t, -1-t)
    i2 = sum(e**2 for e in eigenvalues)
    i3 = sum(e**3 for e in eigenvalues)
    f = poly(sum(e*n**2 for e, n in zip(eigenvalues, (x, y, z))))
    b = poly(sum((e**2-i2/3)*n**2 for e, n in zip(eigenvalues, (x, y, z))))
    h2 = project(f**2, 4, 2)
    assert h2 == b.mul_ground(sp.Rational(4,7))
    discr = (t-1)*(t+2)*(2*t+1)
    weights = [sum(c) for c in combinations_with_replacement(range(-2,3),5)]
    result = {}
    for ell in (4, 6):
        mult = weights.count(ell) - weights.count(ell+1)
        assert mult == 2
        label = str(ell)
        cf = [sp.Rational(s) for s in angular[label]["coefficients"]]
        assert cf == [sp.Rational(s) for s in wl["projection_coefficients"][label]]
        products = (project(f**5,10,ell), project(f*h2**2,6,ell))
        target = sum((p.mul_ground(c) for p, c in zip(products, cf)), poly(0))
        if ell == 4:
            stf = (poly(i2)*project(f*b,4,4), poly(i3)*project(f**2,4,4))
            names = ["I2 Pi4(Q B)", "I3 Pi4(Q^2)"]
        else:
            stf = (project(f*b**2,6,6), poly(i2)*project(f**3,6,6))
            names = ["Pi6(Q B^2)", "I2 Pi6(Q^3)"]
        stf_coeff = fit(stf, target)
        assert fit(products, target) == cf
        # Reconstruct the complete field from the independently integrated
        # lower-jet sources. This comparison is symbolically all-angle/all-t.
        from_wl = poly(0)
        shape = factored[label]
        b_list = shape["B_m_divided_by_constant_and_common_factor"]
        for m in range(0,ell+1,2):
            val = sp.sympify(wl["a"][label][str(m)], locals={"t":t})
            angular_norm = sp.Rational(factorial(ell), factorial(ell+m))
            b_m = sp.sympify(b_list[str(m)], locals={"t": t})
            assert sp.expand(val - sp.Rational(shape["common_constant"])*discr*b_m*angular_norm) == 0
            from_wl += poly(val)*real_pair(ell,m)
        assert from_wl == target
        assert check_b_modes(b_family, ell) == target
        assert check_b_modes(b_triaxial, ell) == poly(target.as_expr().subs(t,0))
        # Extra U=-1 run distinguishes the full RN monopole from U=0.
        rn_target = target
        if ell == 4:
            extra = (project(f**4,8,4).mul_ground(sp.Rational(12376,10125))
                     - project(h2**2,4,4).mul_ground(sp.Rational(396508,37125)))
            rn_target = target - extra
        assert check_b_modes(b_rn_monopole,ell) == poly(rn_target.as_expr().subs(t,0))
        diag = [sp.factor(target.as_expr().subs(dict(zip((x,y,z), vec))))
                for vec in ((1,0,0),(0,1,0),(0,0,1))]
        pole_multiplier = sp.cancel(diag[0]/(discr*(2*t+1)))
        assert isinstance(pole_multiplier, sp.Rational) and pole_multiplier != 0
        # Equating the complete solid harmonic to zero gives the gcd of
        # its Cartesian coefficients as polynomials in t.
        angular_coeffs = sp.Poly(target.as_expr(),x,y,z).coeffs()
        angular_gcd = sp.Poly(sp.gcd_list(angular_coeffs),t).monic().as_expr()
        assert sp.expand(angular_gcd-discr/2) == 0
        result[label] = {
            "weight_multiplicities": [weights.count(ell),weights.count(ell+1)],
            "number_of_covariants": mult,
            "tensor_basis": names, "tensor_coefficients": list(map(str,stf_coeff)),
            "principal_axis_values_q1": list(map(str,diag)),
            "first_axis_constant": str(pole_multiplier),
            "monic_gcd_for_shape_zeros": str(sp.factor(angular_gcd)),
            "all_angular_coefficients_match_Wolfram_sources": True,
            "all_angular_coefficients_match_second_solver_for_symbolic_t": True,
            "t0_checks_at_U_zero_and_minus_one": True,
        }
    invariant_at_e1 = -24*sum(sp.Rational(result[l]["first_axis_constant"]) for l in ("4","6"))
    assert invariant_at_e1 == sp.Rational(248384512,22297275)
    result["invariant_at_first_axis_divided_by_q5_delta_2t_plus_1"] = str(invariant_at_e1)
    result["electric_gauge_horizon_check"] = "F_rA = partial_A Q in both stereographic directions"
    path = ROOT/"cartesian_quadrupole.json"
    path.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
