"""Compute and verify the level-five static Einstein–Maxwell jet exactly.

Run from the task directory with ``python -B A5/run_level5.py``. The inputs
are imported read-only. All output paths are relative to this file. The
universal run retains all free data to allow multihomogeneous specialization
and an independent coordinate substitution for the cubic part as well.
"""
from collections import Counter
import json
from math import comb, factorial
from pathlib import Path
import sys

import sympy as sp

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / 'non_axisymmetric' / 'implementation_a'
sys.path.insert(0, str(SOURCE))

import chart_check as chart
import projection_check as elimination
import solve
from sphere import ZERO, factors, from_zero, labels, seed, split_scalar


def save(name, data):
    (HERE / name).write_text(json.dumps(data, indent=2), encoding='utf8')


def pure_q(poly):
    """Restrict to the five independent components of the (w,l)=(1,2) seed."""
    return type(poly)({k: v for k, v in poly.d.items()
                       if all(not i or labels[i][:2] == (1, 2) for i, e in factors(k))}, poly.den)


def compact_recoupling(logs):
    q = seed(1, 2)
    hh = split_scalar(q*q, 4)[2]
    q5 = (q*q)*(q*q)*q
    p = split_scalar(q5, 10)
    r = split_scalar(q*hh*hh, 6)
    result = {}
    for ell in (4, 6):
        goal = pure_q(elimination.decode(logs['5'][str(ell)]['1']['0']))
        bases = (p[ell], r[ell])
        keys = sorted(set(goal.d).union(*(b.d for b in bases)))
        matrix = sp.Matrix([[sp.Rational(b.d.get(k, 0), b.den) for b in bases] for k in keys])
        vector = sp.Matrix([sp.Rational(goal.d.get(k, 0), goal.den) for k in keys])
        coefficients, parameters = matrix.gauss_jordan_solve(vector)
        assert parameters.rows == 0 and matrix * coefficients == vector
        for m in range(-ell, ell+1):
            left = pure_q(elimination.decode(logs['5'][str(ell)]['1'][str(m)]))
            right = sum((from_zero(b, ell, m).scale(int(c.p), int(c.q)) for b,c in zip(bases, coefficients)), ZERO)
            assert not (left - right), (ell, m)
        result[ell] = {'basis': ['Pi_L(Q^5)', 'Pi_L(Q Pi_2(Q^2)^2)'],
                       'coefficients': list(map(str, coefficients)), 'matrix_rank': matrix.rank(),
                       'verified_magnetic_components': 2*ell + 1,
                       'm0_polynomial_north_all_seeds': solve.encode_component(goal)}
    return result


def diagonal_report(logs):
    """Factor all magnetic components and verify their real-harmonic normalization."""
    t, s, z = sp.symbols('t s z', real=True)
    delta = (t-1)*(t+2)*(2*t+1)
    # At the north pole the tangent eigenvalues are 1,t and the normal
    # eigenvalue is -1-t. The components refer to the rational Wigner basis.
    q = {-2: 1-t, -1: 0, 0: -1-t, 1: 0, 2: 1-t}
    result = {}
    for ell in (4,6):
        fields = {}
        for m in range(-ell,ell+1):
            mode = logs['5'][str(ell)]['1'][str(m)]
            value = sum(coef*sp.prod(q[h]**power for w,j,h,power in mult)
                        for coef,mult in mode['terms'] if all((w,j)==(1,2) for w,j,h,power in mult))
            fields[m] = sp.factor(sp.sympify(value) / mode['denominator'])
        assert all(fields[m] == fields[-m] and (m%2 == 0 or fields[m] == 0) for m in fields)
        constant = sp.cancel(fields[0]/(delta*(t**2-1)))
        assert constant.is_Rational and constant != 0
        angular = {}
        for m in range(0,ell+1,2):
            # For x=sqrt(s) exp(-i phi), y=conjugate(x), the spin-ell
            # rotation polynomial has coefficient x^m times this sum,
            # divided by (1+s)^ell. This verifies the conversion into
            # Condon–Shortley associated Legendre polynomials on the sphere.
            spin = sum((-1)**h*comb(ell,h+m)*comb(ell,h)*s**h for h in range(ell-m+1))
            legendre = (1-z**2)**(m//2)*sp.diff(sp.legendre(ell,z),z,m)
            legendre = legendre.subs(z, (1-s)/(1+s))
            ratio = sp.Rational(factorial(ell),factorial(ell+m))
            assert sp.cancel(legendre*ratio*(1+s)**ell/s**(m//2)-spin) == 0
            angular[m] = str(sp.factor(fields[m]/(delta*constant)))
        # Evaluate the associated Legendre series at e1 (theta=pi/2,phi=0).
        principal = sum((1 if m==0 else 2)*sp.Rational(factorial(ell),factorial(ell+m))*
                        fields[m]*sp.assoc_legendre(ell,m,0) for m in range(0,ell+1,2))
        assert sp.factor(principal - constant*delta*(2*t+1)) == 0
        result[ell] = {'common_constant': str(constant), 'common_factor': str(delta),
                       'B_m_divided_by_constant_and_common_factor': angular,
                       'value_at_e1': str(sp.factor(principal)), 'value_at_e3': str(fields[0])}
    save('diagonal.json', {'q_normalization': 'unit; multiply by q^5', 'L':result,
        'field': 'B0 P_L(cos(theta)) + 2 sum_{m=2,4,...} L!/(L+m)! B_m P_L^m(cos(theta)) cos(m phi)',
        'angular_convention': 'finite-spin stereographic rotation checked exactly for each even m',
        'all_roots_in_t': ['-2','-1/2','1']})


def main():
    # The inherited engine is order-parametric. All artifacts are written
    # here with a fresh tag, including the unspecialized jet through level 5.
    solve.ROOT = chart.ROOT = elimination.ROOT = HERE
    solve.run(5, 'full')
    full = chart.readjet('full')
    logs = json.loads((HERE / 'full_logs.json').read_text())
    pure = [[pure_q(c) for c in field] for field in full]
    lower, _ = chart.coordinate_residual([row[:5] + [ZERO] for row in pure], scalar_rows_only=True)
    source = {name: solve.encode_component(lower[name].c[5]) for name in elimination.ROWS}
    save('pure_sources.json', source)
    recomputed = compact_recoupling(logs)
    save('recoupling.json', recomputed)
    diagonal_report(logs)
    print('Recoupling', {l:v['coefficients'] for l,v in recomputed.items()}, flush=True)
    full_residual, full_fsq = chart.coordinate_residual(full)
    counts = {name: sum(len(c.d) for c in residual.c) for name, residual in full_residual.items()}
    assert not any(counts.values()), counts
    pure_residual, pure_fsq = chart.coordinate_residual(pure)
    assert not any(c for row in pure_residual.values() for c in row.c)
    assert all(not (c - pure_q(d)) for c, d in zip(pure_fsq.c, full_fsq.c))
    assert not any((k & 31) for field in pure for c in field[:5] for k in c.d)
    lam = {ell: pure_q(elimination.decode(logs['5'][str(ell)]['1']['0'])) for ell in (4,6)}
    sumlam = sum(lam.values(), ZERO)
    assert not (pure[1][5].logpart(1) - sumlam)
    assert not (pure_fsq.c[5].logpart(1) + 24*sumlam)
    assert all((k & 31) < 2 for field in pure for c in field for k in c.d)
    # Leave all ordinary coefficients intact and remove only the level-5 log.
    no_log = [row[:5] + [row[5].logpart(0)] for row in pure]
    stripped, _ = chart.coordinate_residual(no_log)
    deletion_counts = {name: len(row.c[5].d) for name, row in stripped.items()}
    assert any(deletion_counts.values())
    sectors = {}
    for ell in (4,6):
        goal = elimination.decode(logs['5'][str(ell)]['1']['0'])
        degree = Counter(tuple(sorted(labels[idx][:2] for idx, e in factors(k) for _ in range(e)))
                         for k in goal.d)
        sectors[ell] = {str(s): n for s,n in sorted(degree.items())}
    verify = {'radial_order':5, 'all_ordinary_and_log_coefficients':True,
              'full_coordinate_residual_monomials':counts,
              'pure_Q_invariant_relation':'[r^5 log r] F^2 = -24 (lambda4+lambda6)',
              'pure_Q_lower_levels_log_free':True, 'pure_Q_log_squared_absent':True,
              'pure_Q_deleting_level5_logs_residual_monomials':deletion_counts,
              'nonzero_free_data_types_at_level5_m0':sectors}
    save('coordinate_residual.json', verify)
    # Scalar adjugate checks all magnetic coefficients directly from lower jets.
    elimination.verify('full')
    print('Independent exact coordinate checks passed.', flush=True)


if __name__ == '__main__':
    main()
