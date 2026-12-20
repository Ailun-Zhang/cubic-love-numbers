"""Recover all level-five cubics in the two resonant potential channels.

Run from anywhere with `python -B C5/cubic.py`. All products are pointwise.
The solver's rational Wigner convention is encoded in implementation_a/sphere.py.
A second evaluation builds every basis vector using ordinary stereographic
Taylor derivatives and Lagrange projectors, with no use of the angular ladders.
"""
import json
import sys
from pathlib import Path

import sympy as sp

DIR = Path(__file__).resolve().parent
IMPL = DIR.parents[1] / 'non_axisymmetric' / 'implementation_a'
sys.dont_write_bytecode = True
sys.path.insert(0, str(IMPL))
from audit import axis_check
import chart_check
from chart_check import coordinate_residual, readjet, taylor
from projection_check import decode
from sphere import MASK, ZERO, Poly, factors, labels, seed, split_scalar, variables


SPECIES = {'U': (1, 0), 'Q': (1, 2), 'D': (2, 1), 'O': (2, 3),
           'S': (3, 2), 'T': (3, 4)}
SYMBOL = {v: k for k, v in SPECIES.items()}


def species(k):
    return tuple(sorted(labels[i][:2] for i, e in factors(k) if i for _ in range(e)))


def part(p, condition):
    return Poly({k: v for k, v in p.d.items() if condition(species(k))}, p.den)


def project(p, L, top, chart):
    if not chart:
        return split_scalar(p, top).get(L, ZERO)
    if L > top:
        return ZERO
    eig = L*(L+1)
    for j in range(top+1):
        if j != L:
            h = j*(j+1)
            p = (taylor(p, (1, 1)) + p.scale(h)).scale(1, h-eig)
    return p


def coupled(pair, last, intermediate, L, chart):
    a, b = (SPECIES[s] for s in pair)
    c = SPECIES[last]
    p = project(seed(*a)*seed(*b), intermediate, a[1]+b[1], chart)
    return project(p*seed(*c), L, intermediate+c[1], chart)


def as_matrix(fields, rhs):
    keys = sorted(set(rhs.d).union(*(p.d for p in fields)))
    matrix = sp.Matrix(len(keys), len(fields),
                       lambda i, j: sp.Rational(fields[j].d.get(keys[i], 0), fields[j].den))
    vector = sp.Matrix([sp.Rational(rhs.d.get(k, 0), rhs.den) for k in keys])
    return matrix, vector


def fit(bases, rhs):
    matrix, vector = as_matrix([p for _, p in bases], rhs)
    pivots = matrix.rref()[1]
    independent = matrix[:, list(pivots)]
    answer, params = independent.gauss_jordan_solve(vector)
    assert params.rows == 0 and independent*answer == vector
    return [(bases[i][0], c) for i, c in zip(pivots, answer)], len(pivots)


def scaled(p, c):
    return p.scale(int(c.p), int(c.q))


def packed_modes(raw, L, degree):
    out = {}
    for m, record in raw[str(L)]['1'].items():
        out[int(m)] = part(decode(record), lambda s: len(s) == degree)
    return out


def lift(p, L, m):
    sign = 1 if m >= 0 else -1
    for k in range(abs(m)):
        p = taylor(p, (1, 0) if sign == 1 else (0, 1)).scale(1, sign*(L-k))
    return p


def cubic(raw):
    # In the D O Q sector two pointwise projections of D O do not in general
    # span all three couplings. Include a second coupling order when required.
    coupling_orders = {'QQS': [('QQ', 'S')], 'QQT': [('QQ', 'T')],
                       'QDD': [('DD', 'Q')], 'QDO': [('DO', 'Q'), ('DQ', 'O'), ('QO', 'D')],
                       'QOO': [('OO', 'Q')]}
    output = {}
    for L in (4, 6):
        modes = packed_modes(raw, L, 3)
        recovered = ZERO
        evidence = {}
        for group, orders in coupling_orders.items():
            kinds = tuple(sorted(SPECIES[s] for s in group))
            target = part(modes[0], lambda s: s == kinds)
            bases = []
            for pair, last in orders:
                a, b = (SPECIES[s][1] for s in pair)
                c = SPECIES[last][1]
                for j in range(abs(a-b), a+b+1, 2):
                    if abs(j-c) <= L <= j+c and (j+c+L)%2 == 0:
                        p = coupled(pair, last, j, L, False)
                        assert not (p - coupled(pair, last, j, L, True))
                        if p:
                            bases.append(((pair, last, j), p))
            if not target:
                assert all(not part(f, lambda s: s == kinds) for f in modes.values())
                evidence[group] = {'coefficients': [], 'm0_terms': 0}
                continue
            coefficients, rank = fit(bases, target)
            rebuilt = sum((scaled(coupled(pair, last, j, L, True), c)
                           for (pair, last, j), c in coefficients), ZERO)
            assert not (rebuilt-target)
            recovered += rebuilt
            evidence[group] = {'rank': rank, 'm0_terms': len(target.d),
                               'coefficients': [{'pair': pair, 'last': last, 'j': j, 'c': str(c)}
                                                for (pair, last, j), c in coefficients if c]}
        for m, target in modes.items():
            assert not (lift(recovered, L, m) - target), (L, m)
        axis_check(recovered.withlog(1))
        output[L] = evidence
    return output


def quartic_q(U, q, name, L, chart):
    if name == 'Q^4':
        p = q*q*q*q
        top = 8
    else:
        h2 = project(q*q, 2, 4, chart)
        p = h2*h2
        top = 4
    return U*project(p, L, top, chart)


def monopole_quartic(raw):
    q, U = seed(*SPECIES['Q']), seed(*SPECIES['U'])
    kinds = tuple(sorted(SPECIES[s] for s in 'UQQQQ'))
    out = {}
    for L in (4, 6):
        modes = {int(m): part(decode(v), lambda s: s == kinds) for m, v in raw[str(L)]['1'].items()}
        if not modes[0]:
            assert not any(modes.values())
            out[L] = []
            continue
        bases = [(name, quartic_q(U, q, name, L, False)) for name in ('Q^4', 'Pi2(Q^2)^2')]
        coefficients, rank = fit(bases, modes[0])
        assert rank == 2
        result = sum((scaled(quartic_q(U, q, k, L, True), c) for k, c in coefficients), ZERO)
        assert all(not (lift(result, L, m) - target) for m, target in modes.items())
        axis_check(result.withlog(1))
        out[L] = [{'inside_Pi_L': name, 'c': str(c)} for name, c in coefficients]
    return out


def angular_support(jet):
    # Decompose the actual potential rather than just the two kernel amplitudes.
    # This distinguishes forced logs away from resonance and any log^2 terms.
    a5 = jet[1][5]
    out = {}
    for power in sorted({k & MASK for k in a5.d if k & MASK}):
        for L, p in split_scalar(a5.logpart(power), 10).items():
            set_kinds = {species(k) for k in p.d}
            kinds = sorted(''.join(SYMBOL.get(s, str(s)) for s in ss) for ss in set_kinds)
            out[f'L{L}_log{power}'] = kinds
    return out


def monopole_descendants(jet, f_squared):
    """If U is fixed as part of RN, U times a cubic counts as cubic in tides."""
    U = seed(*SPECIES['U'])
    has_one_U = lambda s: s.count(SPECIES['U']) == 1
    a4 = split_scalar(jet[1][4].logpart(1), 8)
    out = {}
    for name, p5 in [('a', jet[1][5]), ('F_squared', f_squared.c[5])]:
        coeffs = {}
        for L in (3, 5):
            f = part(project(p5.logpart(1), L, 10, False), has_one_U)
            basis = U*a4[L]
            coefficients, rank = fit([('U*lambda_level4', basis)], f)
            assert rank == 1
            c = coefficients[0][1]
            direct = part(project(p5.logpart(1), L, 10, True), has_one_U)
            a4_chart = project(jet[1][4].logpart(1), L, 8, True)
            assert not (direct-scaled(U*a4_chart, c))
            coeffs[L] = str(c)
        out[name] = coeffs
    return out


def run():
    variables(5)
    chart_check.ROOT = IMPL
    raw = json.loads((IMPL/'exact_logs.json').read_bytes())['5']
    jet = [field[:6] for field in readjet()]
    # Independent four-dimensional check in the coordinate representation,
    # including the radial/angular electric field components in the static ansatz.
    residuals, f_squared = coordinate_residual(jet)
    assert len(residuals) == 24 and all(not p for ser in residuals.values() for p in ser.c)
    a_log = jet[1][5].logpart(1)
    f2_log = f_squared.c[5].logpart(1)
    cubic_part = lambda s: len(s) == 3
    pure_quadrupole_part = lambda s: all(j in ((1, 0), (1, 2)) for j in s)
    for restriction in (cubic_part, pure_quadrupole_part):
        assert not (part(f2_log, restriction) + part(a_log, restriction).scale(24))
    # Compare against the freshly solved logs from the parent project when present.
    fresh = DIR.parent/'A5'/'full_logs.json'
    if fresh.exists():
        assert raw == json.loads(fresh.read_bytes())['5']
    result = {'coupling_convention': 'c Pi_L(last Pi_j(pair[0] pair[1]))',
              'cubic': cubic(raw), 'U_times_Q_to_the_fourth': monopole_quartic(raw),
              'full_level5_a_log_support_in_all_free_amplitudes': angular_support(jet),
              'nonresonant_coefficients_multiplying_U_times_level4_lambda_L':
                  monopole_descendants(jet, f_squared),
              'checks': ['independent Newton/ladders and Lagrange/chart projectors',
                         'all exact magnetic-component polynomials',
                         'jointly zonal data after arbitrary inclination',
                         '24 coordinate field and closure equations through n=5, all amplitudes',
                         'F squared cubic and pure U,Q log equals -24 times potential log',
                         *(['regenerated generic n=5 resonant logs equal bundled archive'] if fresh.exists() else [])]}
    (DIR/'cubic.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    run()
