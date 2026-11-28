"""Full stereographic Einstein–Maxwell residual through weight five.

Consumes the exported jet, treats log(r) as a formal variable L, and checks
polynomial identities in z, w, L and (for a symbolic jet) t without collocation.
Run e.g. python -B B5/residuals.py tsymbolic_m0 after B5/run.py.
"""
import argparse
import json
import sys
import time
from pathlib import Path

import sympy as sp

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'non_axisymmetric/implementation_b'))
import gnc_nonaxis as G
from first_variation import keep_linear_amplitude


def radial_derivative(ser):
    """d/dr [r^(i+off) p(L) J^K], with L'=1/r and J=1/(1+zw)."""
    if ser.iszero():
        return G.Ser(ser.k)
    return G.Ser(ser.k, ser.off-1, [
        G.SF((i+ser.off)*s.p + s.p.diff(G.PARS['L']), s.K)
        for i, s in enumerate(ser.c)
    ])


def check(tag):
    start = time.perf_counter()
    jet = json.loads((HERE / ('jet_'+tag+'.json')).read_text(encoding='utf-8'))
    summary = json.loads((HERE / (tag+'.json')).read_text(encoding='utf-8'))
    parameters = summary.get('parameters', ['t'] if summary['t'] == 'symbolic' else [])
    G.init(['L'] + parameters)
    G._mk_consts()
    if summary.get('quotient_by_square'):
        keep_linear_amplitude(G, summary['quotient_by_square'])
    G.Ser.dr = radial_derivative
    context = G.Ctx(5)

    def parse(s):
        return G.R.from_expr(sp.sympify(s))

    def coef(d):
        return G.SF(parse(d['p']), d['K'])

    regular = {f: [coef(d) for d in jet['levels'][f]] for f in G.FIELDS}
    logarithm = {f: coef(jet['log'][f]) for f in G.FIELDS}
    lams = {(int(lm.split(',')[0]), int(lm.split(',')[1])): parse(c)
            for lm, c in summary['lambda'].items()}
    lam = G.from_harmonics(lams)
    assert (lam - logarithm['a']).norm().iszero()
    report = {'input': 'jet_'+tag+'.json', 'quotient_by_square': summary.get('quotient_by_square'),
              'field_equation_components': {},
              'regular_free_a': {}, 'F2_log_minus_minus24lambda': None,
              'remove_logs_nonzero_level5_components': []}

    for use_log in [True, False]:
        fields = {}
        for f in G.FIELDS:
            c = regular[f].copy()
            if use_log:
                c[5] += logarithm[f]*G.PARS['L']
            fields[f] = G.Ser(context, G.OFF[f], c)
        equations, f2 = G.field_equations(context, *(fields[f] for f in G.FIELDS))
        for name, residual in equations.items():
            nonzero = [j for j, c in enumerate(residual.c) if not c.iszero()]
            if use_log:
                assert not nonzero, (name, nonzero)
                report['field_equation_components'][name] = 'zero at all weights 0..5'
            else:
                assert set(nonzero) <= {5}, (name, nonzero)
                if nonzero:
                    report['remove_logs_nonzero_level5_components'].append(name)
        if use_log:
            L = G.PARS['L']
            slope = G.SF(f2.c[5].p.diff(L), f2.c[5].K)
            assert (slope + 24*lam).norm().iszero()
            report['F2_log_minus_minus24lambda'] = 0
    assert bool(report['remove_logs_nonzero_level5_components']) == (not lam.iszero())

    # Check resonant regular fields directly in the stored jet, one parameter
    # monomial at a time since upstream decompose handles numerical coefficients.
    c = regular['a']
    for n in range(1, 6):
        terms = {}
        param_ids = [G.IP0+1+i for i in range(len(parameters))]
        for mon, value in c[n].p.items():
            mon = list(mon)
            degrees = tuple(mon[i] for i in param_ids)
            for i in param_ids:
                mon[i] = 0
            terms.setdefault(degrees, {})[tuple(mon)] = value
        resonant = {}
        for degrees, p in terms.items():
            dec = G.decompose(G.SF(G.R.from_dict(p), c[n].K))
            amp = G.R.one
            for name, degree in zip(parameters, degrees):
                amp *= G.PARS[name]**degree
            for (ell, m), value in dec.items():
                if ell in (n-1, n+1):
                    lm = f'{ell},{m}'
                    resonant[lm] = resonant.get(lm, G.R.zero) + value*amp
        report['regular_free_a'][str(n)] = {lm: str(c.as_expr()) for lm, c in resonant.items()}
        if 'assigned_regular_a' in summary:
            expected = summary['assigned_regular_a'].get(str(n), {})
            assert {lm: parse(v) for lm, v in expected.items()} == resonant, (n, resonant, expected)
        elif n > 1:
            assert not resonant, (n, resonant)
    report['elapsed_sec'] = round(time.perf_counter()-start, 2)
    dest = HERE / ('residual_'+tag+'.json')
    dest.write_text(json.dumps(report, indent=2)+'\n', encoding='utf-8')
    print(f'{dest.name}: all {len(equations)} components vanish at weights 0..5, '
          f'F2 log = -24 lambda; omitted logs break {len(report["remove_logs_nonzero_level5_components"])} '
          f'components. Elapsed {report["elapsed_sec"]}s.', flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('tag')
    check(cli.parse_args().tag)
