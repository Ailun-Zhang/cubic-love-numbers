"""Independent implementation-B run for the diagonal fifth-order quadrupole.

From the task directory: python -B B5/run.py --t symbolic --monopole 0
Set --t symbolic for the full one-parameter family.
"""
import argparse
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / 'non_axisymmetric/implementation_b'))
from sympy import QQ
import gnc_nonaxis as G
from first_variation import keep_linear_amplitude


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--t', default='0')
    parser.add_argument('--monopole', default='0', help='regular level-one a monopole')
    sectors = parser.add_mutually_exclusive_group()
    sectors.add_argument('--cubic', action='store_true', help='also set level-3 data s*(X+iY)^2+h*P4(Z)')
    sectors.add_argument('--cubic-do', action='store_true',
                         help='isolate terms linear in q for D=d Z, O=o [P3(Z)+Z(X+iY)^2]')
    args = parser.parse_args()
    sym = args.t == 'symbolic'
    params = (['t'] if sym else []) + (['s', 'h'] if args.cubic else []) + (['q', 'd', 'o'] if args.cubic_do else [])
    G.init(params)
    G._mk_consts()
    R = G.R
    t = G.PARS['t'] if sym else R(QQ(args.t))
    mono = QQ(args.monopole)
    # e_20 = P_2(Z), e_2,+/-2 = 3 (X +/- iY)^2.
    quad = {(2, 0): -1-t, (2, 2): (1-t)*QQ(1, 12), (2, -2): (1-t)*QQ(1, 12)}
    x = G.SF(G.z + G.w, 1)
    z0 = G.sfZ()
    one = G.SF(R.one)
    q_geom = x*x + (one - x*x - z0*z0)*t - z0*z0*(1+t)
    assert (G.from_harmonics(quad) - q_geom).norm().iszero()
    inputs = {1: {(0, 0): R(mono), **quad}}
    tag = f't{args.t}_m{args.monopole}'.replace('/', 'd')
    if args.cubic:
        inputs[3] = {(2, 2): G.PARS['s']*QQ(1, 3), (4, 0): G.PARS['h']}
        tag += '_cubic'
    if args.cubic_do:
        assert not mono, 'cubic-do check uses zero monopole'
        keep_linear_amplitude(G, 'q')
        inputs[1] = {lm: G.PARS['q']*val for lm, val in quad.items()}
        inputs[2] = {(1, 0): G.PARS['d'], (3, 0): G.PARS['o'], (3, 2): G.PARS['o']*QQ(1, 15)}
        tag += '_cubic_do'
    out = HERE / f'{tag}.txt'
    with out.open('w', encoding='utf-8', buffering=1) as handle:
        def write(s):
            handle.write(s + '\n')
            print(s, flush=True)
        write(f'B independent stereographic recursion: t={t}, monopole={mono}, '
              f'q={"formal (q^2=0)" if args.cubic_do else 1}')
        start = time.perf_counter()
        # Invariance under pi around the z axis removes odd m. Retain both
        # signs of m and every l up to 2n; solve_level enforces all equation rows.
        sol, res = G.run(5, inputs, log=write, msel=lambda m: m % 2 == 0)
        assert all(res[n]['nolog'] for n in range(1, 5))
        lams = res[5]['lambda']
        assert res[5]['nolog'] == (not any(lams.values()))
        f2 = G.f2_log_coefficient(5, res[5])
        assert all(f2.get(lm, R.zero) == -24*val for lm, val in lams.items())
        assert set(f2).issubset(lams)
        # Verify the F^2 response even for a vanishing obstruction.
        for ell, m, vec in res[5]['kern']:
            _, _, (denexp, parts) = G.linear_block(ell, m)
            term = G.SFZ
            for i, c in vec.items():
                if i in parts:
                    term += G.SF(G.at_nu(parts[i], 5)*c, denexp)
            assert (term + G.harm(ell, m)*24).norm().iszero()
        pack = lambda d: {f'{ell},{m}': str(val.as_expr()) for (ell, m), val in sorted(d.items())}
        result = {'t': args.t, 'monopole': str(mono), 'q': 'formal' if args.cubic_do else 1,
                  'parameters': params,
                  'quotient_by_square': 'q' if args.cubic_do else None,
                  'basis': 'e_lm=(X+sgn(m)*iY)^abs(m)*D^abs(m)P_l(Z)',
                  'lambda': pack(lams), 'F2': pack(f2),
                  'assigned_regular_a': {str(n): pack({lm: val for lm, val in modes.items() if val})
                                         for n, modes in inputs.items()},
                  'solvable_without_logs_levels_1_to_4': [bool(res[n]['nolog']) for n in range(1, 5)],
                  'kernel_F2_multiplier': -24,
                  'kernel_vectors': {str(ell): {str(i): str(c) for i, c in v.items()}
                                     for ell, v in G.kernel_table(5, res[5]).items()}}
        (HERE / f'{tag}.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
        G.export(sol, res, 5, HERE / f'jet_{tag}.json')
        write(f'F2 = -24*lambda checked on all computed kernel harmonics. Time {time.perf_counter()-start:.2f}s.')


if __name__ == '__main__':
    run()
