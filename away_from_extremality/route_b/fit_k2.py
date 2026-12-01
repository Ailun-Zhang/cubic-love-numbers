"""Fit the rotation-covariant cubic forms: lambda_3, lambda_5 (k^0) and the c=2 projections mu_1, mu_3 (k^2)."""
from pathlib import Path
import sys, pickle
import sympy as sp
from run_k2 import *
from gauge_log import *

P2 = (3*x*x-1)/2
E2 = (1-x*x)*(u**2+u**(-2))/2          # n1^2 - n2^2
F2c = (1-x*x)*(u**2-u**(-2))/2         # 2 i n1 n2
P3 = (5*x**3-3*x)/2
G3 = x*(1-x*x)*(u**2+u**(-2))/2        # n3 (n1^2 - n2^2)
K3 = x*(1-x*x)*(u**2-u**(-2))/2        # 2 i n1 n2 n3
D1 = x
ODD = [1, 3, 5, 7]


def analyze(q, d2, kind):
    res = run(q, d2, kind, verbose=False)
    sph = res['sphere']
    yb = [[sph[a][b][(2, 0, 1)].diff(log_s) for b in range(2)] for a in range(2)]
    w_up, phi_e, rem = gauge_vector(yb, [0, 2, 4])
    assert not any(rem[a][b] for a in range(2) for b in range(2)), "gauge log is not a pure even diffeomorphism"
    lam = res['phi'][2, 1, 0].diff(log_s)
    l3, l5 = project(lam, ODD, 3), project(lam, ODD, 5)
    assert lam == l3+l5
    assert res['F2'][2, 1, 0].diff(log_s) == -20*lam
    f = res['F2']
    B = f[2, 1, 1].diff(log_s)
    assert not B.diff(log_s)
    Bp = B - sum(w_up[a]*d(f[0, 1, 0], a) for a in range(2))
    comps = {l: project(Bp, ODD, l) for l in ODD}
    assert not comps[7], "l=7 survives"
    assert comps[5] == QQ(120, 7)*l5, "l=5 check fails"
    mu1 = comps[1]
    mu3 = comps[3]-QQ(120, 7)*l3
    return {'l3': l3, 'l5': l5, 'mu1': mu1, 'mu3': mu3}


def basis(q, d2, kind):
    H = {k: project(q*q, [0, 2, 4], k) for k in (0, 2, 4)}
    out = {}
    for k in (0, 2, 4):
        for l in (1, 3, 5):
            out[(kind, k, l)] = project(d2*H[k], ODD + [9], l) if True else None
    return out


def fit(target_name, ell, runs, results):
    """Solve target = sum_k coef[(kind,k)] * Pi_ell[datum * H_k] over all runs."""
    syms = {}
    eqs = []
    for (q, d2, kind), r in zip(runs, results):
        bs = basis(q, d2, kind)
        expr = r[target_name]
        for k in (0, 2, 4):
            bf = bs[(kind, k, ell)]
            if not bf:
                continue
            s = syms.setdefault((kind, k), sp.Symbol(f"c_{kind}{k}"))
            # move to sympy
            expr = expr  # field element
            eqs.append(((kind, k), bf))
        # build equation numerators
        tot = sp.sympify(r[target_name].as_expr())
        for k in (0, 2, 4):
            bf = bs[(kind, k, ell)]
            if bf:
                tot -= syms[(kind, k)]*sp.sympify(bf.as_expr())
        num = sp.numer(sp.together(tot))
        poly = sp.Poly(sp.expand(num), *[sp.Symbol('x'), sp.Symbol('u')])
        fit.eqs.extend(poly.coeffs())
    return syms


if __name__ == "__main__":
    runs = [
        (P2+2*E2, P3, 'O'),
        (P2+2*E2, G3, 'O'),
        (P2+E2+3*F2c, K3, 'O'),
        (2*P2-E2+F2c, P3+G3-2*K3, 'O'),
        (P2+2*E2, D1, 'D'),
        (P2+E2+3*F2c, D1, 'D'),
    ]
    results = []
    for i, (q, d2, kind) in enumerate(runs):
        r = analyze(q, d2, kind)
        results.append(r)
        print("run", i, kind, "done: mu1 nonzero", bool(r['mu1']), " mu3 nonzero", bool(r['mu3']),
              " l3 nonzero", bool(r['l3']), " l5 nonzero", bool(r['l5']), flush=True)
    pickle.dump([{k: str(v.as_expr()) for k, v in r.items()} for r in results], open(Path(__file__).resolve().parent / 'fit_results.pkl', 'wb'))
    for name, ell in (('l3', 3), ('l5', 5), ('mu1', 1), ('mu3', 3)):
        fit.eqs = []
        syms = fit(name, ell, runs, results)
        sol = sp.solve(fit.eqs, list(syms.values()), dict=True)
        print(name, "->", sol)
