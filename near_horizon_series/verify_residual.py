"""
Independent check of the series solution with a separate implementation:
SymPy builds the Ricci tensor and Maxwell equations of the truncated solution
(levels 0..N, random rational free data) by direct symbolic differentiation,
and the residuals are evaluated exactly at rational points.  If the solution is
right, each residual scales as r^(N+1+W) with W the weight of the component.
"""
import sys, math
import sympy as sp
from sympy import Rational as Rat
import gnc_series as G

N = int(sys.argv[1]) if len(sys.argv) > 1 else 4
vals = {"q1_1": Rat(-1), "q1_2": Rat(3, 5), "q2_1": Rat(-2, 7), "q2_2": Rat(4, 9),
        "q3_1": Rat(5, 11), "q3_2": Rat(-3, 4), "q4_1": Rat(2, 3), "q4_2": Rat(-7, 5),
        "q5_1": Rat(1, 2), "q5_2": Rat(3, 8)}
out = open(f"out_verify_residual_N{N}.txt", "w")


def log(s):
    print(s, flush=True); out.write(s+"\n")


fs, lam, (R, xg, Jg) = G.run(N, param_values=vals, verbose=False, tag="numeric free data for residual check")
r, x, v, ph = sp.symbols("r x v phi")


def fun(name):
    return sum(fs[name][n].as_expr().subs({sp.Symbol("x"): x})*r**n for n in range(N+1))


F, H, P, Q, a, B = [fun(nm) for nm in ["F", "H", "P", "Q", "a", "B"]]
X = [v, r, x, ph]
g = sp.zeros(4, 4)
g[0, 0] = r**2*F; g[0, 1] = g[1, 0] = 1; g[0, 2] = g[2, 0] = r*H
g[2, 2] = P/(1-x**2); g[3, 3] = Q*(1-x**2)
gi = g.inv()
Gam = [[[sum(gi[i, l]*(sp.diff(g[l, j], X[k]) + sp.diff(g[l, k], X[j]) - sp.diff(g[j, k], X[l]))
             for l in range(4))/2 for k in range(4)] for j in range(4)] for i in range(4)]


def ricci(j, k):
    e = 0
    for i in range(4):
        e += sp.diff(Gam[i][j][k], X[i]) - sp.diff(Gam[i][j][i], X[k])
        for l in range(4):
            e += Gam[i][i][l]*Gam[l][j][k] - Gam[i][k][l]*Gam[l][j][i]
    return e


Avec = [r*a, 0, B, 0]
Fd = sp.Matrix(4, 4, lambda i, j: sp.diff(Avec[j], X[i]) - sp.diff(Avec[i], X[j]))
Fu = gi*Fd*gi.T
F2 = sum(Fd[i, j]*Fu[i, j] for i in range(4) for j in range(4))
sq = sp.sqrt(P*Q)
comps = {"E_vv": (0, 0), "E_vr": (0, 1), "E_vx": (0, 2), "E_rr": (1, 1), "E_rx": (1, 2), "E_xx": (2, 2), "E_pp": (3, 3)}
res = {}
for nm, (j, k) in comps.items():
    T = sum(Fd[j, m]*Fd[k, n]*gi[m, n] for m in range(4) for n in range(4)) - g[j, k]*F2/4
    res[nm] = ricci(j, k) - 2*T
for nm, n in {"M_v": 0, "M_r": 1, "M_x": 2}.items():
    res[nm] = sum(sp.diff(sq*Fu[m, n], X[m]) for m in range(4))/sq

x0 = Rat(2, 7)
log(f"\nresiduals of the level-{N} truncated solution at x = {x0} (exact rational evaluation)")
log(f"{'component':10s} {'|res|(r=1e-2)':>16s} {'|res|(r=1e-3)':>16s} {'slope':>8s} {'expected N+1+W':>15s}")
ok = True
for nm, e in res.items():
    vals_ = []
    for r0 in (Rat(1, 100), Rat(1, 1000)):
        val = e.subs({x: x0, r: r0})
        val = sp.nsimplify(val) if not val.is_Rational else val
        vals_.append(abs(sp.N(val, 40)))
    expd = N + 1 + G.W[nm]
    if vals_[0] == 0 and vals_[1] == 0:
        log(f"{nm:10s} {'0':>16s} {'0':>16s} {'exact':>8s} {expd:15d}")
        continue
    slope = float(sp.log(vals_[0]/vals_[1])/sp.log(10))
    good = slope > expd - 0.2
    ok = ok and good
    log(f"{nm:10s} {float(vals_[0]):16.3e} {float(vals_[1]):16.3e} {slope:8.3f} {expd:15d} {'ok' if good else 'FAIL'}")
log("ALL RESIDUALS SCALE AS EXPECTED" if ok else "RESIDUAL CHECK FAILED")
out.close()
