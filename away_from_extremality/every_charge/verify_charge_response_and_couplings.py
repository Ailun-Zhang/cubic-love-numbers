"""Numbers added to the Letter and to Sec. S8 of the Supplemental Material with the worldline couplings and Fig. 4:
recomputed from the cubic couplings of route A and compared with the values printed in the text.

  Letter Eq. (7):   (kappa_1, kappa_2, kappa_3) = (64/1002375) (18, -35, -10), and 30 kappa_1 + 14 kappa_2 + 5 kappa_3 = 0
  SM, paragraph "Worldline couplings": k_a = -16/2413125, k_b = 32/289575; the fourth contraction is (-1/2, 2, 1)
      times the three of Eq. (7); reciprocity (the quadrupole induced by one quadrupole and two octupoles)
  SM Eq. (S33) and Fig. 4: the response to three neutral masses on a triangle at every charge
  Fig. 4 and its caption: values at Q = 0, decrease with the charge, orders k^7 and k^9 at extremality

Run from this folder:  python -B verify_charge_response_and_couplings.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "route_a"))
sys.path.insert(0, HERE)
import sympy as sp
import response as R
import eft_matching as E          # runs the matching (prints its own report) and exposes its results

Rat = sp.Rational
x, y, z, r2 = R.x, R.y, R.z, R.r2
M, k = R.M, R.k
Qc = sp.Symbol("Q", positive=True)
checks = []


def check(name, got, expected):
    diff = sp.sympify(got) - sp.sympify(expected)
    ok = all(sp.simplify(v) == 0 for v in diff) if isinstance(diff, sp.MatrixBase) else sp.simplify(diff) == 0
    checks.append(ok)
    print(("ok   " if ok else "FAIL ") + name + ("" if ok else f": got {got}, text has {expected}"))


print()
# ---- worldline couplings ------------------------------------------------------------------------------------------
check("k_a = -16/2413125 (octupole sector, value of arXiv:2611.25059)", E.oct_sol["k_a"], Rat(-16, 2413125))
check("k_b = 32/289575 (octupole sector, value of arXiv:2611.25059)", E.oct_sol["k_b"], Rat(32, 289575))
kap = sp.Matrix([E.mix[f"kappa_{a}"] for a in (1, 2, 3)])
check("Letter Eq. (7): kappa = (64/1002375) (18, -35, -10)", kap, Rat(64, 1002375)*sp.Matrix([18, -35, -10]))
null = E.Mat.nullspace()
assert len(null) == 1
nv = null[0]/null[0][3]
check("fourth contraction = (-1/2, 2, 1) times the three of Eq. (7)", -sp.Matrix(nv[:3]), sp.Matrix([Rat(-1, 2), 2, 1]))
check("reciprocity: the quadrupole induced by (q, o, o) from the same couplings", E.worst, 0)
ax = sp.Matrix(E.axis)
check("common axis: the contractions are proportional to (30, 14, 5)", ax/ax[2]*5, sp.Matrix([30, 14, 5]))
check("30 kappa_1 + 14 kappa_2 + 5 kappa_3 = 0", 30*kap[0] + 14*kap[1] + 5*kap[2], 0)

# ---- three neutral masses on a triangle, every charge -------------------------------------------------------------
# seed amplitudes of neutral data (E_l = 0):  g_l = k^(l-1) M G_l,  e_l = -k^(l-1) Q G_l;  tails boosted by the matrix
# k^-1 [[M, Q], [Q, M]]:  delta N = k^l rho^(-l-1) (M tG + Q tE),  delta Phi = k^l rho^(-l-1) (Q tG + M tE),
# where tG, tE are the Schwarzschild tails of delta log N and delta Phi, cubic in (g, e).
COMBOS = (("G", ("G", "G", "G"), 2), ("G", ("E", "E", "G"), 2), ("G", ("G", "E", "E"), 1),
          ("E", ("G", "G", "E"), 2), ("E", ("G", "E", "G"), 1), ("E", ("E", "E", "E"), 2))
T = x*(x*x - 3*y*y)
quad, octu, test5 = (3*z*z - r2)/2, T, T*(r2 - 9*z*z)
TEXT = {3: (Rat(8, 121275)*(2744*M**4 + 1541*M**2*Qc**2 + 170*Qc**4), Rat(8, 3675)*M*Qc*(116*M**2 + 19*Qc**2)),
        5: (Rat(16, 52026975)*(5488*M**4 + 3207*M**2*Qc**2 - 544*Qc**4), Rat(16, 4002075)*M*Qc*(692*M**2 - 65*Qc**2))}
fig = json.load(open(os.path.join(os.path.dirname(ROOT), "figures", "love_charge.json"), encoding="utf-8"))
g2, g3, e2, e3 = sp.symbols("g2 g3 e2 e3")
calN = {}
for l, h in ((3, octu), (5, test5)):
    amp = {"G": (g2, g3), "E": (e2, e3)}
    tails = {"G": 0, "E": 0}
    for tg, kd, same in COMBOS:
        c = Rat(R.seed_kernel((l, tg, h), ((2, kd[0], quad), (2, kd[1], quad), (3, kd[2], octu))))/same
        tails[tg] += c*amp[kd[0]][0]*amp[kd[1]][0]*amp[kd[2]][1]
    neutral = {g2: M, e2: -Qc, g3: M, e3: -Qc}                     # per G2^2 G3 k^4 (k^(l-1) factors: k * k * k^2)
    tG, tE = (sp.expand(tails[s].subs(neutral)) for s in ("G", "E"))
    N, P = sp.expand(M*tG + Qc*tE), sp.expand(Qc*tG + M*tE)
    calN[l] = N
    check(f"SM Eq. (S33), l = {l}, lapse", N, sp.expand(TEXT[l][0]))
    check(f"SM Eq. (S33), l = {l}, potential", P, sp.expand(TEXT[l][1]))
    d = fig[f"l{l}"]
    check(f"data of Fig. 4, l = {l}", sp.Matrix([N.coeff(M, 4), N.coeff(M, 2).coeff(Qc, 2), N.coeff(Qc, 4),
                                                P.coeff(M, 3).coeff(Qc, 1), P.coeff(M, 1).coeff(Qc, 3)]),
          sp.Matrix([Rat(s) for s in d["N"] + d["P"]]))

# Schwarzschild end: R_l2 times the logarithms of the triangle quoted below Eq. (S29)
R32, R52 = R.legendre_ratio(3, "G"), R.legendre_ratio(5, "G")
check("Q = 0, l = 3: R_32 * 392/165", calN[3].subs({M: 1, Qc: 0}), R32*Rat(392, 165))
check("Q = 0, l = 5: R_52 * 392/715", calN[5].subs({M: 1, Qc: 0}), R52*Rat(392, 715))

# Fig. 4: at fixed M the lapse moments decrease monotonically with the charge and vanish as k^7 and k^9
q = sp.Symbol("q", positive=True)
for l in (3, 5):
    poly = calN[l].subs({M: 1, Qc: q})
    curve = (1 - q*q)**Rat(l + 4, 2)*poly
    # d(curve)/dq = (1-q^2)^((l+2)/2) * [ (1-q^2) poly' - (l+4) q poly ]: the bracket must be negative on (0, 1)
    bracket = sp.expand((1 - q*q)*sp.diff(poly, q) - (l + 4)*q*poly)
    roots = [r for r in sp.Poly(bracket/q, q).nroots() if abs(sp.im(r)) < 1e-12 and 0 < sp.re(r) < 1]
    neg = (bracket/q).subs(q, Rat(1, 2)) < 0
    check(f"Fig. 4, l = {l}: the lapse moment decreases from Q = 0 to Q = M", int(len(roots) == 0 and bool(neg)), 1)
    check(f"Fig. 4, l = {l}: nonzero polynomial at Q = M, so the moment vanishes as k^{l + 4}", int(poly.subs(q, 1) != 0), 1)
pmax = {}
for l in (3, 5):
    Pq = TEXT[l][1].subs({M: 1, Qc: q})*(1 - q*q)**Rat(l + 4, 2)/calN[l].subs({M: 1, Qc: 0})
    crit = sp.nsolve(sp.diff(Pq, q), q, 0.3)
    pmax[l] = (float(crit), float(Pq.subs(q, crit)))
print(f"     potential curves of Fig. 4: maximum {pmax[3][1]:.3f} at Q/M = {pmax[3][0]:.3f} (l = 3), "
      f"{pmax[5][1]:.3f} at Q/M = {pmax[5][0]:.3f} (l = 5), in units of the lapse moment at Q = 0")

print(f"\n{sum(checks)} of {len(checks)} checks passed")
sys.exit(0 if all(checks) else 1)
