"""Further exact statements used in Secs. S3-S5 of the Supplemental Material.

(a) second-tower tides (E_l = -G_l) at any charge: the l=3 and l=5 moments as angular maps;
(b) three quadrupoles: the cubic response vanishes in the channels l=2 and l=4 for every assignment of kinds;
(c) three gravitational octupoles on Schwarzschild: the map into l=3 has two independent couplings, fixed by the
    complex octupole of Bucciotti (arXiv:2611.25059) and the axisymmetric octupole;
(d) the integers of the l=5 vertices in units of lambda_5/1235.

Run from this folder:  python -B all_charge_extra.py
"""
import os
import sys
import random
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route_a"))
import sympy as sp
import response as R

x, y, z, r2 = R.x, R.y, R.z, R.r2
k, M = R.k, R.M
Qc = sp.Symbol("Q", positive=True)
rng = random.Random(2026113001)

COMBOS = (("G", ("G", "G", "G"), 2), ("G", ("E", "E", "G"), 2), ("G", ("G", "E", "E"), 1),
          ("E", ("G", "G", "E"), 2), ("E", ("G", "E", "G"), 1), ("E", ("E", "E", "E"), 2))
quad_basis = [x*x - z*z, y*y - z*z, x*y, x*z, y*z]
oct_basis = [R.project(f, 3, 3) for f in (x**3, y**3, z**3, x*x*y, x*x*z, y*y*z, x*y*z)]
four_basis = [R.project(f, 4, 4) for f in (x**4, y**4, z**4, x**3*y, x**3*z, y**3*z, x*x*y*z, x*y*y*z, x*y*z*z)]
five_basis = [R.project(f, 5, 5) for f in (x**5, y**5, z**5, x**4*y, x**3*y*z, x*y*z**3, x*x*y*y*z, z**4*x,
                                           y**3*z*z, x*x*z**3, y**4*z)]


def rand_comb(basis):
    while True:
        c = [rng.randint(-3, 3) for _ in basis]
        f = sum((ci*b for ci, b in zip(c, basis)), R.A.zero)
        if f:
            return f


def fit(l, js, nfit, ncheck):
    rows, rhs = [], [[] for _ in COMBOS]
    for _ in range(nfit + ncheck):
        qd, oc = rand_comb(quad_basis), rand_comb(oct_basis)
        h = rand_comb(oct_basis if l == 3 else five_basis)
        rows.append([R.average(h*oc*R.project(qd*qd, 4, j)) for j in js])
        hh = R.average(h*h)
        for i, (target, kinds, same) in enumerate(COMBOS):
            inputs = ((2, kinds[0], qd), (2, kinds[1], qd), (3, kinds[2], oc))
            rhs[i].append(sp.Rational(R.seed_kernel((l, target, h), inputs))/same*hh)
    A = sp.Matrix(rows)
    assert A[:nfit, :].rank() == len(js)
    sols = []
    for i in range(len(COMBOS)):
        b = sp.Matrix(rhs[i])
        sol = (A[:nfit, :].T*A[:nfit, :]).solve(A[:nfit, :].T*b[:nfit, :])
        assert all(v == 0 for v in A*sol - b)
        sols.append(list(sol))
    return sols


# (a) ------------------------------------------------------------------------------------------------------------
print("(a) Second-tower tides, E_l = -G_l, with Q_slow = E2 - G2 and O_slow = 4(E3 - G3)/5, at any charge")
for l, js in ((3, (0, 2, 4)), (5, (2, 4))):
    maps = fit(l, js, 5, 2)
    a, b = maps[:3], maps[3:]
    # seed amplitudes without the powers of k: g2 = -(M+Q) q/2, e2 = (M+Q) q/2, g3 = -(M+Q) 5o/8, e3 = (M+Q) 5o/8
    # d_G = -(M+Q)^3 (5/32) sum(a), d_E = +(M+Q)^3 (5/32) sum(b)
    dG = [-sp.Rational(5, 32)*(a[0][j] + a[1][j] + a[2][j]) for j in range(len(js))]
    dE = [sp.Rational(5, 32)*(b[0][j] + b[1][j] + b[2][j]) for j in range(len(js))]
    N = [sp.factor(M*g + Qc*e) for g, e in zip(dG, dE)]
    P = [sp.factor(Qc*g + M*e) for g, e in zip(dG, dE)]
    print(f"   l={l}: delta N   = k^{l+4} (M+Q)^3 rho^-{l+1} Pi_{l}[O * sum_j c_j H_j],  c_j (j={js}) = {N}")
    print(f"         delta Phi = same with                                    c_j (j={js}) = {P}")
    LG = [sp.nsimplify(g/R.legendre_ratio(l, 'G')) for g in dG]
    LE = [sp.nsimplify(e/R.legendre_ratio(l, 'E')) for e in dE]
    print(f"         log amplitudes per (M+Q)^3: L_G = {LG},  L_E = {LE}")
print("   lambda_3 (O part) = (15/28, -55/126) on (H2, H4);  lambda_5 = (-57/22, 1235/396) on (H2, H4)")

# (b) ------------------------------------------------------------------------------------------------------------
print("\n(b) Three quadrupoles, channels l=2 and l=4, all kinds, random quadrupoles (three different shapes)")
worst = 0
for trial in range(4):
    q1, q2, q3 = (rand_comb(quad_basis) for _ in range(3))
    for l, basis in ((2, quad_basis), (4, four_basis)):
        h = rand_comb(basis)
        for target in ("G", "E"):
            for kinds in product("GE", repeat=3):
                if (kinds.count("E") + (target == "E")) % 2:
                    continue
                val = R.seed_kernel((l, target, h), ((2, kinds[0], q1), (2, kinds[1], q1), (2, kinds[2], q1)))
                worst = max(worst, abs(val))
                # fully polarized: symmetrize over which shape carries which kind
                val = sum(R.seed_kernel((l, target, h), ((2, kinds[0], a), (2, kinds[1], b), (2, kinds[2], c)))
                          for a, b, c in ((q1, q2, q3), (q2, q3, q1), (q3, q1, q2), (q2, q1, q3), (q1, q3, q2), (q3, q2, q1)))
                if len(set(kinds)) == 1:
                    worst = max(worst, abs(val))
print("   largest |vertex| for equal shapes (all kinds) and for three shapes of one kind:", worst)

# (c) ------------------------------------------------------------------------------------------------------------
print("\n(c) Three gravitational octupoles on Schwarzschild, channel l=3")
rows, rhs = [], []
for _ in range(8):
    oc, h = rand_comb(oct_basis), rand_comb(oct_basis)
    rows.append([R.average(h*oc*R.project(oc*oc, 6, j)) for j in (0, 2, 4, 6)])
    rhs.append(sp.Rational(R.seed_kernel((3, "G", h), ((3, "G", oc),)*3))/6/R.legendre_ratio(3, "G")*R.average(h*h))
A, b = sp.Matrix(rows), sp.Matrix(rhs)
print("   rank of the four maps Pi_3[o Pi_j(o^2)], j=0,2,4,6, on random data:", A.rank())
A2 = A[:, :2]
sol = (A2[:5, :].T*A2[:5, :]).solve(A2[:5, :].T*b[:5, :])
print("   log amplitude L_3 = Pi_3[o (c0 Pi_0(o^2) + c2 Pi_2(o^2))] g3^3 with (c0, c2) =", list(sol),
      "; residual on all 8 configurations zero:", all(v == 0 for v in A2*sol - b))
P3 = (5*z**3 - 3*z*r2)/2
val = sp.Rational(R.seed_kernel((3, "G", P3), ((3, "G", P3),)*3))/6
pred = sum(c*R.average(P3*P3*R.project(P3*P3, 6, j)) for c, j in zip(sol, (0, 2)))/R.average(P3*P3)
print("   axisymmetric octupole: vertex", val, "; two-coupling form gives", pred)
hR, hI = x*(5*z*z - r2), y*(5*z*z - r2)
cR = x**3 - 3*x*y*y


def T3(test, a, b_, c):
    return sp.Rational(R.seed_kernel((3, "G", test), ((3, "G", a), (3, "G", b_), (3, "G", c))))


direct = (T3(cR, hR, hR, hR) - 3*T3(cR, hR, hI, hI))/6/R.legendre_ratio(3, "G")


def form(test, a, b_, c):      # trilinear polarization of Pi_3[o (c0 Pi_0 + c2 Pi_2)(o^2)], coefficient on test
    tot = sp.S.Zero
    for u, v, w in ((a, b_, c), (b_, c, a), (c, a, b_)):
        tot += sum(cj*R.average(test*u*R.project(v*w, 6, j)) for cj, j in zip(sol, (0, 2)))
    return tot/3/R.average(test*test)


fitted = form(cR, hR, hR, hR) - 3*form(cR, hR, hI, hI)
print("   complex octupole of Bucciotti, coefficient on Y33: direct", direct, "; two-coupling form", sp.nsimplify(fitted),
      "; 4c =", 4*sp.Rational(448, 1287))

# (d) ------------------------------------------------------------------------------------------------------------
print("\n(d) l=5 vertices in units of lambda_5/1235 (log amplitudes), order a1 a2 a3 | b1 b2 b3")
maps5 = fit(5, (2, 4), 4, 2)
ints = []
for c, (target, kinds, same) in zip(maps5, COMBOS):
    Rl = R.legendre_ratio(5, target)
    r2_, r4_ = (c[0]/Rl)/sp.Rational(-57, 22), (c[1]/Rl)/sp.Rational(1235, 396)
    assert r2_ == r4_
    ints.append(sp.nsimplify(r2_*1235))
print("  ", ints, "  R_52 =", R.legendre_ratio(5, "G"), " R_51 =", R.legendre_ratio(5, "E"),
      " R_32 =", R.legendre_ratio(3, "G"), " R_31 =", R.legendre_ratio(3, "E"))
