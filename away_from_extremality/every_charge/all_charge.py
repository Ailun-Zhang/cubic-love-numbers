"""Cubic static response of Reissner-Nordstrom at every charge from the Schwarzschild (seed) vertices.

Part 1: the six seed vertices of the quadrupole-quadrupole-octupole sector in the channels l=3 and l=5 for the
        triangle and half-turn configurations; exact all-charge moments; comparison with the Q=1 expansion of the
        route A (response.moment) and with the Q=0 pure-gravity numbers.
Part 2: the general angular maps (coefficients c_j of Pi_l[o Pi_j(q^2)]) for every combination of seed kinds,
        fitted on random rational harmonics and checked on further ones.

Run from this folder:  python -B all_charge.py
"""
import os
import sys
import random

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route_a"))
import sympy as sp
import response as R

x, y, z, r2 = R.x, R.y, R.z, R.r2
k, M = R.k, R.M
Qc = sp.Symbol("Q", positive=True)

# the six kind assignments (quadrupole, quadrupole, octupole) -> target, with the multinomial divisor
COMBOS = (("G", ("G", "G", "G"), 2), ("G", ("E", "E", "G"), 2), ("G", ("G", "E", "E"), 1),
          ("E", ("G", "G", "E"), 2), ("E", ("G", "E", "G"), 1), ("E", ("E", "E", "E"), 2))
NAMES = ("a1: g2^2 g3 -> G", "a2: e2^2 g3 -> G", "a3: g2 e2 e3 -> G",
         "b1: g2^2 e3 -> E", "b2: g2 e2 g3 -> E", "b3: e2^2 e3 -> E")


def tails(l, h, quad, octu):
    """Seed tail coefficients d (coefficient on h) for the six kind assignments."""
    out = []
    for target, kinds, same in COMBOS:
        inputs = ((2, kinds[0], quad), (2, kinds[1], quad), (3, kinds[2], octu))
        out.append(sp.nsimplify(R.seed_kernel((l, target, h), inputs)/same))
    return out


def moments(l, d, G2, E2, G3, E3):
    """Exact odd moments (coefficients of rho^-(l+1) in delta N and delta Phi) for charge Q and mass M."""
    g2, e2, g3, e3 = M*G2 - Qc*E2, M*E2 - Qc*G2, M*G3 - Qc*E3, M*E3 - Qc*G3
    dG = d[0]*g2**2*g3 + d[1]*e2**2*g3 + d[2]*g2*e2*e3
    dE = d[3]*g2**2*e3 + d[4]*g2*e2*g3 + d[5]*e2**2*e3
    return sp.factor(k**(l + 4)*(M*dG + Qc*dE)), sp.factor(k**(l + 4)*(Qc*dG + M*dE))


T = x*(x*x - 3*y*y)
configs = {
    "triangle": ((3*z*z - r2)/2, T, T*(r2 - 9*z*z)),
    "half turn": ((x*x - y*y)/2, x*y*z, x*y*z*(r2 - 3*z*z)),
}
q, o = sp.symbols("q o")
print("PART 1. Seed vertices (tail coefficients; log amplitude = tail/R_l) and exact all-charge moments")
for name, (quad, octu, test5) in configs.items():
    for l, h in ((3, octu), (5, test5)):
        d = tails(l, h, quad, octu)
        print(f"\n{name}, l={l}")
        for nm, v, (target, kinds, same) in zip(NAMES, d, COMBOS):
            print(f"   {nm}: tail {v},  log {sp.nsimplify(v/R.legendre_ratio(l, target))}")
        # second-tower data: E = -G, with Q_slow = E2 - G2 = q and O_slow = 4(E3 - G3)/5 = o
        dn, de = moments(l, d, -q/2, q/2, -5*o/8, 5*o/8)
        print("   second-tower tide, exact:  delta N   =", dn)
        print("                              delta Phi =", de)
        # compare with the Q=1 expansion of the route A
        ser = [sp.series(v.subs(Qc, 1).subs(M, sp.sqrt(1 + k*k)), k, 0, 10).removeO().expand() for v in (dn, de)]
        ref = R.moment((l, h), [(2, quad, -q/2, q/2), (3, octu, -5*o/8, 5*o/8)])
        ref = [sp.expand(v).coeff(q, 2)*q**2 for v in ref]      # the record also has an o^3 term at l=3
        print("   Q=1 expansion:", ser[0], "|", ser[1])
        print("   agrees with response.moment (q^2 o part):", all(sp.simplify(a - b) == 0 for a, b in zip(ser, ref)))
        # gravity-only tide on Schwarzschild: Q = 0, M = k, tide U1 = g2 T2 q + g3 T3 o with g_l = M^l G_l
        g2, g3 = sp.symbols("g2 g3")
        dn0, de0 = moments(l, d, g2/M**2, 0, g3/M**3, 0)
        print("   Q=0, gravity only: delta N =", sp.simplify(dn0.subs(Qc, 0).subs(k, M)),
              " delta Phi =", sp.simplify(de0.subs(Qc, 0)))


# ---------------------------------------------------------------------------------------------------------------
print("\nPART 2. General angular maps: d = Pi_l[ o * sum_j c_j Pi_j(q^2) ]")
rng = random.Random(20261130)
quad_basis = [x*x - z*z, y*y - z*z, x*y, x*z, y*z]
oct_basis = [R.project(f, 3, 3) for f in (x**3, y**3, z**3, x*x*y, x*x*z, y*y*z, x*y*z)]
five_basis = [R.project(f, 5, 5) for f in (x**5, y**5, z**5, x**4*y, x**3*y*z, x*y*z**3, x*x*y*y*z, z**4*x,
                                           y**3*z*z, x*x*z**3, y**4*z)]


def rand_comb(basis):
    while True:
        c = [rng.randint(-3, 3) for _ in basis]
        f = sum((ci*b for ci, b in zip(c, basis)), R.A.zero)
        if f:
            return f


def fit(l, js, nfit, ncheck):
    """Fit the coefficients c_j for the six kind assignments from nfit random configurations; check on ncheck more."""
    rows, rhs = [], [[] for _ in COMBOS]
    for _ in range(nfit + ncheck):
        qd, oc = rand_comb(quad_basis), rand_comb(oct_basis)
        h = rand_comb(oct_basis if l == 3 else five_basis)
        rows.append([R.average(h*oc*R.project(qd*qd, 4, j)) for j in js])
        hh = R.average(h*h)
        for i, (target, kinds, same) in enumerate(COMBOS):
            inputs = ((2, kinds[0], qd), (2, kinds[1], qd), (3, kinds[2], oc))
            val = sp.Rational(R.seed_kernel((l, target, h), inputs))/same
            rhs[i].append(val*hh)
    A = sp.Matrix(rows)
    assert A[:nfit, :].rank() == len(js), "fit configurations are degenerate"
    sols = []
    for i in range(len(COMBOS)):
        b = sp.Matrix(rhs[i])
        sol = (A[:nfit, :].T*A[:nfit, :]).solve(A[:nfit, :].T*b[:nfit, :])
        resid = A*sol - b
        assert all(v == 0 for v in resid), ("map is not of the assumed form", l, i, list(resid))
        sols.append(list(sol))
    return sols


maps3 = fit(3, (0, 2, 4), 5, 3)
maps5 = fit(5, (2, 4), 4, 3)
print("\nl=3, tail coefficients (j=0,2,4) and log coefficients:")
for nm, c, (target, kinds, same) in zip(NAMES, maps3, COMBOS):
    Rl = R.legendre_ratio(3, target)
    print(f"   {nm}: tail {c},  log {[sp.nsimplify(v/Rl) for v in c]}")
print("\nl=5, tail coefficients (j=2,4), log coefficients, and ratio to lambda_5 = (-57/22, 1235/396):")
lam5 = (sp.Rational(-57, 22), sp.Rational(1235, 396))
for nm, c, (target, kinds, same) in zip(NAMES, maps5, COMBOS):
    Rl = R.legendre_ratio(5, target)
    print(f"   {nm}: tail {c},  log {[sp.nsimplify(v/Rl) for v in c]},  ratios {[sp.nsimplify(v/w) for v, w in zip(c, lam5)]}")

# Q=1, k->0, second-tower data: the l=3 k^7 map must be (-8/7, 93/49, 44/49) and the l=5 k^9 map -(16/2205) lambda_5
a, b = maps3[:3], maps3[3:]
D7 = [sp.Rational(5, 4)*((b[0][j] + b[1][j] + b[2][j]) - (a[0][j] + a[1][j] + a[2][j])) for j in range(3)]
print("\nl=3 k^7 map at Q=1 for second-tower data:", D7, " expected [-8/7, 93/49, 44/49]")
a, b = maps5[:3], maps5[3:]
D9 = [sp.Rational(5, 4)*((b[0][j] + b[1][j] + b[2][j]) - (a[0][j] + a[1][j] + a[2][j])) for j in range(2)]
print("l=5 k^9 map at Q=1 for second-tower data:", D9, " expected", [sp.Rational(-16, 2205)*v for v in lam5])
