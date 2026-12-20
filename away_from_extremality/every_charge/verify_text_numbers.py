"""Project the route A vertices and check the cubic coefficients in SM Secs. S2-S5.

Run from this folder:  python -B verify_text_numbers.py
"""
import os
import sys
import random

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route_a"))
import sympy as sp
import response as R

Rat = sp.Rational
x, y, z, r2 = R.x, R.y, R.z, R.r2
k, M = R.k, R.M
Qc = sp.Symbol("Q", positive=True)
rng = random.Random(20261201)
checks = []


def check(name, got, expected):
    diff = sp.sympify(got) - sp.sympify(expected)
    if isinstance(diff, sp.MatrixBase):
        ok = all(sp.simplify(v) == 0 for v in diff)
    else:
        ok = sp.simplify(diff) == 0
    checks.append(ok)
    print(("ok   " if ok else "FAIL ") + name + ("" if ok else f": got {got}, text has {expected}"))


def rand_comb(basis):
    while True:
        c = [rng.randint(-3, 3) for _ in basis]
        f = sum((ci*b for ci, b in zip(c, basis)), R.A.zero)
        if f:
            return f


dip_basis = [x, y, z]
quad_basis = [x*x - z*z, y*y - z*z, x*y, x*z, y*z]
oct_basis = [R.project(f, 3, 3) for f in (x**3, y**3, z**3, x*x*y, x*x*z, y*y*z, x*y*z)]
five_basis = [R.project(f, 5, 5) for f in (x**5, y**5, z**5, x**4*y, x**3*y*z, x*y*z**3, x*x*y*y*z, z**4*x,
                                           y**3*z*z, x*x*z**3, y**4*z)]
COMBOS = (("G", ("G", "G", "G"), 2), ("G", ("E", "E", "G"), 2), ("G", ("G", "E", "E"), 1),
          ("E", ("G", "G", "E"), 2), ("E", ("G", "E", "G"), 1), ("E", ("E", "E", "E"), 2))


def kern(l, target, h, kinds, qd, oc, same):
    return Rat(R.seed_kernel((l, target, h), ((2, kinds[0], qd), (2, kinds[1], qd), (3, kinds[2], oc))))/same


def fit(l, js, nfit=5, ncheck=2):
    rows, rhs = [], [[] for _ in COMBOS]
    for _ in range(nfit + ncheck):
        qd, oc = rand_comb(quad_basis), rand_comb(oct_basis)
        h = rand_comb(oct_basis if l == 3 else five_basis)
        rows.append([R.average(h*oc*R.project(qd*qd, 4, j)) for j in js])
        for i, (target, kinds, same) in enumerate(COMBOS):
            rhs[i].append(kern(l, target, h, kinds, qd, oc, same)*R.average(h*h))
    A = sp.Matrix(rows)
    sols = []
    for i in range(len(COMBOS)):
        b = sp.Matrix(rhs[i])
        sol = (A[:nfit, :].T*A[:nfit, :]).solve(A[:nfit, :].T*b[:nfit, :])
        assert all(v == 0 for v in A*sol - b)
        sols.append(list(sol))
    return sols


R32, R31, R52, R51 = (R.legendre_ratio(l, kd) for l, kd in ((3, "G"), (3, "E"), (5, "G"), (5, "E")))
check("R_32 = 8/105", R32, Rat(8, 105))
check("R_52 = 32/10395", R52, Rat(32, 10395))
for l, m, val in ((3, 2, R32), (3, 1, R31), (5, 2, R52), (5, 1, R51)):
    p = sp.binomial(2*l, l)/2**l
    formula = (-1)**m*sp.factorial(l + m)*sp.factorial(l - m)/(sp.factorial(l)**2*(2*l + 1)*p*p)
    check(f"R_lm formula at l={l}, m={m}", formula, val)

maps3, maps5 = fit(3, (0, 2, 4)), fit(5, (2, 4))
lam5 = (Rat(-57, 22), Rat(1235, 396))
lam3 = (Rat(0), Rat(15, 28), Rat(-55, 126))

# Schwarzschild logarithms, Eq. (S52)
check("L_3^G quadrupole-quadrupole-octupole (224/33, -140/11, -112/27)", sp.Matrix([v/R32 for v in maps3[0]]),
      sp.Matrix([Rat(224, 33), Rat(-140, 11), Rat(-112, 27)]))
check("L_5^G = (1568/1235) lambda_5", sp.Matrix([v/R52 for v in maps5[0]]), sp.Matrix([Rat(1568, 1235)*v for v in lam5]))
# octupole sector
rows, rhs = [], []
for _ in range(7):
    oc, h = rand_comb(oct_basis), rand_comb(oct_basis)
    rows.append([R.average(h*oc*R.project(oc*oc, 6, j)) for j in (0, 2)])
    rhs.append(Rat(R.seed_kernel((3, "G", h), ((3, "G", oc),)*3))/6/R32*R.average(h*h))
A, b = sp.Matrix(rows), sp.Matrix(rhs)
sol = (A[:4, :].T*A[:4, :]).solve(A[:4, :].T*b[:4, :])
assert all(v == 0 for v in A*sol - b)
check("L_3^G octupole (3136/2145, -588/143)", sol, sp.Matrix([Rat(3136, 2145), Rat(-588, 143)]))
hR, hI, cR = x*(5*z*z - r2), y*(5*z*z - r2), x**3 - 3*x*y*y


def T3(test, a, b_, c):
    return Rat(R.seed_kernel((3, "G", test), ((3, "G", a), (3, "G", b_), (3, "G", c))))


check("complex octupole: 1792/1287 = 4c, c = 448/1287", (T3(cR, hR, hR, hR) - 3*T3(cR, hR, hI, hI))/6/R32, 4*Rat(448, 1287))
P3 = (5*z**3 - 3*z*r2)/2
check("axisymmetric octupole: zero", T3(P3, P3, P3, P3), 0)
# examples
T = x*(x*x - 3*y*y)
tri = ((3*z*z - r2)/2, T, T*(r2 - 9*z*z))
half = ((x*x - y*y)/2, x*y*z, x*y*z*(r2 - 3*z*z))
for name, (qd, oc, t5), (v3, v5) in (("triangle", tri, (Rat(392, 165), Rat(392, 715))),
                                    ("half-turn", half, (Rat(896, 1485), Rat(-1568, 6435)))):
    check(f"{name}: L_3^G", kern(3, "G", oc, "GGG", qd, oc, 2)/R32, v3)
    check(f"{name}: L_5^G", kern(5, "G", t5, "GGG", qd, oc, 2)/R52, v5)
# three quadrupoles, three octupoles in l=5,7
q1 = rand_comb(quad_basis)
four = R.project(x**4 + 2*x*y*z*z - y**3*z, 4, 4)
check("three gravitational quadrupoles: no response in l=2", R.seed_kernel((2, "G", rand_comb(quad_basis)), ((2, "G", q1),)*3), 0)
check("three gravitational quadrupoles: no response in l=4", R.seed_kernel((4, "G", four), ((2, "G", q1),)*3), 0)
o1 = rand_comb(oct_basis)
check("three gravitational octupoles: no response in l=5", R.seed_kernel((5, "G", rand_comb(five_basis)), ((3, "G", o1),)*3), 0)

# Six seed amplitudes for the degree-five response, Eq. (S42)
ints = []
for c, (target, kinds, same) in zip(maps5, COMBOS):
    Rl = R52 if target == "G" else R51
    r = [c[i]/Rl/lam5[i] for i in range(2)]
    assert r[0] == r[1]
    ints.append(r[0]*1235)
check("l=5 integers (1568, -606, 520 | 2040, -286, -272)", sp.Matrix(ints), sp.Matrix([1568, -606, 520, 2040, -286, -272]))
# second tower: g2 q = -k(M+Q)Q/2, g3 o = -(5/8)k^2(M+Q)O; amplitudes per k^4 (M+Q)^3 Q^2 O
amp = {"ggg": Rat(-5, 32), "eeg": Rat(-5, 32), "gee": Rat(-5, 32), "gge": Rat(5, 32), "geg": Rat(5, 32), "eee": Rat(5, 32)}
order = ("ggg", "eeg", "gee", "gge", "geg", "eee")
LG5 = [sum(amp[o_]*maps5[i][j]/R52 for i, o_ in enumerate(order[:3])) for j in range(2)]
LE5 = [sum(amp[o_]*maps5[i + 3][j]/R51 for i, o_ in enumerate(order[3:])) for j in range(2)]
check("second tower: L_5^G = -(3/16) k^4 (M+Q)^3 lambda_5", sp.Matrix(LG5), sp.Matrix([Rat(-3, 16)*v for v in lam5]))
check("second tower: L_5^E = -L_5^G", sp.Matrix(LE5), -sp.Matrix(LG5))
LG3 = [sum(amp[o_]*maps3[i][j]/R32 for i, o_ in enumerate(order[:3])) for j in range(3)]
LE3 = [sum(amp[o_]*maps3[i + 3][j]/R31 for i, o_ in enumerate(order[3:])) for j in range(3)]
check("second tower: L_3^G + L_3^E = (1/8) k^4 (M+Q)^3 lambda_3", sp.Matrix(LG3) + sp.Matrix(LE3), sp.Matrix([v/8 for v in lam3]))
# Selected electric and gravitational inputs, Eqs. (S61)-(S62)
N5 = [sp.factor(M*R52*a + Qc*R51*b_) for a, b_ in zip(LG5, LE5)]
P5 = [sp.factor(Qc*R52*a + M*R51*b_) for a, b_ in zip(LG5, LE5)]
check("Eq. (S62), lapse: -(2/24255)(7M+4Q) lambda_5", sp.Matrix(N5), sp.Matrix([-Rat(2, 24255)*(7*M + 4*Qc)*v for v in lam5]))
check("Eq. (S62), potential: -(2/24255)(4M+7Q) lambda_5", sp.Matrix(P5), sp.Matrix([-Rat(2, 24255)*(4*M + 7*Qc)*v for v in lam5]))
check("Eq. (S62), leading term at M=Q=1: -(16/2205)", -Rat(2, 24255)*8*11, -Rat(16, 2205))
N3 = [sp.factor(M*R32*a + Qc*R31*b_) for a, b_ in zip(LG3, LE3)]
P3m = [sp.factor(Qc*R32*a + M*R31*b_) for a, b_ in zip(LG3, LE3)]
exp3 = [-(5*M + 2*Qc)/49, (67*M + 26*Qc)/392, 11*(19*M + 8*Qc)/2646]
check("Selected tower, degree three before combining the two fields in Eq. (S61), lapse", sp.Matrix(N3), sp.Matrix(exp3))
check("Selected tower, degree three before combining the two fields in Eq. (S61), potential (M and Q exchanged)", sp.Matrix(P3m), sp.Matrix([e.subs({M: Qc, Qc: M}, simultaneous=True) for e in exp3]))
check("triangle and half-turn k^7 coefficients (-18/49, -16/147)",
      sp.Matrix([8*(Rat(-7, 49)*Rat(1, 5) + Rat(93, 392)*Rat(2, 7)*Rat(-1, 3) + Rat(297, 2646)*Rat(18, 35)*Rat(1, 11)), 0]),
      sp.Matrix([Rat(-18, 49), 0]))

# near extremality: dipole terms at k^7 (Q=1), from response.moment
a_, d_, o_ = sp.symbols("a d o")


def k7(l, h, data):
    dn, de = R.moment((l, h), data, maximum=7)
    return sp.expand(dn).coeff(k, 7), sp.expand(de).coeff(k, 7)


rows3, rhsN, rhsP, rows1, rhs1 = [], [], [], [], []
for _ in range(7):
    qd, dp, oc = rand_comb(quad_basis), rand_comb(dip_basis), rand_comb(oct_basis)
    # slow quadrupole Q = a qd (E2 = a/2 = -G2), balanced dipole D = E1 = d (G1 = E1/M), slow octupole O = o oc
    data = [(2, qd, -a_/2, a_/2), (1, dp, d_/M, d_), (3, oc, -5*o_/8, 5*o_/8)]
    h3, h1 = rand_comb(oct_basis), rand_comb(dip_basis)
    n3, p3 = k7(3, h3, data)
    H = {j: R.project(qd*qd, 4, j) for j in (0, 2, 4)}
    rows3.append([R.average(h3*dp*H[2]), R.average(h3*dp*H[4])])
    rhsN.append(sp.expand(n3).coeff(a_, 2).coeff(d_, 1)*R.average(h3*h3))
    rhsP.append(sp.expand(p3).coeff(a_, 2).coeff(d_, 1)*R.average(h3*h3))
    n1, p1 = k7(1, h1, data)
    rows1.append([R.average(h1*dp*H[0]), R.average(h1*dp*H[2]), 0, 0])
    rhs1.append(sp.expand(p1).coeff(a_, 2).coeff(d_, 1)*R.average(h1*h1))
    rows1.append([0, 0, R.average(h1*oc*H[2]), R.average(h1*oc*H[4])])
    rhs1.append(sp.expand(p1).coeff(a_, 2).coeff(o_, 1)*R.average(h1*h1))
    check_n1 = sp.expand(n1)
    assert check_n1 == 0, "mass dipole must vanish about the center of mass"
A3 = sp.Matrix(rows3)
for nm, rhs in (("lapse", rhsN), ("potential", rhsP)):
    b3 = sp.Matrix(rhs)
    s3 = (A3.T*A3).solve(A3.T*b3)
    assert all(v == 0 for v in A3*s3 - b3)
    check(f"dipole part at l=3, {nm}: (64/147, -16/49)", s3, sp.Matrix([Rat(64, 147), Rat(-16, 49)]))
A1, b1 = sp.Matrix(rows1), sp.Matrix(rhs1)
s1 = (A1.T*A1).solve(A1.T*b1)
assert all(v == 0 for v in A1*s1 - b1)
check("electric dipole at l=1: (-160/63, 40/9 | 80/63, -20/21)", s1, sp.Matrix([Rat(-160, 63), Rat(40, 9), Rat(80, 63), Rat(-20, 21)]))

# the k^9 identity for the triangle (no dipole): E9 - N9 + (3/14) D7 = -(16/735) lambda_3
qd, oc, t5 = tri
dn, de = R.moment((3, oc), [(2, qd, -a_/2, a_/2), (3, oc, -5*o_/8, 5*o_/8)])
dn, de = (sp.expand(v).coeff(a_, 2) for v in (dn, de))
D7, N9, E9 = dn.coeff(k, 7), dn.coeff(k, 9), de.coeff(k, 9)
check("triangle: D7 = -18/49 (times o)", D7, Rat(-18, 49)*o_)
check("triangle: E9 - N9 + (3/14) D7 = -(16/735) lambda_3, lambda_3 = -1/14", E9 - N9 + Rat(3, 14)*D7, -Rat(16, 735)*Rat(-1, 14)*o_)
qd, oc, t5 = half
dn, de = R.moment((3, oc), [(2, qd, -a_/2, a_/2), (3, oc, -5*o_/8, 5*o_/8)])
dn, de = (sp.expand(v).coeff(a_, 2) for v in (dn, de))
check("half-turn: D7 = -16/147 (times o)", dn.coeff(k, 7), Rat(-16, 147)*o_)
check("half-turn: E9 - N9 + (3/14) D7 = -(16/735) lambda_3, lambda_3 = 1/63",
      de.coeff(k, 9) - dn.coeff(k, 9) + Rat(3, 14)*dn.coeff(k, 7), -Rat(16, 735)*Rat(1, 63)*o_)

# the charging map on the background
v_, rho = sp.symbols("v rho", positive=True)
kk, MM, QQ = sp.symbols("k M Q", positive=True)
Ns = sp.sqrt((rho - kk)/(rho + kk))
mob = lambda zz: (zz - v_)/(1 - v_*zz)
u, w = mob(Ns), mob(-Ns)
sub = {v_: QQ/(MM + kk)}
Nphys = sp.simplify(((u - w)/2).subs(sub).subs(QQ, sp.sqrt(MM**2 - kk**2)))
Pphys = sp.simplify(((u + w)/2).subs(sub).subs(QQ, sp.sqrt(MM**2 - kk**2)))
check("charging map: lapse of Reissner-Nordstrom", sp.simplify(Nphys**2 - (rho**2 - kk**2)/(rho + MM)**2), 0)
check("charging map: potential -Q/(rho+M)", sp.simplify(Pphys + sp.sqrt(MM**2 - kk**2)/(rho + MM)), 0)

print(f"\n{sum(checks)} of {len(checks)} checks passed")
sys.exit(0 if all(checks) else 1)
