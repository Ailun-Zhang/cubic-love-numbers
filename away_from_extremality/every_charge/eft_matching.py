"""Worldline-EFT couplings from the cubic response of Schwarzschild (pure gravity, static tides).

Conventions (G = c = 1, M = 1 in the code; powers of M restored in the text):
  U = (1/2) ln(-g_tt).  Applied tide  U_ext = sum_l g_l r^l h_l(n) / M^l,  h_l a harmonic polynomial on the unit sphere.
  Tidal tensors  E_L = -d_L U_ext(0)  (sign as in B. Bucciotti, arXiv:2611.25059, Eq. (20)), so E_L = -g_l M^-l d_L H_l.
  Tidal action  S = int dtau Lag(E);  induced multipole  I_L = l! dLag/dE_L;  its field  U = -(2l-1)!!/l! I_L n^L / r^(l+1).
  The part of the cubic solution that breaks the inversion symmetry is the decaying mode  d_l(n) (M/r)^(l+1),  with
  d_l = R_l2 L_l  from the vertices of the route A.  Matching for every test tensor t_L = d_L H_test:
      D_t Lag = -(2l+1)/l! * M^(l+1) * <d_l(n) t(n)>,     t(n) = t_L n^L = l! h_test(n),    <.> the sphere average.

Checks: (i) the octupole sector must reproduce k_a = -16/2413125 and k_b = 32/289575 of arXiv:2611.25059 with
  Lag = (M^13/24) [k_a (E_ijk E_ijk)^2 + k_b E_ijk E_ilm E_jln E_kmn];
(ii) the three couplings of two quadrupoles and two octupoles, obtained from the octupole induced by (q, q, o), must
  also give the quadrupole induced by (q, o, o); (iii) no response for a common axis.

Run from this folder:  python -B eft_matching.py
"""
import itertools
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route_a"))
import sympy as sp
import response as R

Rat = sp.Rational
x, y, z, r2 = R.x, R.y, R.z, R.r2
GENS = (x, y, z)
rng = random.Random(2026120101)
I3 = range(3)


def const(p):
    return Rat(p.as_expr())


def tensor(H, l):
    """T_{i1...il} = d_{i1}...d_{il} H for a homogeneous polynomial H of degree l (constant, symmetric, trace-free)."""
    T = {}
    for idx in itertools.combinations_with_replacement(range(3), l):
        p = H
        for i in idx:
            p = p.diff(GENS[i])
        v = const(p)
        for perm in set(itertools.permutations(idx)):
            T[perm] = v
    return T


def dot2(A, B):
    return sum(A[i, j]*B[i, j] for i in I3 for j in I3)


def dot3(C, D):
    return sum(C[i, j, k]*D[i, j, k] for i in I3 for j in I3 for k in I3)


# ---- octupole sector -------------------------------------------------------------------------------------------
def P4(A, B, C, D):
    return (dot3(A, B)*dot3(C, D) + dot3(A, C)*dot3(B, D) + dot3(A, D)*dot3(B, C))/3


def Q4_raw(A, B, C, D):
    """A_ijk B_ilm C_jln D_kmn"""
    return sum(A[i, j, k]*B[i, l, m]*C[j, l, n]*D[k, m, n]
               for i in I3 for j in I3 for k in I3 for l in I3 for m in I3 for n in I3)


def Q4(A, B, C, D):
    args = (A, B, C, D)
    return sum(Q4_raw(*(args[p] for p in perm)) for perm in itertools.permutations(range(4)))/24


# ---- two quadrupoles and two octupoles -------------------------------------------------------------------------
def O1_raw(A, B, C, D):
    return dot2(A, B)*dot3(C, D)


def O2_raw(A, B, C, D):
    """A_ij B_jk C_ilm D_klm"""
    return sum(A[i, j]*B[j, k]*C[i, l, m]*D[k, l, m] for i in I3 for j in I3 for k in I3 for l in I3 for m in I3)


def O3_raw(A, B, C, D):
    """A_ij B_kl C_ikm D_jlm"""
    return sum(A[i, j]*B[k, l]*C[i, k, m]*D[j, l, m] for i in I3 for j in I3 for k in I3 for l in I3 for m in I3)


def O4_raw(A, B, C, D):
    """(A_ij C_ijm)(B_kl D_klm): a fourth contraction, expected to depend on the other three"""
    return sum(sum(A[i, j]*C[i, j, m] for i in I3 for j in I3)*sum(B[k, l]*D[k, l, m] for k in I3 for l in I3) for m in I3)


def sym(raw):
    return lambda A, B, C, D: (raw(A, B, C, D) + raw(B, A, C, D) + raw(A, B, D, C) + raw(B, A, D, C))/4


O = [sym(f) for f in (O1_raw, O2_raw, O3_raw)]
O4 = sym(O4_raw)


def basis(l):
    out = []
    for a in range(l + 1):
        for b in range(l + 1 - a):
            p = R.project(x**a*y**b*z**(l - a - b), l, l)
            if p:
                out.append(p)
    return out


BASIS = {l: basis(l) for l in (2, 3)}


def rand_h(l):
    while True:
        c = [rng.randint(-3, 3) for _ in BASIS[l]]
        f = sum((ci*b for ci, b in zip(c, BASIS[l])), R.A.zero)
        if f:
            return f


def kern(l, test, inputs, same):
    return Rat(R.seed_kernel((l, "G", test), tuple((d, "G", f) for d, f in inputs)))/same


def solve_exact(rows, rhs, names):
    A, b = sp.Matrix(rows), sp.Matrix(rhs)
    assert A.rank() == A.shape[1], ("degenerate sample", A.rank())
    sol = (A.T*A).solve(A.T*b)
    resid = A*sol - b
    assert all(v == 0 for v in resid), ("no exact solution", list(resid))
    return dict(zip(names, sol))


# sanity: <A(n) B(n)> = l!/(2l+1)!! A_L B_L for trace-free symmetric tensors, with A(n) = A_L n^L = l! h_A(n)
for l, dot in ((2, dot2), (3, dot3)):
    a, b = rand_h(l), rand_h(l)
    lhs = sp.factorial(l)**2*R.average(a*b)
    rhs = sp.factorial(l)/sp.factorial2(2*l + 1)*dot(tensor(a, l), tensor(b, l))
    assert lhs == rhs, (l, lhs, rhs)
print("pairing identity <A(n)B(n)> = l!/(2l+1)!! A_L B_L: checked for l = 2, 3")

# ---- (i) octupole sector: calibration against arXiv:2611.25059 ---------------------------------------------------
rows, rhs = [], []
for _ in range(6):
    o, h = rand_h(3), rand_h(3)
    To, Th = tensor(o, 3), tensor(h, 3)
    K = kern(3, h, ((3, o), (3, o), (3, o)), 6)           # tail coefficient of g3^3 on h
    rows.append([P4(To, To, To, Th), Q4(To, To, To, Th)])
    rhs.append(42*K*R.average(h*h))
oct_sol = solve_exact(rows, rhs, ("k_a", "k_b"))
print("octupole sector:", oct_sol, "  expected k_a = -16/2413125, k_b = 32/289575:",
      oct_sol["k_a"] == Rat(-16, 2413125) and oct_sol["k_b"] == Rat(32, 289575))
print("   50 k_a + 3 k_b =", 50*oct_sol["k_a"] + 3*oct_sol["k_b"], "   3150 k_b =", 3150*oct_sol["k_b"], "(c = 448/1287)")

# ---- (ii) two quadrupoles and two octupoles ----------------------------------------------------------------------
# independence of the contractions
samples = [(tensor(rand_h(2), 2), tensor(rand_h(2), 2), tensor(rand_h(3), 3), tensor(rand_h(3), 3)) for _ in range(8)]
Mat = sp.Matrix([[f(*s) for f in (*O, O4)] for s in samples])
print("rank of the four contractions O1..O4 on random data:", Mat.rank(), " null vector:", [v for v in Mat.nullspace()[0]])

rows, rhs = [], []
data = []
for _ in range(7):
    q, o, h = rand_h(2), rand_h(3), rand_h(3)
    Tq, To, Th = tensor(q, 2), tensor(o, 3), tensor(h, 3)
    K3 = kern(3, h, ((2, q), (2, q), (3, o)), 2)          # tail coefficient of g2^2 g3 on h, channel l = 3
    rows.append([f(Tq, Tq, To, Th) for f in O])
    rhs.append(14*K3*R.average(h*h))
mix = solve_exact(rows, rhs, ("kappa_1", "kappa_2", "kappa_3"))
print("mixed sector, from the octupole induced by two quadrupoles and an octupole:")
for k_, v in mix.items():
    print(f"   {k_} = {v} = {float(v):.6e}")

# reciprocity: the quadrupole induced by one quadrupole and two octupoles
worst = 0
for _ in range(5):
    q, o, h = rand_h(2), rand_h(3), rand_h(2)
    Tq, To, Th = tensor(q, 2), tensor(o, 3), tensor(h, 2)
    K2 = kern(2, h, ((2, q), (3, o), (3, o)), 2)          # tail coefficient of g2 g3^2 on h, channel l = 2
    lhs = sum(mix[f"kappa_{a + 1}"]*O[a](Tq, Th, To, To) for a in range(3))
    worst = max(worst, abs(lhs - 10*K2*R.average(h*h)))
print("reciprocity (quadrupole induced by q, o, o with the same couplings): largest mismatch", worst)

# (iii) common axis
P2, P3 = (3*z*z - r2)/2, (5*z**3 - 3*z*r2)/2
T2, T3 = tensor(P2, 2), tensor(P3, 3)
axis = [f(T2, T2, T3, T3) for f in O]
print("common axis: O_a(P2,P2;P3,P3) =", axis, "  sum kappa_a O_a =", sum(mix[f"kappa_{a + 1}"]*axis[a] for a in range(3)))
print("   induced octupole and quadrupole on the axis:",
      sum(mix[f"kappa_{a + 1}"]*O[a](T2, T2, T3, T3) for a in range(3)),
      sum(mix[f"kappa_{a + 1}"]*O[a](T2, T2, T3, T3) for a in range(3)))

# ---- the GR input of the mixed sector from the independent calculation -----------------------------------------
# the map L_3 = Pi_3[o (a0 H0 + a2 H2 + a4 H4)] is fixed by three values: triangle 392/165, half turn 896/1485, axis 0
T = x*(x*x - 3*y*y)
cases = (((3*z*z - r2)/2, T, Rat(392, 165)), ((x*x - y*y)/2, x*y*z, Rat(896, 1485)), (P2, P3, Rat(0)))
A = sp.Matrix([[R.average(o*o*R.project(q*q, 4, j))/R.average(o*o) for j in (0, 2, 4)] for q, o, v in cases])
a_ind = A.solve(sp.Matrix([v for q, o, v in cases]))
print("log map of the channel l = 3 from the three values of the independent calculation:", list(a_ind),
      "  ours: [224/33, -140/11, -112/27]")
