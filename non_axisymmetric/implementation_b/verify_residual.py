"""
Independent substitution of the truncated solution into the full Einstein-Maxwell equations.

Nothing from gnc_nonaxis.py is imported.  The exported coefficient functions are converted to
REAL stereographic coordinates (xi, eta), z = xi + i eta, and the metric and potential
    ds^2 = r^2 F dv^2 + 2 dv dr + 2 r H_A dv dx^A + gamma_AB dx^A dx^B,   A = r a dv + B_A dx^A
(levels 0..4 plus the r^4 log r terms) are differentiated analytically.  At rational points
(xi0, eta0) and rational r0 all first and second derivatives are exact rationals, and
    E_ab = R_ab - 2 (F_ac F_b^c - g_ab F^2/4),      M^b = nabla_a F^{ab}   (via Christoffel symbols),
    S = k ^ dk (twist of k = d/dv),  P = k ^ F (magnetic part)
are evaluated exactly (pointwise Ricci tensor from the jets, no series manipulations).
log r is a formal variable L with dL/dr = 1/r: the equations hold as identities in (r, L), so
L is given a rational value.  A component of scaling weight W must be O(r^(5+W)) for the
level-4 solution; the observed order is log2 |res(r0)| / |res(r0/2)|.
"""
import sys, json, math
from fractions import Fraction as Fr
import sympy as sp

case = sys.argv[1] if len(sys.argv) > 1 else "examplenum"
sol = json.load(open(f"solution_{case}.json"))
out = open(f"out_verify_residual_{case}.txt", "w")


def log(s):
    print(s, flush=True); out.write(s+"\n"); out.flush()


xi, eta, r, L = sp.symbols("xi eta r L", real=True)
zs, ws = sp.symbols("z w")
Jx = 1/(1 + xi**2 + eta**2)
FLD = ["F", "Hz", "Hw", "gzz", "gzw", "gww", "a", "Bz", "Bw"]
NL = len(sol["levels"]["F"])
NLOG = sol["n_log"]


def cf(d):
    """complex-coordinate component p(z,w) J^K as an expression in (xi, eta)"""
    p = sp.sympify(d["p"], locals={"z": zs, "w": ws})
    return sp.expand(p.subs({zs: xi + sp.I*eta, ws: xi - sp.I*eta}))*Jx**d["K"]


raw = {f: [cf(d) for d in sol["levels"][f]] + [cf(sol["log"][f])] for f in FLD}   # last entry: log part
I = sp.I


def comb(fun, *names):
    lst = []
    for k in range(NL+1):
        e = fun(*[raw[f][k] for f in names])
        num, den = sp.together(e).as_numer_denom()
        num = sp.expand(num)
        assert sp.im(num) == 0, "component is not real"
        lst.append(num/den)
    return lst


comp = {
    "F": comb(lambda x: x, "F"), "a": comb(lambda x: x, "a"),
    "Hx": comb(lambda p, q: p + q, "Hz", "Hw"), "Hy": comb(lambda p, q: I*(p - q), "Hz", "Hw"),
    "Bx": comb(lambda p, q: p + q, "Bz", "Bw"), "By": comb(lambda p, q: I*(p - q), "Bz", "Bw"),
    "gxx": comb(lambda p, t, q: p + 2*t + q, "gzz", "gzw", "gww"),
    "gyy": comb(lambda p, t, q: -p + 2*t - q, "gzz", "gzw", "gww"),
    "gxy": comb(lambda p, q: I*(p - q), "gzz", "gww"),
}
ANG = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
# symbolic angular derivatives, once
dcomp = {}
for nm_, lst in comp.items():
    for (i, j) in ANG:
        dl = []
        for e in lst:
            for _ in range(i):
                e = sp.diff(e, xi)
            for _ in range(j):
                e = sp.diff(e, eta)
            dl.append(e)
        dcomp[(nm_, i, j)] = dl


def rat(x):
    x = sp.sympify(x)
    if not x.is_Rational:
        x = sp.cancel(sp.expand(x))
    assert x.is_Rational, x
    return x


def jets_at(pt):
    """for each component and angular derivative order: polynomial in r and L (rational coefficients)"""
    sub = {xi: sp.Rational(pt[0].numerator, pt[0].denominator), eta: sp.Rational(pt[1].numerator, pt[1].denominator)}
    J = {}
    for key, dl in dcomp.items():
        vals = [rat(e.subs(sub)) for e in dl]
        J[key] = (sum(v*r**k for k, v in enumerate(vals[:NL])), vals[NL]*r**NLOG*L)
    return J


def Dr(e):
    return sp.diff(e, r) + sp.diff(e, L)/r


def build(J, r0, L0, uselog=True):
    """exact numeric g, dg, ddg, A, dA, ddA at (r0, L0); coordinates (v, r, xi, eta)"""
    rsub = {r: sp.Rational(r0.numerator, r0.denominator), L: sp.Rational(L0.numerator, L0.denominator)}

    def J2(nm_, i, j):
        p, lg = J[(nm_, i, j)]
        return p + lg if uselog else p

    def gcomp(i, j):
        g = [[sp.Integer(0)]*4 for _ in range(4)]
        g[0][0] = r**2*J2("F", i, j)
        g[0][1] = g[1][0] = sp.Integer(1 if (i, j) == (0, 0) else 0)
        g[0][2] = g[2][0] = r*J2("Hx", i, j)
        g[0][3] = g[3][0] = r*J2("Hy", i, j)
        g[2][2] = J2("gxx", i, j); g[3][3] = J2("gyy", i, j)
        g[2][3] = g[3][2] = J2("gxy", i, j)
        A = [r*J2("a", i, j), sp.Integer(0), J2("Bx", i, j), J2("By", i, j)]
        return g, A
    tab = {ij: gcomp(*ij) for ij in ANG}

    def num(e, nr):
        for _ in range(nr):
            e = Dr(e)
        val = sp.sympify(e).subs(rsub)
        return Fr(int(val.p), int(val.q))

    def cnt(idx):
        return idx.count(1), (idx.count(2), idx.count(3))
    g = [[num(tab[(0, 0)][0][a][b], 0) for b in range(4)] for a in range(4)]
    A = [num(tab[(0, 0)][1][a], 0) for a in range(4)]
    dg = [[[Fr(0)]*4 for _ in range(4)] for _ in range(4)]
    dA = [[Fr(0)]*4 for _ in range(4)]
    ddg = [[[[Fr(0)]*4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    ddA = [[[Fr(0)]*4 for _ in range(4)] for _ in range(4)]
    for c in range(1, 4):
        nr, ij = cnt((c,))
        for a_ in range(4):
            dA[c][a_] = num(tab[ij][1][a_], nr)
            for b in range(4):
                dg[c][a_][b] = num(tab[ij][0][a_][b], nr)
        for d in range(1, 4):
            nr, ij = cnt((c, d))
            for a_ in range(4):
                ddA[c][d][a_] = num(tab[ij][1][a_], nr)
                for b in range(4):
                    ddg[c][d][a_][b] = num(tab[ij][0][a_][b], nr)
    return g, dg, ddg, A, dA, ddA


def inv4(g):
    M = sp.Matrix(4, 4, lambda i, j: sp.Rational(g[i][j].numerator, g[i][j].denominator)).inv()
    return [[Fr(int(M[i, j].p), int(M[i, j].q)) for j in range(4)] for i in range(4)]


R4 = range(4)
NM = ["v", "r", "x", "y"]


def residuals(g, dg, ddg, A, dA, ddA):
    gi = inv4(g)
    dgi = [[[-sum(gi[a][p]*dg[e][p][q]*gi[q][d] for p in R4 for q in R4) for d in R4] for a in R4] for e in R4]
    low = [[[dg[b][d][c] + dg[c][d][b] - dg[d][b][c] for c in R4] for b in R4] for d in R4]
    Gam = [[[sum(gi[a][d]*low[d][b][c] for d in R4)/2 for c in R4] for b in R4] for a in R4]
    dGam = [[[[(sum(dgi[e][a][d]*low[d][b][c] for d in R4)
                + sum(gi[a][d]*(ddg[e][b][d][c] + ddg[e][c][d][b] - ddg[e][d][b][c]) for d in R4))/2
               for c in R4] for b in R4] for a in R4] for e in R4]
    Ric = [[sum(dGam[a][a][b][c] for a in R4) - sum(dGam[c][a][a][b] for a in R4)
            + sum(Gam[a][a][d]*Gam[d][b][c] for a in R4 for d in R4)
            - sum(Gam[a][c][d]*Gam[d][a][b] for a in R4 for d in R4) for c in R4] for b in R4]
    Fd = [[dA[a][b] - dA[b][a] for b in R4] for a in R4]
    dF = [[[ddA[c][a][b] - ddA[c][b][a] for b in R4] for a in R4] for c in R4]
    Fmix = [[sum(Fd[a][c]*gi[c][b] for c in R4) for b in R4] for a in R4]       # F_a^b
    Fup = [[sum(gi[a][c]*Fmix[c][b] for c in R4) for b in R4] for a in R4]
    F2 = sum(Fd[a][b]*Fup[a][b] for a in R4 for b in R4)
    res = {}
    for b in R4:
        for c in range(b, 4):
            T = 2*sum(Fmix[b][n]*Fd[c][n] for n in R4) - g[b][c]*F2/2
            res["E_"+NM[b]+NM[c]] = Ric[b][c] - T
    covF = [[[dF[m][a][b] - sum(Gam[c][m][a]*Fd[c][b] + Gam[c][m][b]*Fd[a][c] for c in R4) for b in R4]
             for a in R4] for m in R4]
    for n in R4:
        res["M_"+NM[n]] = sum(gi[m][a]*gi[n][b]*covF[m][a][b] for m in R4 for a in R4 for b in R4)
    kf = g[0]
    dk = [[dg[i][0][j] - dg[j][0][i] for j in R4] for i in R4]
    for (i, j, l) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
        nm_ = NM[i]+NM[j]+NM[l]
        res["S_"+nm_] = kf[i]*dk[j][l] + kf[j]*dk[l][i] + kf[l]*dk[i][j]
        res["P_"+nm_] = kf[i]*Fd[j][l] + kf[j]*Fd[l][i] + kf[l]*Fd[i][j]
    return res, F2


def weight(name):
    w = 0
    for ch in name.split("_")[1]:
        w += {"v": 1, "r": -1}.get(ch, 0)
    return -w if name.startswith("M_") else w


pts = [(Fr(1, 3), Fr(-2, 5)), (Fr(-3, 4), Fr(1, 7)), (Fr(0), Fr(0))]
L0 = Fr(5, 7)
rs = [Fr(1, 2**j) for j in (5, 6, 7, 8)]
log(__doc__)
for pt in pts:
    Jt = jets_at(pt)
    den = 1 + pt[0]**2 + pt[1]**2
    X, Y, Z = 2*pt[0]/den, 2*pt[1]/den, 2/den - 1
    log(f"\n=== point (xi, eta) = ({pt[0]}, {pt[1]}):  (X, Y, Z) = ({X}, {Y}, {Z});  formal L = {L0}")
    for uselog in (True, False):
        vals = [residuals(*build(Jt, r0, L0, uselog))[0] for r0 in rs]
        log(("WITH" if uselog else "WITHOUT") + " the r^4 log r terms: observed order log2|res(r)/res(r/2)| at r = 1/32, 1/64, 1/128"
            "  (solved through level 4 <=> order 5 + W)")
        for name in vals[0]:
            W = weight(name)
            seq = [v[name] for v in vals]
            if all(s == 0 for s in seq):
                log(f"   {name:6s} W={W:+d}: identically 0")
                continue
            ords = [f"{math.log2(abs(seq[i]/seq[i+1])):.3f}" if seq[i] != 0 and seq[i+1] != 0 else "n/a"
                    for i in range(len(rs)-1)]
            log(f"   {name:6s} W={W:+d}: orders {', '.join(ords)}  (5+W = {5+W});  |res(1/256)| = {float(abs(seq[-1])):.3e}")
    # coefficient of r^4 log r in F^2:  [F2(L0+1) - F2(L0)] / r^4  ->  c_log as r -> 0
    P3 = lambda t: (5*t**3 - 3*t)/2
    P5 = lambda t: (63*t**5 - 70*t**3 + 15*t)/8
    pred = None
    if case == "examplenum":
        pred = Fr(20, 63)*P3(Z) - Fr(1900, 693)*P5(Z) + Fr(475, 66)*Z*(X**4 - 6*X**2*Y**2 + Y**4)
    qs = []
    for r0 in [Fr(1, 2**j) for j in (8, 9, 10, 11, 12)]:
        Fa = residuals(*build(Jt, r0, L0, True))[1]
        Fb = residuals(*build(Jt, r0, L0+1, True))[1]
        qs.append((Fb-Fa)/r0**4)
    t = list(qs)
    for order in (1, 2, 3, 4):          # Richardson: remove r, r^2, r^3, r^4 corrections
        t = [(2**order*t[i+1] - t[i])/(2**order - 1) for i in range(len(t)-1)]
    log("   F_mn F^mn: [F2(L+1) - F2(L)]/r^4 at r = 2^-8..2^-12: " + ", ".join(f"{float(q):.10f}" for q in qs))
    log(f"      Richardson limit = {float(t[0]):.12f}"
        + (f";  predicted coefficient of r^4 log r = {pred} = {float(pred):.12f}" if pred is not None else ""))
