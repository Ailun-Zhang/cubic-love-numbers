"""
Static, axisymmetric, purely electric deformations of the extremal RN horizon
in Gaussian null coordinates (GNC), solved order by order in the affine
transverse coordinate r with exact rational arithmetic.

Metric (coordinates v, r, x = cos(theta), phi; M = Q = 1):
    ds^2 = r^2 F dv^2 + 2 dv dr + 2 r H dv dx + P dx^2/(1-x^2) + Q (1-x^2) dphi^2
    A    = Av dv + Ax dx,      Av = r * a(r,x),   Ax = B(r,x)
Field equations:  R_mn = 2 (F_ma F_n^a - g_mn F^2/4),   nabla_m F^{mn} = 0.
Background (AdS2 x S2):  F = -1, H = 0, P = Q = 1, a = 1, B = 0.

"Level n" = coefficient of r^n in (F, H, P, Q, a, B).  The scaling symmetry
r -> lambda r, v -> v/lambda of the background grades the equations: at level
n the level-n coefficients obey a LINEAR system on S^2 whose operator L_n
depends only on the background, with a source built from lower levels.  A
smooth (power-series) solution exists iff the source is in the range of L_n.
Otherwise a term  lambda * r^n log r * (kernel vector of L_n)  is forced;
since L[r^n log r k] = r^n log r L_n k + r^n (dL_n/dn) k = r^n (dL_n/dn) k, lambda is fixed by
        L_n y + lambda_i (dL_n/dn) k_i = - source.
The script solves this extended system exactly and reports lambda_i.

Regularity on S^2: all coefficient functions are polynomials in x and
P - Q is divisible by (1 - x^2).
Gauge: H = O(r^2) (fixes the horizon cross-section; allowed by staticity),
B(r=0) = 0, Av(r=0) = 0.
"""
import sys, time
from sympy import QQ, ring
from sympy.polys.matrices import DomainMatrix


class Ctx:
    def __init__(self, R, x, J, N):
        self.R, self.x, self.J, self.N = R, x, J, N
        self.s = 1 - x**2
        self.zero = R.zero
        self.one = R.one
        self.lin = False   # if True: generators beyond (x, J) are infinitesimal (keep degree <= 1)

    def dx(self, e):
        if e == 0:
            return self.zero
        return e.diff(self.x) + 2*self.x*self.J**2*e.diff(self.J)

    def filt(self, e):
        if not self.lin or e == 0:
            return e
        bad = [m for m in e.keys() if sum(m[2:]) > 1]
        if not bad:
            return e
        d = dict(e)
        for m in bad:
            del d[m]
        return self.R.from_dict(d)


class Ser:
    """power series in r truncated at r^N, coefficients in the ring"""
    __slots__ = ("c", "k")

    def __init__(self, k, c=None):
        self.k = k
        self.c = c if c is not None else [k.zero]*(k.N+1)

    @staticmethod
    def const(k, e):
        s = Ser(k)
        s.c = [k.R(e)] + [k.zero]*k.N
        return s

    def iszero(self):
        return all(e == 0 for e in self.c)

    def __add__(self, o):
        return Ser(self.k, [a+b for a, b in zip(self.c, o.c)])

    def __sub__(self, o):
        return Ser(self.k, [a-b for a, b in zip(self.c, o.c)])

    def __neg__(self):
        return Ser(self.k, [-a for a in self.c])

    def __mul__(self, o):
        k = self.k
        if not isinstance(o, Ser):
            return Ser(k, [a*o for a in self.c])
        N = k.N
        out = [k.zero]*(N+1)
        oc = o.c
        nzo = [j for j in range(N+1) if oc[j] != 0]
        for i, a in enumerate(self.c):
            if a == 0:
                continue
            for j in nzo:
                if i+j > N:
                    break
                out[i+j] = out[i+j] + a*oc[j]
        if k.lin:
            out = [k.filt(e) for e in out]
        return Ser(k, out)

    __rmul__ = __mul__

    def shift(self, m):
        k = self.k
        return Ser(k, ([k.zero]*m + self.c)[:k.N+1])

    def dr(self):
        k = self.k
        return Ser(k, [(i+1)*self.c[i+1] for i in range(k.N)] + [k.zero])

    def dx(self):
        k = self.k
        return Ser(k, [k.dx(e) for e in self.c])

    def inv(self):
        k = self.k
        assert self.c[0] == 1
        out = [k.one] + [k.zero]*k.N
        for n in range(1, k.N+1):
            acc = k.zero
            for i in range(1, n+1):
                if self.c[i] != 0 and out[n-i] != 0:
                    acc = acc + self.c[i]*out[n-i]
            out[n] = k.filt(-acc)
        return Ser(k, out)


def field_equations(k, F, H, P, Q, a, B, psi=None):
    """dict name -> Ser for the Einstein (E_..) and Maxwell (M_.) equations."""
    Z = Ser(k)
    s, J = k.s, k.J
    iP, iQ = P.inv(), Q.inv()
    g = [[Z]*4 for _ in range(4)]
    g[0][0] = F.shift(2)
    g[0][1] = g[1][0] = Ser.const(k, 1)
    g[0][2] = g[2][0] = H.shift(1)
    g[2][2] = P*J
    g[3][3] = Q*s
    gi = [[Z]*4 for _ in range(4)]
    gi[0][1] = gi[1][0] = Ser.const(k, 1)
    gi[1][1] = -F.shift(2) + (H*H*iP).shift(2)*s
    gi[1][2] = gi[2][1] = -(H*iP).shift(1)*s
    gi[2][2] = iP*s
    gi[3][3] = iQ*J

    def d(mu, f):
        if mu == 1:
            return f.dr()
        if mu == 2:
            return f.dx()
        return Z

    dg = [[[d(m, g[i][j]) for j in range(4)] for i in range(4)] for m in range(4)]
    low = [[[None]*4 for _ in range(4)] for _ in range(4)]
    for dd in range(4):
        for b in range(4):
            for c in range(b, 4):
                t = dg[b][dd][c] + dg[c][dd][b] - dg[dd][b][c]
                low[dd][b][c] = low[dd][c][b] = t
    Gam = [[[None]*4 for _ in range(4)] for _ in range(4)]
    for A_ in range(4):
        for b in range(4):
            for c in range(b, 4):
                acc = Z
                for dd in range(4):
                    if gi[A_][dd].iszero() or low[dd][b][c].iszero():
                        continue
                    acc = acc + gi[A_][dd]*low[dd][b][c]
                acc = acc*QQ(1, 2)
                Gam[A_][b][c] = Gam[A_][c][b] = acc
    tr = [Z]*4
    for c in range(4):
        acc = Z
        for A_ in range(4):
            acc = acc + Gam[A_][A_][c]
        tr[c] = acc
    Ric = {}
    for b in range(4):
        for c in range(b, 4):
            acc = Z
            for A_ in range(4):
                acc = acc + d(A_, Gam[A_][b][c])
            acc = acc - d(c, tr[b])
            for dd in range(4):
                if not tr[dd].iszero() and not Gam[dd][b][c].iszero():
                    acc = acc + tr[dd]*Gam[dd][b][c]
            for A_ in range(4):
                for dd in range(4):
                    if Gam[A_][c][dd].iszero() or Gam[dd][A_][b].iszero():
                        continue
                    acc = acc - Gam[A_][c][dd]*Gam[dd][A_][b]
            Ric[(b, c)] = acc
    Av = a.shift(1)
    Fd = [[Z]*4 for _ in range(4)]
    Fd[1][0] = Av.dr(); Fd[0][1] = -Fd[1][0]
    Fd[2][0] = Av.dx(); Fd[0][2] = -Fd[2][0]
    Fd[1][2] = B.dr();  Fd[2][1] = -Fd[1][2]
    Fm = [[Z]*4 for _ in range(4)]      # F_m^n
    for m in range(4):
        for n in range(4):
            acc = Z
            for A_ in range(4):
                if Fd[m][A_].iszero() or gi[A_][n].iszero():
                    continue
                acc = acc + Fd[m][A_]*gi[A_][n]
            Fm[m][n] = acc
    Fu = [[Z]*4 for _ in range(4)]      # F^{mn}
    for m in range(4):
        for n in range(4):
            acc = Z
            for A_ in range(4):
                if gi[m][A_].iszero() or Fm[A_][n].iszero():
                    continue
                acc = acc + gi[m][A_]*Fm[A_][n]
            Fu[m][n] = acc
    F2 = Z
    for m in range(4):
        for n in range(4):
            if Fd[m][n].iszero() or Fu[m][n].iszero():
                continue
            F2 = F2 + Fd[m][n]*Fu[m][n]
    field_equations.F2 = F2   # kept for diagnostics (kappaF.py)
    names = {0: "v", 1: "r", 2: "x", 3: "p"}
    eqs = {}
    Tem = {}
    for (b, c), Rbc in Ric.items():
        if (b, c) in [(0, 3), (1, 3), (2, 3)]:
            assert Rbc.iszero()
            continue
        acc = Z
        for n in range(4):
            if Fm[b][n].iszero() or Fd[c][n].iszero():
                continue
            acc = acc + Fm[b][n]*Fd[c][n]
        Tem[(b, c)] = acc*QQ(2) - (g[b][c]*F2)*QQ(1, 2)
        eqs["E_"+names[b]+names[c]] = Rbc - Tem[(b, c)]
    G = [Z, (P.dr()*iP + Q.dr()*iQ)*QQ(1, 2), (P.dx()*iP + Q.dx()*iQ)*QQ(1, 2), Z]
    for n in (0, 1, 2):
        acc = Z
        for m in range(4):
            if Fu[m][n].iszero():
                continue
            acc = acc + d(m, Fu[m][n]) + G[m]*Fu[m][n]
        eqs["M_"+names[n]] = acc
    if psi is not None:
        # minimally coupled massless scalar (control):  R_mn = 2 T^EM_mn + 2 d_m psi d_n psi,  Box psi = 0
        grad = [Z, psi.dr(), psi.dx(), Z]
        up = [Z]*4
        for m in range(4):
            acc = Z
            for n in range(4):
                if gi[m][n].iszero() or grad[n].iszero():
                    continue
                acc = acc + gi[m][n]*grad[n]
            up[m] = acc
        box = Z
        for m in range(4):
            box = box + d(m, up[m]) + G[m]*up[m]
        if FQUAD != 0:
            # gauge kinetic function f(psi) = 1 + FQUAD psi^2 (action R - f F^2 - 2 (d psi)^2):
            # R_mn = 2 f T^EM_mn + 2 d psi d psi,  nabla_m (f F^{mn}) = 0,  Box psi = f' F^2 / 4
            fm1 = (psi*psi)*FQUAD
            for (b_, c_), T_ in Tem.items():
                nm = "E_"+names[b_]+names[c_]
                eqs[nm] = eqs[nm] - fm1*T_
            dfm = [Z, fm1.dr(), fm1.dx(), Z]
            for n in (0, 1, 2):
                acc = eqs["M_"+names[n]] + fm1*eqs["M_"+names[n]]
                for m in range(4):
                    if not dfm[m].iszero() and not Fu[m][n].iszero():
                        acc = acc + dfm[m]*Fu[m][n]
                eqs["M_"+names[n]] = acc
            box = box - (psi*F2)*(FQUAD/2)
        if CUBIC != 0:
            # potential U = CUBIC * psi^3:  R_mn = ... + g_mn U,   Box psi = U'/2
            box = box - (psi*psi)*(QQ(3)*CUBIC/2)
        eqs["Box"] = box
        idx = {"v": 0, "r": 1, "x": 2, "p": 3}
        for nm in list(eqs):
            if nm.startswith("E_"):
                b_, c_ = idx[nm[2]], idx[nm[3]]
                if not grad[b_].iszero() and not grad[c_].iszero():
                    eqs[nm] = eqs[nm] - (grad[b_]*grad[c_])*QQ(2)
                if CUBIC != 0 and not g[b_][c_].iszero():
                    eqs[nm] = eqs[nm] - (g[b_][c_]*(psi*psi*psi))*CUBIC
    return eqs


KJ = 6   # common power of (1-x^2) used to clear J = 1/(1-x^2) in every equation


def clearJ(k, e):
    """multiply by (1-x^2)^KJ and set J -> 1 (same KJ for operator and source)"""
    if e == 0:
        return e
    R = k.R
    jidx = R.gens.index(k.J)
    assert max(m[jidx] for m in e.keys()) <= KJ
    spow = [R.one]
    for i in range(KJ):
        spow.append(spow[-1]*k.s)
    parts = {}
    for m, c in e.terms():
        j = m[jidx]
        mm = list(m); mm[jidx] = 0
        parts.setdefault(j, {})[tuple(mm)] = c
    out = R.zero
    for j, dct in parts.items():
        out = out + R.from_dict(dct)*spow[KJ-j]
    return out


# equation component X at level n is the coefficient of r^(n + W[X])
W = {"E_vv": 2, "E_vr": 0, "E_vx": 1, "E_rr": -2, "E_rx": -1, "E_xx": 0, "E_pp": 0,
     "M_v": -1, "M_r": 1, "M_x": 0, "Box": 0}
FUN = ["F", "H", "Q", "Wd", "a", "B"]   # P = Q + (1-x^2) Wd
FQUAD = QQ(0)                           # kappa in f(psi) = 1 + kappa psi^2 multiplying F^2 (second control)
CUBIC = QQ(0)                           # coefficient of the psi^3 potential in the scalar control
SCALAR = False                          # set True (and append "S" to FUN) for the scalar control
NPAR = 2                                # free parameters per level (3 with the scalar)


def linear_operator(n, D, gaugeH1=True):
    """dict label -> row (dict col -> QQ) of the level-n operator on the polynomial
    coefficients (degree <= D) of the six level-n functions; label = (equation, x-power)."""
    unames = [f"u_{f}_{d}" for f in FUN for d in range(D+1)]
    R, *gens = ring(["x", "J"] + unames, QQ)
    x, J = gens[0], gens[1]
    us = gens[2:]
    k = Ctx(R, x, J, n+3)
    k.lin = True
    poly = {}
    for fi, f in enumerate(FUN):
        e = R.zero
        for dgr in range(D+1):
            e = e + us[fi*(D+1)+dgr]*x**dgr
        poly[f] = e

    def mk(c0, top):
        s = Ser(k)
        s.c = [R(c0)] + [R.zero]*k.N
        s.c[n] = s.c[n] + top
        return s
    F = mk(-1, poly["F"]); H = mk(0, poly["H"]); Q = mk(1, poly["Q"])
    P = mk(1, poly["Q"] + k.s*poly["Wd"]); a = mk(1, poly["a"]); B = mk(0, poly["B"])
    psi = mk(0, poly["S"]) if SCALAR else None
    eqs = field_equations(k, F, H, P, Q, a, B, psi)
    out = {}
    for name, E in eqs.items():
        p = n + W[name]
        for q in range(k.N+1):          # grading check: linear terms only at power p
            if q == p or E.c[q] == 0:
                continue
            for m, c in E.c[q].terms():
                assert sum(m[2:]) != 1, (name, q, p)
        if p < 0:
            continue
        e = clearJ(k, E.c[p])
        byx = {}
        for m, c in e.terms():
            deg = sum(m[2:])
            assert deg == 1, ("background not a solution", name)
            byx.setdefault(m[0], {})[m[2:].index(1)] = c
        for xp, row in byx.items():
            out[(name, xp)] = row
    if gaugeH1 and n == 1:
        fi = FUN.index("H")
        for dgr in range(D+1):
            out[("gauge_H1", dgr)] = {fi*(D+1)+dgr: QQ(1)}
    return out, len(us)


def source(kctx, funcs, n):
    """coefficient of r^(n+W) of the equations on the known lower levels:
    dict (name, xpower) -> ring element in the free parameters"""
    eqs = field_equations(kctx, *funcs)
    R = kctx.R
    out = {}
    for name, E in eqs.items():
        p = n + W[name]
        if p < 0:
            continue
        e = clearJ(kctx, E.c[p])
        byx = {}
        for m, c in e.terms():
            mm = list(m); xp = mm[0]; mm[0] = 0
            byx.setdefault(xp, {})[tuple(mm)] = c
        for xp, dct in byx.items():
            out[(name, xp)] = R.from_dict(dct)
    return out


def solve_level(n, D, kctx, funcs_series, pars, log, gaugeH1=True):
    R = kctx.R
    x = kctx.x
    t0 = time.time()
    Mn, nu = linear_operator(n, D, gaugeH1)
    Mp, _ = linear_operator(n+1, D, False)
    Mm, _ = linear_operator(n+3, D, False)
    Mpp, _ = linear_operator(n+2, D, False)
    labels = list(Mn.keys())
    lab_index = {lab: i for i, lab in enumerate(labels)}

    def ent(Md, lab, j):
        return Md.get(lab, {}).get(j, QQ(0))
    # dL_n/dn = (-3 L_n + 4 L_{n+1} - L_{n+2})/2, exact since entries are quadratic in n (third difference checked with L_{n+3})
    alllabs = set(Mn) | set(Mp) | set(Mm) | set(Mpp)
    dM = {}
    for lab in alllabs:
        if lab[0] == "gauge_H1":
            continue
        cols = set()
        for Md in (Mn, Mp, Mm, Mpp):
            cols |= set(Md.get(lab, {}).keys())
        row = {}
        for j in cols:
            a0, a1, a2, a3 = ent(Mn, lab, j), ent(Mp, lab, j), ent(Mpp, lab, j), ent(Mm, lab, j)
            assert a3 - 3*a2 + 3*a1 - a0 == 0, ("operator not quadratic in n", lab, j)
            dv = (-3*a0 + 4*a1 - a2)/2
            if dv != 0:
                row[j] = dv
        if row:
            dM[lab] = row
    for lab in dM:
        if lab not in lab_index:
            labels.append(lab); lab_index[lab] = len(labels)-1
    rows = [Mn.get(lab, {}) for lab in labels]

    def ser(lst):
        s = Ser(kctx); s.c = (list(lst) + [R.zero]*(kctx.N+1))[:kctx.N+1]
        return s
    fsr = [ser(funcs_series[f]) for f in ["F", "H", "P", "Q", "a", "B"] + (["S"] if SCALAR else [])]
    src = source(kctx, fsr, n)
    b = [R.zero]*len(rows)
    for lab, e in src.items():
        if e == 0:
            continue
        if lab not in lab_index:
            rows.append({}); labels.append(lab); lab_index[lab] = len(rows)-1; b.append(R.zero)
        b[lab_index[lab]] = -e
    m = len(rows)
    t1 = time.time()
    base = [[QQ(0)]*nu for _ in range(m)]
    for i, row in enumerate(rows):
        for j, c in row.items():
            base[i][j] = QQ(c)
    rr0, piv0 = DomainMatrix(base, (m, nu), QQ).rref()
    rr0 = rr0.to_list()
    free = [j for j in range(nu) if j not in piv0]
    nullvecs = []
    for f in free:
        v = [QQ(0)]*nu
        v[f] = QQ(1)
        for i, pc in enumerate(piv0):
            if rr0[i][f] != 0:
                v[pc] = -rr0[i][f]
        nullvecs.append(v)
    nk = len(nullvecs)
    assert nk <= len(pars), (n, nk)
    logcols = []
    for v in nullvecs:
        colv = [QQ(0)]*m
        for lab, row in dM.items():
            acc = QQ(0)
            for j, c in row.items():
                if v[j] != 0:
                    acc += c*v[j]
            colv[lab_index[lab]] = acc
        logcols.append(colv)
    ne = nu + nk
    aug = []
    for i in range(m):
        r_ = base[i] + [lc[i] for lc in logcols] + [QQ(0)]*m
        r_[ne+i] = QQ(1)
        aug.append(r_)
    rr, pivots = DomainMatrix(aug, (m, ne+m), QQ).rref()
    rr = rr.to_list()
    piv_cols = [p for p in pivots if p < ne]
    rank = len(piv_cols)
    rank_gain = rank - len(piv0)

    def Tb(i):
        acc = R.zero
        row = rr[i]
        for jj in range(m):
            c = row[ne+jj]
            if c != 0 and b[jj] != 0:
                acc = acc + b[jj]*c
        return acc
    sol = [R.zero]*ne
    for i, pc in enumerate(piv_cols):
        sol[pc] = Tb(i)
    lambdas = sol[nu:]
    for i in range(rank, m):
        assert Tb(i) == 0, "system inconsistent even with log terms"
    assert all(nu+i in piv_cols for i in range(nk)), "log coefficients not determined"
    for v, p in zip(nullvecs, pars):
        for j in range(nu):
            if v[j] != 0:
                sol[j] = sol[j] + p*v[j]
    new = {}
    for fi, f in enumerate(FUN):
        e = R.zero
        for dgr in range(D+1):
            c = sol[fi*(D+1)+dgr]
            if c != 0:
                e = e + c*x**dgr
        new[f] = e
    new["P"] = new["Q"] + kctx.s*new["Wd"]
    maxdeg = 0
    xi = R.gens.index(x)
    for f in ["F", "H", "Q", "P", "a", "B"] + (["S"] if SCALAR else []):
        funcs_series[f].append(new[f])
        if new[f] != 0:
            maxdeg = max(maxdeg, max(mm[xi] for mm in new[f].keys()))
    kdesc = []
    for v in nullvecs:
        dsc = {}
        for fi, f in enumerate(FUN):
            cs = [v[fi*(D+1)+dgr] for dgr in range(D+1)]
            while cs and cs[-1] == 0:
                cs.pop()
            if cs:
                dsc[f] = [str(c) for c in cs]
        kdesc.append(dsc)
    log(f"level {n}: D={D}, unknowns={nu}, equations={m}, rank(L_n)={len(piv0)}, nullity={nk}, "
        f"rank gain from the {nk} log columns={rank_gain}, max x-degree of solution={maxdeg}  "
        f"[setup {t1-t0:.1f}s, total {time.time()-t0:.1f}s]")
    return lambdas, kdesc, rank_gain


def run(NMAX, param_values=None, Dfun=lambda n: 2*n+4, gaugeH1=True, logf=None, tag="", verbose=True):
    """param_values: dict name -> rational to specialise some free parameters (others symbolic)."""
    names = [f"q{n}_{i}" for n in range(1, NMAX+1) for i in range(1, NPAR+1)]
    R, *gens = ring(["x", "J"] + names, QQ)
    x, J = gens[0], gens[1]
    P_ = dict(zip(names, gens[2:]))
    if param_values:
        for nm, val in param_values.items():
            if nm in P_:
                P_[nm] = R(QQ(int(val.p), int(val.q)) if hasattr(val, "p") else QQ(val))

    def log(s):
        print(s, flush=True)
        if logf:
            logf.write(s+"\n"); logf.flush()
    log(f"=== run {tag}: NMAX={NMAX}, specialised={param_values}")
    fs = {"F": [R(-1)], "H": [R(0)], "Q": [R(1)], "P": [R(1)], "a": [R(1)], "B": [R(0)], "S": [R(0)]}
    alllam = {}
    for n in range(1, NMAX+1):
        k = Ctx(R, x, J, n+3)
        pars = [P_[f"q{n}_{i}"] for i in range(1, NPAR+1)]
        lambdas, kdesc, gain = solve_level(n, Dfun(n), k, fs, pars, log, gaugeH1)
        for i, dsc in enumerate(kdesc):
            log(f"   kernel vector q{n}_{i+1}: {dsc}")
        if verbose:
            for f in ["F", "H", "P", "Q", "a", "B"] + (["S"] if SCALAR else []):
                log(f"   {f}_{n} = {fs[f][n].as_expr()}")
        for i, lam in enumerate(lambdas):
            log(f"   coefficient of r^{n} log r * (kernel vector q{n}_{i+1}):  lambda = {lam.as_expr()}")
        log(f"   level {n}: " + ("NO logarithm (all lambda vanish identically in the free data)"
                                 if all(l == 0 for l in lambdas) else "LOGARITHM FORCED"))
        alllam[n] = lambdas
    return fs, alllam, (R, x, J)


if __name__ == "__main__":
    NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with open(f"out_gnc_series_N{NMAX}.txt", "w") as lf:
        run(NMAX, logf=lf, tag="all free data symbolic", verbose=(NMAX <= 3))
