"""
Static, purely electric deformations of the extremal Reissner-Nordstrom horizon
(4D Einstein-Maxwell, Lambda = 0, M = Q = 1) with FULL angular dependence,
solved level by level in Gaussian null coordinates with exact rational arithmetic.

Chart (v, r, z, w):  z = tan(theta/2) e^{i phi},  w = conj(z)  (complex stereographic
coordinates of the unit sphere, treated as two independent formal variables),
    J = 1/(1 + z w),   X + iY = 2 z J,   X - iY = 2 w J,   Z = 2 J - 1,
    round metric dOmega^2 = 4 J^2 dz dw.
Ansatz (static: nothing depends on v):
    ds^2 = r^2 F dv^2 + 2 dv dr + 2 r H_A dv dx^A + gamma_AB dx^A dx^B
    A    = r a dv + B_A dx^A                                  (A, B in {z, w})
Field equations:  R_mn = 2 (F_ma F_n^a - g_mn F^2/4),   nabla_m F^{mn} = 0.
Background (AdS2 x S2):  F = -1, H = 0, gamma = round, a = 1, B = 0.

Grading.  r -> lambda r, v -> v/lambda is a symmetry of the background.  Every
tensor component is stored as  sum_k c_k r^(k + off)  with a fixed offset
(+1 per lower v, -1 per lower r, opposite for upper indices) so that k is the
LEVEL; all products are truncated in the level.  The level-n coefficients obey
    L_n y_n = - S_n[lower levels]
with L_n the linearisation about the background (block diagonal in (l, m),
computed once with a symbolic exponent nu) and S_n the nonlinear source.
If S_n is not in the range of L_n a term  lambda r^n log r k  along the kernel
is forced, and  L[r^n log r k] = r^n (dL/dnu)|_{nu=n} k  fixes lambda.

Sphere functions: f = p(z, w) J^K, stored as the pair (p, K) ("SF").
Unknowns of level n per harmonic e_{lm} (9 amplitudes u1..u9):
    F = u1 e,  a = u2 e,  gamma_zw = 2 J^2 u3 e,
    H_z = u4 d_z e, H_w = u5 d_w e,  B_z = u6 d_z e, B_w = u7 d_w e,
    gamma_zz = u8 D_z D_z e,  gamma_ww = u9 D_w D_w e.
Harmonic basis:  e_{l,m} = (X+iY)^m P_l^{(m)}(Z)  (m >= 0),
                 e_{l,-m} = (X-iY)^m P_l^{(m)}(Z),  P_l^{(m)} = d^m P_l / dZ^m.
Gauge: g_vr = 1 (r affine), A_r = 0, B(r=0) = 0, Phi_H = 0 (a regular), round
horizon cross-section, and H_A = O(r) i.e. g_vA = O(r^3) (level-1 H = 0), which
fixes the horizon cross-section v -> v + f(angles).
Free data: A_{n,l,m} = coefficient of e_{l,m} in the level-n coefficient of a,
for l = n-1 and l = n+1 (the two kernel multiplets of L_n).
"""
import sys, time, json
from sympy import QQ, ring, legendre_poly, Symbol, Poly
from sympy.polys.matrices import DomainMatrix

NU_ = 9
PARAM_NAMES = []          # set by init()
R = None


def init(param_names=()):
    global R, z, w, nu, us, PARS, OPW, IZ, IW, INU, IU0, IP0, NG, PARAM_NAMES, _opw
    PARAM_NAMES = list(param_names)
    names = ["z", "w", "nu"] + [f"u{i}" for i in range(1, NU_+1)] + PARAM_NAMES
    R, *gens = ring(names, QQ)
    z, w, nu = gens[0], gens[1], gens[2]
    us = gens[3:3+NU_]
    PARS = dict(zip(PARAM_NAMES, gens[3+NU_:]))
    OPW = 1 + z*w
    IZ, IW, INU, IU0, IP0, NG = 0, 1, 2, 3, 3+NU_, len(gens)
    _opw = [R.one]
    _basis_cache.clear(); _lin_cache.clear()


def opw_pow(k):
    while len(_opw) <= k:
        _opw.append(_opw[-1]*OPW)
    return _opw[k]


class SF:
    """sphere function p(z,w) * J^K"""
    __slots__ = ("p", "K")

    def __init__(self, p, K=0):
        self.p = p
        self.K = K if p != 0 else 0

    def iszero(self):
        return self.p == 0

    def __add__(self, o):
        if self.p == 0:
            return o
        if o.p == 0:
            return self
        if self.K == o.K:
            return SF(self.p + o.p, self.K)
        if self.K > o.K:
            return SF(self.p + o.p*opw_pow(self.K-o.K), self.K)
        return SF(self.p*opw_pow(o.K-self.K) + o.p, o.K)

    def __neg__(self):
        return SF(-self.p, self.K)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if isinstance(o, SF):
            if self.p == 0 or o.p == 0:
                return SFZ
            return SF(self.p*o.p, self.K+o.K)
        return SF(self.p*o, self.K)

    __rmul__ = __mul__

    def dz(self):
        if self.p == 0:
            return SFZ
        return SF(self.p.diff(z)*OPW - self.K*w*self.p, self.K+1)

    def dw(self):
        if self.p == 0:
            return SFZ
        return SF(self.p.diff(w)*OPW - self.K*z*self.p, self.K+1)

    def norm(self):
        """strip common factors (1+zw): minimal K"""
        if self.p == 0:
            return SFZ
        p, K = self.p, self.K
        while True:
            q, rem = p.div(OPW)
            if rem != 0:
                break
            p, K = q, K-1
        return SF(p, K)

    def lift(self, K):
        assert K >= self.K
        return self.p*opw_pow(K-self.K)


class _Z:
    pass


SFZ = None


def _mk_consts():
    global SFZ
    SFZ = SF(R.zero, 0)


class Ctx:
    def __init__(self, N, lin=False):
        self.N = N
        self.lin = lin
        if lin:
            assert N == 1
            self.exps = [R.zero, nu]
        else:
            self.exps = [R(k) for k in range(N+1)]


class Ser:
    """sum_k c[k] r^(k+off), k = level 0..N; off None for the zero series"""
    __slots__ = ("k", "off", "c")

    def __init__(self, k, off=None, c=None):
        self.k = k
        self.off = off
        self.c = c if c is not None else [SFZ]*(k.N+1)

    @staticmethod
    def const(k, sf, off=0):
        return Ser(k, off, [sf] + [SFZ]*k.N)

    def iszero(self):
        return self.off is None or all(e.p == 0 for e in self.c)

    def __add__(self, o):
        if self.iszero():
            return o
        if o.iszero():
            return self
        assert self.off == o.off, (self.off, o.off)
        return Ser(self.k, self.off, [a+b for a, b in zip(self.c, o.c)])

    def __neg__(self):
        return Ser(self.k, self.off, [-a for a in self.c])

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        k = self.k
        if not isinstance(o, Ser):
            return Ser(k, self.off, [a*o for a in self.c])
        if self.iszero() or o.iszero():
            return Ser(k)
        N = k.N
        out = [SFZ]*(N+1)
        nzo = [j for j in range(N+1) if o.c[j].p != 0]
        for i, a in enumerate(self.c):
            if a.p == 0:
                continue
            for j in nzo:
                if i+j > N:
                    break
                out[i+j] = out[i+j] + a*o.c[j]
        return Ser(k, self.off+o.off, out)

    __rmul__ = __mul__

    def dr(self):
        if self.iszero():
            return Ser(self.k)
        k = self.k
        return Ser(k, self.off-1, [SF(a.p*(k.exps[i]+self.off), a.K) for i, a in enumerate(self.c)])

    def dz(self):
        if self.iszero():
            return Ser(self.k)
        return Ser(self.k, self.off, [a.dz() for a in self.c])

    def dw(self):
        if self.iszero():
            return Ser(self.k)
        return Ser(self.k, self.off, [a.dw() for a in self.c])

    def norm(self):
        if self.iszero():
            return Ser(self.k)
        return Ser(self.k, self.off, [a.norm() for a in self.c])

    def inv(self):
        k = self.k
        c0 = self.c[0].norm()
        assert c0.p == 1 and c0.K == 0 and self.off == 0
        out = [SF(R.one, 0)] + [SFZ]*k.N
        for n in range(1, k.N+1):
            acc = SFZ
            for i in range(1, n+1):
                if self.c[i].p != 0 and out[n-i].p != 0:
                    acc = acc + self.c[i]*out[n-i]
            out[n] = (-acc).norm()
        return Ser(k, 0, out)


NAMES = "vrzw"


def field_equations(k, F, Hz, Hw, gzz, gzw, gww, a, Bz, Bw):
    """returns dict name -> Ser (Einstein E_ab, Maxwell M_a) and the scalar F_mn F^mn"""
    Z = Ser(k)
    one = Ser.const(k, SF(R.one, 0))
    g = [[Z]*4 for _ in range(4)]
    g[0][0] = F
    g[0][1] = g[1][0] = one
    g[0][2] = g[2][0] = Hz
    g[0][3] = g[3][0] = Hw
    g[2][2] = gzz
    g[2][3] = g[3][2] = gzw
    g[3][3] = gww
    Delta = ((gzw*gzw - gzz*gww)*SF(R(QQ(1, 4)), -4)).norm()
    pref = Delta.inv()*SF(R(QQ(-1, 4)), -4)
    izz = (pref*gww).norm(); iww = (pref*gzz).norm(); izw = (-(pref*gzw)).norm()
    Hupz = izz*Hz + izw*Hw
    Hupw = izw*Hz + iww*Hw
    gi = [[Z]*4 for _ in range(4)]
    gi[0][1] = gi[1][0] = one
    gi[1][1] = (-F + Hz*Hupz + Hw*Hupw).norm()
    gi[1][2] = gi[2][1] = (-Hupz).norm()
    gi[1][3] = gi[3][1] = (-Hupw).norm()
    gi[2][2] = izz; gi[2][3] = gi[3][2] = izw; gi[3][3] = iww

    def d(mu, f):
        if mu == 1:
            return f.dr()
        if mu == 2:
            return f.dz()
        if mu == 3:
            return f.dw()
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
                acc = (acc*QQ(1, 2)).norm()
                Gam[A_][b][c] = Gam[A_][c][b] = acc
    tr = [Z]*4
    for c in range(4):
        acc = Z
        for A_ in range(4):
            acc = acc + Gam[A_][A_][c]
        tr[c] = acc.norm()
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
    Fd = [[Z]*4 for _ in range(4)]
    Fd[1][0] = a.dr(); Fd[0][1] = -Fd[1][0]
    Fd[2][0] = a.dz(); Fd[0][2] = -Fd[2][0]
    Fd[3][0] = a.dw(); Fd[0][3] = -Fd[3][0]
    Fd[1][2] = Bz.dr(); Fd[2][1] = -Fd[1][2]
    Fd[1][3] = Bw.dr(); Fd[3][1] = -Fd[1][3]
    Fd[2][3] = Bw.dz() - Bz.dw(); Fd[3][2] = -Fd[2][3]
    Fm = [[Z]*4 for _ in range(4)]      # F_m^n
    for m in range(4):
        for n in range(4):
            acc = Z
            for A_ in range(4):
                if Fd[m][A_].iszero() or gi[A_][n].iszero():
                    continue
                acc = acc + Fd[m][A_]*gi[A_][n]
            Fm[m][n] = acc.norm()
    Fu = [[Z]*4 for _ in range(4)]      # F^{mn}
    for m in range(4):
        for n in range(4):
            acc = Z
            for A_ in range(4):
                if gi[m][A_].iszero() or Fm[A_][n].iszero():
                    continue
                acc = acc + gi[m][A_]*Fm[A_][n]
            Fu[m][n] = acc.norm()
    F2 = Z
    for m in range(4):
        for n in range(4):
            if Fd[m][n].iszero() or Fu[m][n].iszero():
                continue
            F2 = F2 + Fd[m][n]*Fu[m][n]
    F2 = F2.norm()
    eqs = {}
    for (b, c), Rbc in Ric.items():
        acc = Z
        for n in range(4):
            if Fm[b][n].iszero() or Fd[c][n].iszero():
                continue
            acc = acc + Fm[b][n]*Fd[c][n]
        T = acc*QQ(2) - (g[b][c]*F2)*QQ(1, 2)
        eqs["E_"+NAMES[b]+NAMES[c]] = (Rbc - T).norm()
    for n in range(4):
        acc = Z
        for m in range(4):
            if Fu[m][n].iszero():
                continue
            acc = acc + d(m, Fu[m][n]) + tr[m]*Fu[m][n]
        eqs["M_"+NAMES[n]] = acc.norm()
    # staticity (twist-free Killing field k = d/dv) and purely electric field:
    #   k ^ dk = 0,   k ^ F = 0,   k_flat = g_{v mu} dx^mu
    if STATIC:
        kf = [g[0][0], g[0][1], g[0][2], g[0][3]]
        dk = [[d(i, kf[j]) - d(j, kf[i]) for j in range(4)] for i in range(4)]
        for (i, j, l) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
            nm = NAMES[i]+NAMES[j]+NAMES[l]
            eqs["S_"+nm] = (kf[i]*dk[j][l] + kf[j]*dk[l][i] + kf[l]*dk[i][j]).norm()
            eqs["P_"+nm] = (kf[i]*Fd[j][l] + kf[j]*Fd[l][i] + kf[l]*Fd[i][j]).norm()
    return eqs, F2


STATIC = True

# ---------------------------------------------------------------- harmonics
_basis_cache = {}
FIELDS = ["F", "Hz", "Hw", "gzz", "gzw", "gww", "a", "Bz", "Bw"]
OFF = {"F": 2, "Hz": 1, "Hw": 1, "gzz": 0, "gzw": 0, "gww": 0, "a": 1, "Bz": 0, "Bw": 0}


def sfZ():
    return SF(1 - z*w, 1)


def harm(l, m):
    """e_{l,m} as SF"""
    key = (l, m)
    if key in _basis_cache:
        return _basis_cache[key]
    am = abs(m)
    assert am <= l
    t = Symbol("t")
    P = Poly(legendre_poly(l, t), t, domain="QQ")
    for _ in range(am):
        P = P.diff(t)
    Zs = sfZ()
    acc = SFZ
    for c in P.all_coeffs():           # Horner
        acc = acc*Zs + SF(R(QQ(c.p, c.q)), 0)
    v = z if m >= 0 else w
    acc = (acc*SF(R(2**am)*v**am, am)).norm()
    _basis_cache[key] = acc
    return acc


def basis_fields(l, m):
    """the 9 field shapes for the harmonic (l,m): list of (field name, SF)"""
    e = harm(l, m)
    ez, ew = e.dz().norm(), e.dw().norm()
    twoJ2 = SF(R(2), 2)
    twowJ = SF(2*w, 1); twozJ = SF(2*z, 1)
    ezz = (ez.dz() + twowJ*ez).norm()
    eww = (ew.dw() + twozJ*ew).norm()
    return [("F", e), ("a", e), ("gzw", (twoJ2*e).norm()), ("Hz", ez), ("Hw", ew),
            ("Bz", ez), ("Bw", ew), ("gzz", ezz), ("gww", eww)]


def background(k):
    one = SF(R.one, 0)
    return {"F": Ser.const(k, -one, 2), "Hz": Ser(k), "Hw": Ser(k), "gzz": Ser(k),
            "gzw": Ser.const(k, SF(R(2), 2), 0), "gww": Ser(k), "a": Ser.const(k, one, 1),
            "Bz": Ser(k), "Bw": Ser(k)}


_lin_cache = {}


def split_u(p):
    """p linear in u1..u9 -> {i: polynomial without u} (i = 0..8), asserting linearity"""
    out = {}
    for mon, c in p.terms():
        ue = mon[IU0:IU0+NU_]
        assert sum(ue) == 1, "not linear in u"
        i = ue.index(1)
        mm = list(mon)
        mm[IU0+i] = 0
        out.setdefault(i, {})[tuple(mm)] = c
    return {i: R.from_dict(d) for i, d in out.items()}


def linear_block(l, m):
    """Linearised equations on the harmonic (l,m), symbolic in nu.
    returns (active, eqs, f2): active = list of u-indices whose field shape is nonzero;
    eqs[name] = (K, {i: poly(z,w,nu)}); f2 = same for the linearised F_mn F^mn."""
    key = (l, m)
    if key in _lin_cache:
        return _lin_cache[key]
    k = Ctx(1, lin=True)
    bg = background(k)
    shapes = basis_fields(l, m)
    active = []
    for i, (fname, sf) in enumerate(shapes):
        if sf.iszero():
            continue
        active.append(i)
        s = bg[fname]
        if s.iszero():
            s = Ser(k, OFF[fname], [SFZ, SFZ])
        c = list(s.c)
        c[1] = c[1] + sf*us[i]
        bg[fname] = Ser(k, OFF[fname], c)
    eqs, F2 = field_equations(k, *[bg[f] for f in FIELDS])
    out = {}
    for name, E in eqs.items():
        if E.iszero():
            continue
        assert E.c[0].p == 0, ("background is not a solution", name)
        e1 = E.c[1].norm()
        if e1.p == 0:
            continue
        out[name] = (e1.K, split_u(e1.p), E.off)
    f1 = F2.c[1].norm()
    f2 = (f1.K, split_u(f1.p)) if f1.p != 0 else (0, {})
    _lin_cache[key] = (active, out, f2)
    return _lin_cache[key]


def at_nu(p, n, deriv=False):
    """evaluate a polynomial in (z,w,nu,...) at nu = n (or its nu-derivative)"""
    if deriv:
        p = p.diff(nu)
    if p == 0:
        return p
    d = {}
    for mon, c in p.terms():
        e = mon[INU]
        mm = list(mon); mm[INU] = 0
        mm = tuple(mm)
        d[mm] = d.get(mm, QQ(0)) + c*QQ(n)**e
    return R.from_dict(d)


def zw_coeffs(p):
    """{(a,b): poly in the remaining generators}"""
    out = {}
    for mon, c in p.terms():
        mm = list(mon); a_, b_ = mm[IZ], mm[IW]; mm[IZ] = 0; mm[IW] = 0
        out.setdefault((a_, b_), {})[tuple(mm)] = c
    return {ab: R.from_dict(d) for ab, d in out.items()}


def decompose(sf, D=None):
    """numeric SF (scalar on the sphere) -> {(l,m): QQ} in the basis e_{l,m}"""
    sf = sf.norm()
    if sf.p == 0:
        return {}
    D = max(sf.K, 0) if D is None else D
    tgt = zw_coeffs(sf.lift(D))
    res = {}
    for m in range(-D, D+1):
        rows = {}
        cols = list(range(abs(m), D+1))
        for j, l in enumerate(cols):
            for ab, c in zw_coeffs(harm(l, m).lift(D)).items():
                rows.setdefault(ab, {})[j] = c.LC
        t_m = {ab: c for ab, c in tgt.items() if ab[0]-ab[1] == m}
        if not t_m:
            continue
        labs = sorted(set(rows) | set(t_m))
        M = [[rows.get(ab, {}).get(j, QQ(0)) for j in range(len(cols))] + [t_m[ab].LC if ab in t_m else QQ(0)]
             for ab in labs]
        rr, piv = DomainMatrix(M, (len(labs), len(cols)+1), QQ).rref()
        assert len(cols) not in piv, "function is not of harmonic degree <= D"
        rr = rr.to_list()
        for i, pc in enumerate(piv):
            if rr[i][len(cols)] != 0:
                res[(cols[pc], m)] = rr[i][len(cols)]
    return res


def from_harmonics(dct):
    acc = SFZ
    for (l, m), c in dct.items():
        acc = acc + harm(l, m)*c
    return acc.norm()


# ---------------------------------------------------------------- level solver
def solve_level(n, sol, data, log, D=None, msel=None, gauge=True):
    """sol: dict field -> list of SF (levels 0..n-1), extended in place.
    data: dict (l,m) -> ring element (parameters allowed) for l in {n-1, n+1}; missing = 0.
    returns dict with the log coefficients and diagnostics."""
    t0 = time.time()
    D = 2*n if D is None else D
    k = Ctx(n)
    ser = {f: Ser(k, OFF[f], list(sol[f]) + [SFZ]) for f in FIELDS}
    eqs, F2 = field_equations(k, *[ser[f] for f in FIELDS])
    src = {}
    for name, E in eqs.items():
        if E.iszero():
            continue
        for j in range(n):
            assert E.c[j].p == 0, ("lower level not solved", name, j)
        s = E.c[n].norm()
        if s.p != 0:
            src[name] = s
    t1 = time.time()
    lms = [(l, m) for l in range(D+1) for m in range(-l, l+1) if msel is None or msel(m)]
    blocks = {lm: linear_block(*lm) for lm in lms}
    t2 = time.time()
    # common K per equation
    Kmax = {}
    for name, s in src.items():
        Kmax[name] = max(Kmax.get(name, -99), s.K)
    for lm, (active, be, f2) in blocks.items():
        for name, (K, parts, off) in be.items():
            Kmax[name] = max(Kmax.get(name, -99), K)
    cols = []            # (l, m, i)
    for lm in lms:
        for i in blocks[lm][0]:
            cols.append((lm[0], lm[1], i))
    cidx = {c: j for j, c in enumerate(cols)}
    nu_ = len(cols)
    rows = {}            # label -> {col: QQ}
    drows = {}           # label -> {col: QQ}   (d/dnu)
    for lm, (active, be, f2) in blocks.items():
        for name, (K, parts, off) in be.items():
            lift = opw_pow(Kmax[name]-K)
            for i, p in parts.items():
                j = cidx[(lm[0], lm[1], i)]
                for der, tgt in ((False, rows), (True, drows)):
                    q = at_nu(p, n, der)
                    if q == 0:
                        continue
                    for ab, c in zw_coeffs(q*lift).items():
                        tgt.setdefault((name, ab), {})[j] = c.LC
    if gauge and n == 1:
        for (l, m, i) in cols:
            if i in (3, 4):
                rows[("gauge_H1", (l, m, i))] = {cidx[(l, m, i)]: QQ(1)}
    rhs = {}             # label -> ring element (parameters)
    for name, s in src.items():
        for ab, c in zw_coeffs(s.lift(Kmax[name])).items():
            rhs[(name, ab)] = -c
    labels = sorted(set(rows) | set(drows) | set(rhs), key=str)
    lidx = {lab: i for i, lab in enumerate(labels)}
    m_ = len(labels)
    # kernel of the homogeneous operator
    base = DomainMatrix.from_dict_sympy if False else None
    A = {i: {} for i in range(m_)}
    for lab, row in rows.items():
        A[lidx[lab]] = dict(row)
    dm = DomainMatrix({i: r for i, r in A.items() if r}, (m_, nu_), QQ)
    rr0, piv0 = dm.rref()
    rr0d = rr0.to_dok()
    free = [j for j in range(nu_) if j not in piv0]
    byrow = {}
    for (i, j), c in rr0d.items():
        byrow.setdefault(i, {})[j] = c
    nullvecs = []
    for f in free:
        v = {f: QQ(1)}
        for i, pc in enumerate(piv0):
            c = byrow.get(i, {}).get(f, QQ(0))
            if c != 0:
                v[pc] = -c
        nullvecs.append(v)
    kern = []            # (l, m, vector dict i->QQ normalised to a-amplitude 1)
    for v in nullvecs:
        lmset = {(cols[j][0], cols[j][1]) for j in v}
        assert len(lmset) == 1, "kernel vector mixes harmonics"
        (l, m), = lmset
        vec = {cols[j][2]: c for j, c in v.items()}
        assert vec.get(1, 0) != 0, ("kernel vector without a-component", l, m, vec)
        assert l in (n-1, n+1), ("unexpected kernel", n, l, m, vec)
        sc = vec[1]
        kern.append((l, m, {i: c/sc for i, c in vec.items()}))
    kl = sorted({(l) for l, m, v in kern})
    # extended system: unknowns u, lambda_j ; extra rows a_{l,m} = data
    nk = len(kern)
    ne = nu_ + nk
    ext = {i: dict(r) for i, r in A.items() if r}
    for jk, (l, m, vec) in enumerate(kern):
        for lab, row in drows.items():
            acc = QQ(0)
            for i, c in vec.items():
                j = cidx[(l, m, i)]
                if j in row:
                    acc += row[j]*c
            if acc != 0:
                ext.setdefault(lidx[lab], {})[nu_+jk] = acc
    extra_rhs = []
    nrow = m_
    for jk, (l, m, vec) in enumerate(kern):
        ext[nrow] = {cidx[(l, m, 1)]: QQ(1)}
        extra_rhs.append((nrow, R(data.get((l, m), 0))))
        nrow += 1
    for key in data:
        assert any((l, m) == key for l, m, _ in kern), ("data given for a non-kernel harmonic", key)
    # RHS decomposed in parameter monomials
    bvec = {}
    for lab, e in rhs.items():
        if e != 0:
            bvec[lidx[lab]] = e
    for i, e in extra_rhs:
        if e != 0:
            bvec[i] = e
    mons = sorted({mon for e in bvec.values() for mon in e.keys()})
    midx = {mon: j for j, mon in enumerate(mons)}
    for i, e in bvec.items():
        for mon, c in e.terms():
            ext.setdefault(i, {})[ne+midx[mon]] = c
    dme = DomainMatrix({i: r for i, r in ext.items() if r}, (nrow, ne+len(mons)), QQ)
    rr, piv = dme.rref()
    assert all(p < ne for p in piv), "system inconsistent even with log terms"
    assert len(piv) == ne, ("solution not unique", len(piv), ne)
    rrd = rr.to_dok()
    solv = [R.zero]*ne
    for (i, j), c in rrd.items():
        if j >= ne:
            solv[piv[i]] = solv[piv[i]] + R.from_dict({mons[j-ne]: c})
    # is the system solvable without logs?  (rank test)
    nl = {i: {j: c for j, c in r.items() if j < nu_ or j >= ne} for i, r in ext.items()}
    dm_nolog = DomainMatrix({i: r for i, r in nl.items() if r}, (nrow, ne+len(mons)), QQ)
    _, piv_nl = dm_nolog.rref()
    solvable_without_log = all(p < ne for p in piv_nl)
    lambdas = {}
    for jk, (l, m, vec) in enumerate(kern):
        lambdas[(l, m)] = solv[nu_+jk]
    # new level
    new = {f: SFZ for f in FIELDS}
    amps = {}
    for lm in lms:
        shapes = basis_fields(*lm)
        for i in blocks[lm][0]:
            c = solv[cidx[(lm[0], lm[1], i)]]
            if c != 0:
                amps[(lm[0], lm[1], i)] = c
                fname, sf = shapes[i]
                new[fname] = new[fname] + sf*c
    for f in FIELDS:
        sol[f].append(new[f].norm())
    lmax = max([l for (l, m, i) in amps] + [0])
    log(f"level {n}: D={D}, unknowns={nu_}, equations={m_}, rank={len(piv0)}, kernel dim={nk} "
        f"(l values {kl}; multiplicities {[sum(1 for l, m, v in kern if l == L) for L in kl]}), "
        f"solvable without logs: {solvable_without_log}, max l of solution={lmax} "
        f"[source {t1-t0:.1f}s, operator {t2-t1:.1f}s, solve {time.time()-t2:.1f}s]")
    return {"lambda": lambdas, "kern": kern, "amps": amps, "nolog": solvable_without_log, "F2src": F2}


def f2_log_coefficient(n, res):
    """coefficient of r^n log r in F_mn F^mn = sum lambda_{lm} * (linearised F^2 at nu=n)[k_lm];
    returned as dict (l,m) -> ring element (harmonic content)"""
    out = {}
    for (l, m, vec) in res["kern"]:
        lam = res["lambda"][(l, m)]
        if lam == 0:
            continue
        active, be, (K, parts) = linear_block(l, m)
        acc = SFZ
        for i, c in vec.items():
            if i in parts:
                acc = acc + SF(at_nu(parts[i], n)*c, K)
        for lm, c in decompose(acc).items():
            out[lm] = out.get(lm, R.zero) + lam*c
    return {lm: c for lm, c in out.items() if c != 0}


def kernel_table(n, res):
    """per l: the kernel vector (same for all m) and its linearised F^2 factor"""
    seen = {}
    for (l, m, vec) in res["kern"]:
        if l in seen:
            assert seen[l] == vec, "kernel vector depends on m"
        seen[l] = vec
    return seen


def start_solution():
    one = SF(R.one, 0)
    return {"F": [-one], "Hz": [SFZ], "Hw": [SFZ], "gzz": [SFZ], "gzw": [SF(R(2), 2)], "gww": [SFZ],
            "a": [one], "Bz": [SFZ], "Bw": [SFZ]}


def run(NMAX, data_by_level, log=print, msel=None, Dfun=None):
    """data_by_level: {n: {(l,m): value}}"""
    sol = start_solution()
    allres = {}
    for n in range(1, NMAX+1):
        res = solve_level(n, sol, data_by_level.get(n, {}), log, D=(Dfun(n) if Dfun else None), msel=msel)
        allres[n] = res
        nz = {lm: v for lm, v in res["lambda"].items() if v != 0}
        if nz:
            log(f"   level {n}: LOGARITHM FORCED; lambda_(l,m) (coefficient of r^{n} log r e_lm in a):")
            for lm, v in sorted(nz.items()):
                log(f"      {lm}: {v.as_expr()}")
        else:
            log(f"   level {n}: no logarithm (all {len(res['lambda'])} lambda vanish)")
    return sol, allres


def sf_str(sf):
    return {"K": sf.K, "p": str(sf.p.as_expr())}


def export(sol, allres, n_log, fname):
    """levels and the log part at level n_log, as strings p(z,w) and powers K (f = p J^K)"""
    out = {"levels": {f: [sf_str(s) for s in sol[f]] for f in FIELDS}, "n_log": n_log, "log": {}}
    res = allres[n_log]
    lg = {f: SFZ for f in FIELDS}
    for (l, m, vec) in res["kern"]:
        lam = res["lambda"][(l, m)]
        if lam == 0:
            continue
        shapes = basis_fields(l, m)
        for i, c in vec.items():
            fname_, sf = shapes[i]
            lg[fname_] = lg[fname_] + sf*(lam*c)
    out["log"] = {f: sf_str(lg[f].norm()) for f in FIELDS}
    with open(fname, "w") as fh:
        json.dump(out, fh, indent=1)


init()
_mk_consts()
