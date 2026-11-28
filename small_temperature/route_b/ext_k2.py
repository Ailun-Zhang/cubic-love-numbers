"""k^2-extension of the throat recursion (polar gauge, variables of exterior_cubic_check.py).
Orders (i,j,m): amplitude^i of the quadrupole, ^j of the level-two datum (octupole O or dipole D), k^(2m).
Radial weight w = i + 2j - 2m; every coefficient multiplies s^w (times powers of L = log s).
Background and first-order terms at m = 1 are taken from the exact inner (AdS2 black hole) solutions."""
import sys
from itertools import product
import sympy as sp
from sympy import QQ
from sympy.polys.fields import field

field3, x, u, log_s = field("x,u,L", QQ)
zero, one = field3(0), field3(1)
IMAX, JMAX, MMAX = 2, 1, 1
all_orders = {(i, j, m) for i in range(IMAX+1) for j in range(JMAX+1) for m in range(MMAX+1)}


def weight(key):
    return key[0] + 2*key[1] - 2*key[2]


class Jet:
    def __init__(self, terms):
        self.v = {key: val for key, val in terms.items() if val}

    @staticmethod
    def constant(a):
        return Jet({(0, 0, 0): field3(a)})

    def __getitem__(self, key):
        return self.v.get(key, zero)

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = Jet.constant(other)
        return Jet({key: self[key] + other[key] for key in self.v.keys() | other.v.keys()})

    __radd__ = __add__

    def __neg__(self):
        return Jet({key: -val for key, val in self.v.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet({key: other * a for key, a in self.v.items()})
        result = {}
        for (i, j, m), a in self.v.items():
            for (k, l, n), b in other.v.items():
                key = (i+k, j+l, m+n)
                if key in all_orders:
                    result[key] = result.get(key, zero) + a*b
        return Jet(result)

    __rmul__ = __mul__

    def inv(self):
        a = self[0, 0, 0]
        rest = (self - a) * (-one/a)
        acc = Jet.constant(1)
        for _ in range(IMAX+JMAX+MMAX+1):
            acc = 1 + rest*acc
        return acc * (one/a)

    def angle(self, i):
        return Jet({key: (v.diff(x) if i == 0 else u*v.diff(u)) for key, v in self.v.items()})

    def D(self):
        return Jet({key: weight(key)*a + a.diff(log_s) for key, a in self.v.items()})


def mat(f):
    return [[f(i, j) for j in range(2)] for i in range(2)]


def geometry(sphere):
    determinant = sphere[0][0]*sphere[1][1]-sphere[0][1]*sphere[1][0]
    inv_det = determinant.inv()
    inv = [[sphere[1][1]*inv_det, -sphere[0][1]*inv_det],
           [-sphere[1][0]*inv_det, sphere[0][0]*inv_det]]
    return determinant, inv_det, inv


def ricci2(g):
    """Scalar curvature of the 2-metric g (Jet components) in the chart (x, y = i phi)."""
    determinant, inv_det, gi = geometry(g)
    dg = [[[g[a][b].angle(c) for c in range(2)] for b in range(2)] for a in range(2)]
    Gam = [[[sum(gi[a][d]*(dg[d][b][c]+dg[d][c][b]-dg[b][c][d]) for d in range(2))*QQ(1, 2)
             for c in range(2)] for b in range(2)] for a in range(2)]
    R = Jet({})
    for b in range(2):
        for d in range(2):
            ric = Jet({})
            for a in range(2):
                ric = ric + Gam[a][b][d].angle(a) - Gam[a][b][a].angle(d)
                for e in range(2):
                    ric = ric + Gam[a][a][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][a]
            R = R + gi[b][d]*ric
    return R


def scalar_equations(h, b, sphere, shape, with_ham=False):
    determinant, inv_det, inv = geometry(sphere)
    trace_shape = shape[0][0] + shape[1][1]
    den = (1-h*b).inv()
    uh, ub = h.D()-h, b.D()+b

    def grad(f):
        return [sum(inv[i][j]*f.angle(j) for j in range(2)) for i in range(2)]

    def lap(f, df):
        return sum(df[i].angle(i) + inv_det*determinant.angle(i)*df[i]*QQ(1, 2) for i in range(2))

    dh, db = grad(h), grad(b)
    hh = uh*uh+sum(dh[i]*h.angle(i) for i in range(2))
    bb = ub*ub+sum(db[i]*b.angle(i) for i in range(2))
    eb = ub.D() + 2*ub + trace_shape*ub + lap(b, db) + 2*h*den*bb
    eh = uh.D() + trace_shape*uh + lap(h, dh) + 2*b*den*hh
    sss = 8*uh*ub*den*den
    sab = mat(lambda i, j: 4*(dh[i]*b.angle(j)+db[i]*h.angle(j))*den*den)
    isotropic = (sss-sab[0][0]-sab[1][1])*QQ(1, 2)
    em = mat(lambda i, j: shape[i][j].D()+shape[i][j]+sab[i][j] +
             (isotropic if i == j else 0)+sum(shape[i][c]*shape[c][j] for c in range(2)))
    ey = mat(lambda i, j: sphere[i][j].D()-2*sum(sphere[i][c]*shape[c][j] for c in range(2)))
    ham = None
    if with_ham:
        # 2 + 2 trL + (trL)^2 - tr(L^2) - R[sphere] - s^2 S_ss + tr S_a = 0
        trL2 = sum(shape[i][c]*shape[c][i] for i in range(2) for c in range(2))
        ham = (2 + 2*trace_shape + trace_shape*trace_shape - trL2 - ricci2(sphere)
               - sss + sab[0][0] + sab[1][1])
    return eb, em, ey, eh, ham


def lap_sphere(f):
    return ((1-x*x)*f.diff(x)).diff(x) - u*(u*f.diff(u)).diff(u)/(1-x*x)


def project(source, degrees, ell):
    result = source
    for j in degrees:
        if j != ell:
            result = (lap_sphere(result)+j*(j+1)*result)/(j*(j+1)-ell*(ell+1))
    return result


def Lpoly(f):
    """Coefficients [f0,f1,...] of f as a polynomial in L."""
    out=[]; g=f; n=0; fact=1
    while g:
        out.append(g.subs(log_s,0)/fact)
        g=g.diff(log_s); n+=1; fact*=n
    return out


def Ldeg(f):
    return len(Lpoly(f))-1


def degrees_of(key):
    i, j, m = key
    return list(range(j % 2, 2*i+3*j+1, 2))


def inv_shift(src, ev):
    """(ev + d/dL)^(-1) src for ev != 0."""
    total, term, sign, power = zero, src, 1, ev
    while term:
        total += sign*term/power
        term = term.diff(log_s); sign = -sign; power = power*ev
    return total


def Lint(f):
    c = Lpoly(f)
    return sum((c[n]*log_s**(n+1)/(n+1) for n in range(len(c))), zero)


def solve_quadratic(src, gap, slope):
    """Solve (gap + slope d/dL + d^2/dL^2) f = -src on polynomials in L (no homogeneous part added)."""
    if gap:
        # roots: gap + slope D + D^2 = (D - r1)(D - r2); use Neumann series in D
        f, term = zero, -src/gap
        # f = sum_n (-(slope D + D^2)/gap)^n (-src/gap)
        while term:
            f += term
            term = -(slope*term.diff(log_s)+term.diff(log_s).diff(log_s))/gap
        return f
    g = -inv_shift(src, slope)
    return Lint(g)


def scalar_solve(source, key, exponent, tag=""):
    degrees = degrees_of(key)
    total, projected = zero, zero
    for ell in degrees:
        component = project(source, degrees, ell)
        projected += component
        gap = exponent*(exponent+1)-ell*(ell+1)
        slope = 2*exponent+1
        if not gap and component:
            print(f"   [resonance {tag} order {key} l={ell}: log generated]")
        total += solve_quadratic(component, gap, slope)
    assert projected == source, "harmonic content outside the assumed degrees"
    return total


def radial_solve(source, eigenvalue):
    """Solve (eigenvalue + d/dL) y = -source."""
    if eigenvalue:
        return -inv_shift(source, eigenvalue)
    return -Lint(source)


def exact_first_order():
    """Exact inner linear modes in polar gauge -> coefficients of (h,b,sphere,shape) at m = 0, 1.
    Returns {name: {field: (bg0, bg1, first0, first1)}} as rational numbers (times the angular function)."""
    s, k, e = sp.symbols('s k e', positive=True)
    t = s/k
    modes = {
        'Q': (1, 0*t, (t**2-1)/4, t),
        'O': (2, -(t**2-1)**2/5, 2*t*(t**2-1)/5, (5*t**2-1)/5),
        'D': (2, 2*(t**2-1)**2, t*(t**2-1), 0*t),
    }
    out = {}
    for name, (n, dV, dPhi, kap) in modes.items():
        Phi = k*(t + e*k**n*dPhi)
        N0 = sp.sqrt(s**2-k**2)
        N = N0*(1 + e*k**(2+n)*dV/(2*(s**2-k**2)))
        h = 2*s/(N+Phi)
        b = (Phi-N)/(2*s)
        sph = (1-k**2/s**2)*(1+e*k**n*kap)
        shp = s*sp.diff(sp.log(s**2*sph), s)/2 - 1
        res = {}
        for nm, f in (('h', h), ('b', b), ('sphere', sph), ('shape', shp)):
            f0 = sp.series(sp.simplify(f.subs(e, 0)), k, 0, 4).removeO()
            f1 = sp.series(sp.simplify(sp.diff(f, e).subs(e, 0)), k, 0, 4).removeO()
            res[nm] = (sp.nsimplify(f0.coeff(k, 0)), sp.nsimplify(sp.simplify(f0.coeff(k, 2)*s**2)),
                       sp.nsimplify(sp.simplify(f1.coeff(k, 0)/s**n)),
                       sp.nsimplify(sp.simplify(f1.coeff(k, 2)/s**(n-2))))
        out[name] = res
    return out


if __name__ == "__main__":
    ex = exact_first_order()
    for name, res in ex.items():
        print(name, res)
