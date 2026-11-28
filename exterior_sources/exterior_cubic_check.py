"""Direct slow-quadrupole/slow-octupole interaction in the exterior polar equations.

This calculation does not read the appendix, its solver, or its exported jets.
It keeps the coefficient with two powers of the quadrupole amplitude and one
power of the octupole amplitude, with all of its divisors. Radial homogeneity
allows its first logarithm to be computed on the throat. A positive-weight RN
monopole or a faster solution contributes only at later radial weights.

Angular coordinates are x=cos(theta), y=i*phi and u=exp(y). This continuation
avoids complex coefficient arithmetic. L=log(s). All identities below are
identities of rational functions, before evaluation at an angular point.
"""
from itertools import product
from sympy import QQ
from sympy.polys.fields import field


field3, x, u, log_s = field("x,u,L", QQ)
zero, one = field3(0), field3(1)
orders = [(1, 0), (0, 1), (2, 0), (1, 1), (2, 1)]
all_orders = {(0, 0), *orders}


def weight(pair):
    return pair[0] + 2 * pair[1]


class Jet:
    """Bivariate amplitude series modulo A^3 and B^2, radial powers implicit."""

    def __init__(self, terms):
        self.v = {key: val for key, val in terms.items() if val}

    @staticmethod
    def constant(a):
        return Jet({(0, 0): field3(a)})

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
        for (i, j), a in self.v.items():
            for (k, m), b in other.v.items():
                key = i+k, j+m
                if key in all_orders:
                    result[key] = result.get(key, zero) + a*b
        return Jet(result)

    __rmul__ = __mul__

    def inv(self):
        a = self[0, 0]
        rest = (self - a) * (-one/a)
        return (1 + rest * (1 + rest * (1 + rest))) * (one/a)

    def angle(self, i):
        return Jet({key: (v.diff(x) if i == 0 else u*v.diff(u)) for key, v in self.v.items()})

    def D(self):
        return Jet({key: weight(key)*a + a.diff(log_s) for key, a in self.v.items()})


def mat(f):
    return [[f(i, j) for j in range(2)] for i in range(2)]


def scalar_equations(h, b, sphere, shape):
    """h=s*2/(N+Phi), b=(Phi-N)/(2s), sphere=gamma_AB/s², shape=L^A_B."""
    determinant = sphere[0][0]*sphere[1][1]-sphere[0][1]*sphere[1][0]
    inv_det = determinant.inv()
    inv = [[sphere[1][1]*inv_det, -sphere[0][1]*inv_det],
           [-sphere[1][0]*inv_det, sphere[0][0]*inv_det]]
    trace_shape = shape[0][0] + shape[1][1]
    den = (1-h*b).inv()
    uh, ub = h.D()-h, b.D()+b

    def grad(f):
        return [sum(inv[i][j]*f.angle(j) for j in range(2)) for i in range(2)]

    def lap(f, df):
        # Divergence formula; determinant is negative in (x,i phi).
        return sum(df[i].angle(i) + inv_det*determinant.angle(i)*df[i]*QQ(1, 2)
                   for i in range(2))

    dh, db = grad(h), grad(b)
    hh = uh*uh+sum(dh[i]*h.angle(i) for i in range(2))
    bb = ub*ub+sum(db[i]*b.angle(i) for i in range(2))
    eb = ub.D() + 2*ub + trace_shape*ub + lap(b,db) + 2*h*den*bb
    eh = uh.D() + trace_shape*uh + lap(h,dh) + 2*b*den*hh
    sss = 8*uh*ub*den*den
    sab = mat(lambda i,j: 4*(dh[i]*b.angle(j)+db[i]*h.angle(j))*den*den)
    isotropic = (sss-sab[0][0]-sab[1][1])*QQ(1, 2)
    em = mat(lambda i,j: shape[i][j].D()+shape[i][j]+sab[i][j]+
             (isotropic if i == j else 0)+sum(shape[i][c]*shape[c][j] for c in range(2)))
    ey = mat(lambda i,j: sphere[i][j].D()-2*sum(sphere[i][c]*shape[c][j] for c in range(2)))
    return eb, em, ey, eh


def lap_sphere(f):
    return ((1-x*x)*f.diff(x)).diff(x) - u*(u*f.diff(u)).diff(u)/(1-x*x)


def project(source, degrees, ell):
    result = source
    for j in degrees:
        if j != ell:
            result = (lap_sphere(result)+j*(j+1)*result)/(j*(j+1)-ell*(ell+1))
    return result


def log_coefficients(f):
    a = f.subs(log_s,0)
    b = f.diff(log_s)
    assert f == a+log_s*b and not b.diff(log_s)
    return a, b


def scalar_solve(source, pair, exponent):
    """Invert the shifted harmonic Euler operator, allowing resonant logs."""
    i, j = pair
    degrees = range(j % 2, 2*i+3*j+1, 2)
    total, projected = zero, zero
    for ell in degrees:
        component = project(source,degrees,ell)
        projected += component
        a, b = log_coefficients(component)
        gap = exponent*(exponent+1)-ell*(ell+1)
        slope = 2*exponent+1
        if gap:
            slope_log = -b/gap
            total += (-a-slope*slope_log)/gap + slope_log*log_s
        else:
            squared_log = -b/(2*slope)
            total += (-a-2*squared_log)*log_s/slope + squared_log*log_s**2
    assert projected == source
    return total


def radial_solve(source, eigenvalue):
    a, b = log_coefficients(source)
    return -(a+log_s*b)/eigenvalue+b/eigenvalue**2


def run():
    # The octupole is i*n1*n2*n3 in these real-rational Laurent variables.
    q = (1-x*x)*(u**2+u**(-2))/4
    o = x*(1-x*x)*(u**2-u**(-2))/4
    b = Jet({})
    h = Jet.constant(1)
    sphere = [[Jet.constant(1/(1-x*x)),Jet({})],[Jet({}),Jet.constant(x*x-1)]]
    shape = mat(lambda i,j: Jet({}))
    seeds = {(1,0): q/2, (0,1): 5*o/8}
    for pair in orders:
        w = weight(pair)
        eb = scalar_equations(h,b,sphere,shape)[0]
        b.v[pair] = scalar_solve(eb[pair],pair,w+1)+seeds.get(pair,zero)
        em = scalar_equations(h,b,sphere,shape)[1]
        for i,j in product(range(2),repeat=2):
            shape[i][j].v[pair] = radial_solve(em[i][j][pair],w+1)
        ey = scalar_equations(h,b,sphere,shape)[2]
        for i,j in product(range(2),repeat=2):
            sphere[i][j].v[pair] = radial_solve(ey[i][j][pair],w)
        eh = scalar_equations(h,b,sphere,shape)[3]
        h.v[pair] = scalar_solve(eh[pair],pair,w-1)
        eb,em,ey,eh = scalar_equations(h,b,sphere,shape)
        residuals = [eb,eh,*sum(em,[]),*sum(ey,[])]
        assert not any(a[pair] for a in residuals)
        if pair != (2,1):
            assert not any(a[pair].diff(log_s) for a in [b,h,*sum(sphere,[]),*sum(shape,[])])
        print(f"A^{pair[0]} B^{pair[1]}, radial weight {w}: both potential and "
              "both tensor equations have zero residual", flush=True)

    # F²=-2 |d Phi|² in the quotient. Directly compute every retained order.
    phi = h.inv()+b                   # Phi/s
    scalar_d = phi.D()+phi
    det = sphere[0][0]*sphere[1][1]-sphere[0][1]*sphere[1][0]
    px, py = phi.angle(0), phi.angle(1)
    angular = (sphere[1][1]*px*px-(sphere[0][1]+sphere[1][0])*px*py+
               sphere[0][0]*py*py)*det.inv()
    invariant = -2*(scalar_d*scalar_d+angular)
    a_log = phi[2,1].diff(log_s)
    f_log = invariant[2,1].diff(log_s)
    p3, p5 = project(a_log,[1,3,5,7],3), project(a_log,[1,3,5,7],5)
    assert p3 == o/63 and p5 == -19*o*(1-3*x*x)/99 and a_log == p3+p5
    assert f_log == -20*(p3+p5)
    print("Polar potential/s log: lambda3 = xyz/63, lambda5 = -19 xyz(1-3z^2)/99")
    print("Independent Maxwell contraction: [s^4 log s] F^2 = -20(lambda3+lambda5)")
    print("At n=(1,1,1)/sqrt(3): -20/(189 sqrt(3)). PASS")


if __name__ == "__main__":
    run()
