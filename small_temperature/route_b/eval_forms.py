"""Evaluate the cubic forms lambda_3, lambda_5 (level-four logarithm) and mu_1, mu_3 (c=2 projections)
on explicit data given as polynomials in the unit vector n=(x,y,z)."""
import sympy as sp
x, y, z = sp.symbols('x y z', real=True)
th, ph = sp.symbols('theta phi', real=True)
R = sp.Rational


def lapS(f):
    E = lambda g: x*sp.diff(g, x)+y*sp.diff(g, y)+z*sp.diff(g, z)
    lap = sp.diff(f, x, 2)+sp.diff(f, y, 2)+sp.diff(f, z, 2)
    r2 = x**2+y**2+z**2
    return sp.expand(r2*lap-E(E(f))-E(f))


def red(f):
    """Reduce modulo x^2+y^2+z^2=1 (eliminate x^2)."""
    f = sp.expand(f)
    p = sp.Poly(f, x)
    out = 0
    for (k,), c in p.terms():
        out += c*(1-y**2-z**2)**(k//2)*x**(k % 2)
    return sp.expand(out)


def proj(f, l, lmax=9):
    g = red(f)
    for j in range(lmax+1):
        if j != l:
            g = red((lapS(g)+j*(j+1)*g)/(j*(j+1)-l*(l+1)))
    return sp.expand(g)


def integ(f):
    g = sp.expand(f).subs({x: sp.sin(th)*sp.cos(ph), y: sp.sin(th)*sp.sin(ph), z: sp.cos(th)})
    return sp.simplify(sp.integrate(sp.integrate(sp.expand(g*sp.sin(th)), (ph, 0, 2*sp.pi)), (th, 0, sp.pi)))


def forms(Q, D, O):
    H = {k: proj(Q*Q, k) for k in (0, 2, 4)}
    lam3 = proj(D*(-R(20, 21)*H[2]+R(5, 7)*H[4])+O*(R(15, 28)*H[2]-R(55, 126)*H[4]), 3)
    lam5 = proj(O*(-R(57, 22)*H[2]+R(1235, 396)*H[4]), 5)
    mu1 = proj(D*(-R(320, 7)*H[0]+80*H[2])+O*(R(160, 7)*H[2]-R(120, 7)*H[4]), 1)
    mu3 = proj(D*(R(1920, 49)*H[2]-R(1440, 49)*H[4])+O*(-R(720, 7)*H[0]+R(8370, 49)*H[2]+R(3960, 49)*H[4]), 3)
    return lam3, lam5, mu1, mu3


if __name__ == "__main__":
    data = {
        'triangle: Q=P2(z), O=x^3-3xy^2 (=sin^3 cos3phi), D=0': ((3*z**2-1)/2, 0, x**3-3*x*y**2),
        'half-turn: Q=(x^2-y^2)/2, O=xyz, D=0': ((x**2-y**2)/2, 0, x*y*z),
        'F3 example: Q=(x^2-y^2)/2, O=P3(z), D=0': ((x**2-y**2)/2, 0, (5*z**3-3*z)/2),
        'crossed dipole: Q=(x^2-y^2)/2, D=z, O=0': ((x**2-y**2)/2, z, 0),
        'tilted dipole: Q=P2(z), D=x, O=0': ((3*z**2-1)/2, x, 0),
        'axisymmetric: Q=P2(z), D=z, O=P3(z)': ((3*z**2-1)/2, z, (5*z**3-3*z)/2),
    }
    for name, (Q, D, O) in data.items():
        l3, l5, m1, m3 = forms(Q, D, O)
        print("==", name)
        print("   lambda3 =", sp.factor(l3), "| lambda5 =", sp.factor(l5))
        print("   mu1 =", sp.factor(m1), "| mu3 =", sp.factor(m3))
        n = {k: integ(v*v) for k, v in (('l3', l3), ('l5', l5), ('m1', m1), ('m3', m3))}
        pO = integ(O*m3) if O != 0 else 0
        pD = integ(D*m1) if D != 0 else 0
        print("   norms^2 (int dOmega): lambda3", n['l3'], " lambda5", n['l5'], " mu1", n['m1'], " mu3", n['m3'])
        print("   <O,mu3> =", pO, "  <D,mu1> =", pD, "  |Q|^2 =", integ(Q*Q), " |O|^2 =", integ(O*O) if O != 0 else 0,
              " |D|^2 =", integ(D*D) if D != 0 else 0)
        F4 = (R(7, 144)*pO+R(1, 12)*pD)/(4*sp.pi)
        F6 = -(R(4, 105)*n['l3']+R(22, 735)*n['l5']+R(7, 3456)*n['m3']+R(1, 288)*n['m1'])/sp.pi
        print("   F4 coefficient of theta^7:", sp.nsimplify(F4), "=", sp.N(F4, 6),
              "; F6 coefficient of theta^9 log theta:", sp.nsimplify(F6), "=", sp.N(F6, 6))
        print("   F6 split: lambda part", sp.N(-(R(4, 105)*n['l3']+R(22, 735)*n['l5'])/sp.pi, 6),
              " mu part", sp.N(-(R(7, 3456)*n['m3']+R(1, 288)*n['m1'])/sp.pi, 6))
