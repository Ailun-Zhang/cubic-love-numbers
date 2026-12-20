"""Two predictions from the Schwarzschild coefficients, with exact rational arithmetic.

Run with Python 3.12, no third-party packages. Compare Eqs. (7), (15) and
(16)-(22). Inputs for the degree-five variation are the (2,2,3,5) row of
Parra-Martinez & Podo, arXiv:2612.04246, Table I and Appendix D. The
cross-background relation is Eq. (4) of Zhang, arXiv:2612.01349.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial, prod

AXES = range(3)

def multiply(a, b):
    """Homogeneous polynomials keyed by powers of x, y, u."""
    out = {}
    for i, c in a.items():
        for j, d in b.items():
            key = tuple(m+n for m, n in zip(i, j))
            out[key] = out.get(key, 0) + c*d
    return out

def tensor(p, degree, sign):
    # Coefficient times Cartesian factorials. Check traces before n.n=1.
    assert all(sum(k)==degree for k in p)
    result = {}
    for ix in product(AXES, repeat=degree):
        ex = tuple(ix.count(d) for d in AXES)
        result[ix] = sign*p.get(ex, 0)*prod(map(factorial, ex))
    for tail in product(AXES, repeat=degree-2):
        assert sum(result[(i,i)+tail] for i in AXES)==0
    return result

def average(p):
    """Unit-sphere integral divided by 4 pi."""
    def odd_df(n):
        return prod(range(1,n+1,2))
    return sum((c*F(prod(odd_df(k-1) for k in ex),odd_df(sum(ex)+1))
                for ex,c in p.items() if all(k%2==0 for k in ex)), F(0))

def moment(a, h, y):
    b = tensor(h, 3, -1)
    t = tensor(y, 5, 1)
    j1 = sum(a[i,c]*a[c,j]*t[i,j,k,l,m]*b[k,l,m]
             for i,c,j,k,l,m in product(AXES, repeat=6))
    j2 = sum(a[i,j]*a[k,d]*t[i,j,k,l,m]*b[d,l,m]
             for i,j,k,d,l,m in product(AXES, repeat=6))
    norm = average(multiply(y,y))
    d5 = F(128,1290056625)*(-4*j1+5*j2)/(-11*norm)
    # Use k=1 in the transfer relation, with both applied amplitudes removed.
    bridge = F(4,11025)*(1-F(2119+544,8151))
    return j1,j2,norm,d5,d5/bridge

def main():
    # q=P2(u) and o=sin(theta)^3 cos(3 phi); r^2 is restored in solid harmonics.
    q = {(2,0,0):F(-1,2), (0,2,0):F(-1,2), (0,0,2):1}
    o = {(3,0,0):1,(1,2,0):-3}
    y = multiply(o,{(2,0,0):1,(0,2,0):1,(0,0,2):-8})
    a, b = tensor(q,2,-1), tensor(o,3,-1)
    c1 = sum(v*v for v in a.values())*sum(v*v for v in b.values())
    c2 = sum(a[i,j]*a[j,k]*b[i,l,m]*b[k,l,m]
             for i,j,k,l,m in product(AXES,repeat=5))
    c3 = sum(a[i,j]*a[k,l]*b[i,k,m]*b[j,l,m]
             for i,j,k,l,m in product(AXES,repeat=5))
    action = F(16,1002375)*(18*c1-35*c2-10*c3)
    proj = 2*action/7
    d3 = proj/average(multiply(o,o))
    assert proj==F(512,12375) and d3==9*F(448,22275)==F(448,2475)
    assert average(multiply(o,y))==0
    print("Triangle (O1, O2, O3):",c1,c2,c3)
    print("P and coefficient of o in D3:",proj,d3)
    tri = moment(a,o,y)
    assert tri==(6912,-6912,F(128,385),F(1792,1061775),F(76,11))
    # L_q^2 o = -81 u^2 o = -9 o + 9 y, in unit gravitational tide conventions.
    assert tri[-1]==9*F(76,99)
    print("Triangle (J1, J2, norm, D5, H5):",*tri)
    # X_l=x P'_l(u), at fixed angular frame. The argument alpha is in radians.
    x3 = {(3,0,0):F(-3,2),(1,2,0):F(-3,2),(1,0,2):6}
    # X5=(15/8) x (21 u^4 - 14 u^2 r^2 + r^4).
    x5 = {k:F(15,8)*v for k,v in {
        (5,0,0):1,(3,2,0):2,(1,4,0):1,(3,0,2):-12,(1,2,2):-12,(1,0,4):8}.items()}
    tilt = moment(a,x3,x5)
    assert tilt==(-48600,-29160,F(15,11),F(-1024,3185325),F(-304,231))
    print("Tilt (J1, J2, norm, D5 slope, H5 slope):",*tilt)
    print("PASS")

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Please enable assertions.')
    main()
