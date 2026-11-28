"""100-decimal large-radius extraction and independent small-k fits.

At each k solve the projected cubic differential equations. Extract the
real parity-odd part of the outer-horizon solution at signed radius, using
elementary recurrence and high-precision differentiation. No analytic
tail/log conversion factor is used in this extraction.
"""
from functools import cache
import mpmath as mp
import sympy as sp
import direct_fields as f
import response as a

mp.mp.dps=100


def num(v):
    return mp.mpf(int(sp.numer(v)))/int(sp.denom(v))


def degree_derivative(l,z):
    dp0=mp.log(abs((z+1)/2))
    if l==0:
        return dp0
    p0,p1=mp.mpf(1),z
    dp1=z*dp0+z-1
    for n in range(1,l):
        pn=((2*n+1)*z*p1-n*p0)/(n+1)
        dn=((2*n+1)*z*dp1-n*dp0+2*z*p1-p0-pn)/(n+1)
        p0,p1,dp0,dp1=p1,pn,dp1,dn
    return dp1


def fit_zero(xs,ys):
    vals=mp.lu_solve(mp.matrix([[x**i for i in range(len(xs))] for x in xs]),mp.matrix(ys))
    return vals[0],vals[1]


@cache
def radial_tail(l,m):
    lead=mp.binomial(2*l,l)/2**l
    norm=lead*mp.factorial(l)/mp.factorial(l-m)
    def mode(t):
        return (mp.sign(t)*mp.sqrt(t*t-1))**m*mp.diff(lambda z:degree_derivative(l,z),t,m)/norm
    X=[mp.mpf(32)*(mp.mpf(3)/2)**i for i in range(11)]
    y=[t**(l+1)*(mode(t)-(-1)**l*mode(-t))/2 for t in X]
    return fit_zero([1/t**2 for t in X],y)[0]


def fits():
    x,y,z,r=a.x,a.y,a.z,a.r2
    one=sp.S.One
    T=x*(x*x-3*y*y)
    q=(3*z*z-r)/2
    tests=[('triangle',[(2,q,-one/2,one/2),(3,T,-5*one/8,5*one/8)],[(3,T),(5,T*(r-9*z*z))]),
           ('half gravity',[(2,(x*x-y*y)/2,-one,0),(3,x*y*z,-5*one/4,0)],
            [(3,x*y*z),(5,x*y*z*(r-3*z*z))]),
           ('crossed dipole',[(1,x,1/a.M,one),(2,q,-one/2,one/2)],[(1,x),(3,x*(5*z*z-r))])]
    for l in (1,3,5):
        for m in range(1,min(2,l)+1):
            val=radial_tail(l,m)
            error=abs(val-num(a.legendre_ratio(l,'E' if m==1 else 'G')))
            assert error<mp.mpf('1e-42')
            print('tail m,l',m,l,mp.nstr(val,28),'abs error',mp.nstr(error,4))
    for name,data,targets in tests:
        xs=[]; measured={l:[[],[]] for l,h in targets}
        for j in range(4,12):
            s=sp.Rational(1,2**j); k=2*s/(1-s*s); M=(1+s*s)/(1-s*s)
            seeds=[]
            for l,h,g,e in data:
                g=sp.sympify(g).subs(a.M,M)
                for kind,am in [('G',M*g-e),('E',M*e-g)]:
                    if am:
                        seeds.append(((l,kind),h,am*k**(l-1)))
            eq=f.field_equations(f.make_fields(seeds))
            kn,mn=num(k),num(M)
            xs.append(kn*kn)
            for l,h in targets:
                sol=f.solve_strong(eq,l,h)
                ee=radial_tail(l,1)*num(sol['E'])
                gg=radial_tail(l,2)*num(sol['G']) if l>1 else 0
                pair=(0,kn**3*ee/mn) if l==1 else (kn**l*(mn*gg+ee),kn**l*(gg+mn*ee))
                for zidx,v in enumerate(pair):
                    measured[l][zidx].append(v/kn**(9 if l==5 else 7))
        for l,h in targets:
            p=9 if l==5 else 7
            reference=a.moment((l,h),data)
            for idx,fam in enumerate(('N','Phi')):
                if l==1 and idx==0:
                    continue
                c0,c1=fit_zero(xs,measured[l][idx])
                err0=abs(c0-num(reference[idx].coeff(a.k,p)))
                assert err0<mp.mpf('1e-23')
                line=f'{name} L={l} {fam}: c{p}={mp.nstr(c0,23)} (err {mp.nstr(err0,3)})'
                if p==7:
                    err1=abs(c1-num(reference[idx].coeff(a.k,p+2)))
                    assert err1<mp.mpf('1e-18')
                    line+=f', c9={mp.nstr(c1,21)} (err {mp.nstr(err1,3)})'
                print(line)
    print('100 decimal digits, 11 signed-radius pairs, eight positive temperatures per fit: PASS')


if __name__=='__main__':
    fits()
