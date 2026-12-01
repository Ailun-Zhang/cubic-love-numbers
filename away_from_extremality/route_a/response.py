"""Angular four-mode contractions and the coefficients of the RN moments.

All angular integrals use dOmega/(4*pi). The vertex is multilinear in its
four solid harmonics. Use moment() for arbitrary harmonic polynomial data.
"""
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod
import sympy as sp
from sympy.polys.rings import ring
from radial_kernel import J, Q, contact, exchange, number

A,x,y,z=ring("x,y,z",sp.QQ)
r2=x*x+y*y+z*z
coords=(x,y,z)
k=sp.Symbol("k",real=True)
M=sp.Symbol("M",positive=True)


def grad(f):
    return tuple(f.diff(g) for g in coords)


def lap(f):
    return sum((f.diff(g).diff(g) for g in coords),A.zero)


@cache
def project(f,deg,L):
    """Homogeneous representative of degree L, restricted to the unit sphere."""
    if L>deg or (deg-L)%2:
        return A.zero
    h=f
    for j in range(deg%2,deg+1,2):
        if j!=L:
            h=(r2*lap(h)+(J(j)-J(deg))*h)/(J(j)-J(L))
    return h.exquo(r2**((deg-L)//2))


@cache
def average(f):
    return sum((number(c)*prod(sp.factorial2(e-1) for e in deg)/sp.factorial2(sum(deg)+1)
                for deg,c in f.items() if not any(e%2 for e in deg)),sp.S.Zero)


@cache
def bracket(a,b):
    da,db=grad(a),grad(b)
    return sum((coords[i]*(da[(i+1)%3]*db[(i+2)%3]-da[(i+2)%3]*db[(i+1)%3])
                for i in range(3)),A.zero)


@cache
def contractions(i,j,p,q):
    # Each argument is a (degree, harmonic) pair.
    n=i[0]+j[0]; m=p[0]+q[0]
    a,b,c,h=(s[1] for s in (i,j,p,q))
    scalar={}; axial={}
    for L in range(max(abs(i[0]-j[0]),abs(p[0]-q[0])),min(n,m)+1):
        if (n-m)%2:
            continue
        odd=(n-L)%2
        if odd:
            if L<2:
                continue
            left=project(bracket(a,b),n-1,L)
            right=project(bracket(c,h),m-1,L)
        else:
            left=project(a*b,n,L)
            right=project(c*h,m,L)
        if left and right:
            val=average(left*right)
            if val:
                (axial if odd else scalar)[L]=val
    return scalar,axial


@cache
def vertex(labels,harmonics):
    args=tuple((l[0],h) for l,h in zip(labels,harmonics))
    c0,cgrad=contact(labels)
    result=c0*average(prod(harmonics))
    for (i,j),weight in cgrad.items():
        if weight:
            p,q=sorted(set(range(4))-{i,j})
            scalar,_=contractions(args[i],args[j],args[p],args[q])
            result+=weight*sum((J(args[i][0])+J(args[j][0])-J(L))*v/2 for L,v in scalar.items())
    for j in (1,2,3):
        p,q=sorted({1,2,3}-{j})
        scalar,ax=contractions(args[0],args[j],args[p],args[q])
        for odd,maps in enumerate((scalar,ax)):
            for L,val in maps.items():
                result+=val*exchange(labels[0],labels[j],labels[p],labels[q],L,odd)
    return sp.factor(result)


def seed_kernel(test,inputs):
    """Three separately labelled inputs, before the perturbative 1/3!."""
    labels=tuple((l,kind) for l,kind,h in (test,*inputs))
    harmonics=tuple(h for l,kind,h in (test,*inputs))
    sign=1 if test[1]=='E' else -1
    return sign*vertex(labels,harmonics)/(4*(2*test[0]+1)*average(test[2]**2))


def legendre_ratio(l,kind):
    p=sp.binomial(2*l,l)/2**l
    return (Q((l+1)*(l+2),l*(l-1)) if kind=='G' else -Q(l+1,l))/((2*l+1)*p*p)


def log_moments(test,data):
    """RN growing log coefficients, before the extremal transfer (l>=2)."""
    l,h=test
    ans=[sp.S.Zero,sp.S.Zero]
    for ids in combinations_with_replacement(range(len(data)),3):
        sel=[data[i] for i in ids]
        n=sum(s[0] for s in sel)
        if (n-l)%2 or n<l:
            continue
        p=n-l-4+2*sum(s[0]==1 for s in sel)
        for kinds in product(*[('E',) if s[0]==1 else ('G','E') for s in sel]):
            amp=prod(s[3]/M if s[0]==1 else (M*s[2]-s[3] if c=='G' else M*s[3]-s[2])
                     for s,c in zip(sel,kinds))
            for target in ('G','E'):
                if (kinds.count('E')+(target=='E'))%2:
                    continue
                inputs=tuple((s[0],c,s[1]) for s,c in zip(sel,kinds))
                a=seed_kernel((l,target,h),inputs)/legendre_ratio(l,target)
                a/=prod(factorial(ids.count(i)) for i in set(ids))
                for out,v in enumerate((M,1) if target=='G' else (1,M)):
                    ans[out]+=k**p*v*a*amp
    return tuple(sp.series(sp.factor(s).subs(M,sp.sqrt(1+k*k)),k,0,1).removeO().expand() for s in ans)


def moment(test,data,maximum=9):
    """Return cubic D_N,D_Phi projected on test (degree,solid harmonic).

    data entries are (degree,solid harmonic,G,E), any number per degree.
    For l=1 E is fixed and the supplied G must be E/M. Both returned
    components are in the physical mass-centred frame. Q_charge=1.
    """
    l,h=test
    out=[sp.S.Zero,sp.S.Zero]
    for ids in combinations_with_replacement(range(len(data)),3):
        selected=[data[i] for i in ids]
        n=sum(s[0] for s in selected)
        if (n-l)%2 or n<l:
            continue
        nominal=l+n-3
        # The balanced dipole electric amplitude ME-G = k^2 E/M.
        powers=nominal+2*sum(s[0]==1 for s in selected)
        if l==1:
            powers+=2
        if powers>maximum:
            continue
        counts=prod(factorial(ids.count(i)) for i in set(ids))
        for kinds in product(*[('E',) if s[0]==1 else ('G','E') for s in selected]):
            amp=sp.S.One
            for (j,_,g,e),kind in zip(selected,kinds):
                amp*=e/M if j==1 else (M*g-e if kind=='G' else M*e-g)
            for target in (('E',) if l==1 else ('G','E')):
                if (kinds.count('E')+(target=='E'))%2:
                    continue
                inputs=tuple((s[0],kind,s[1]) for s,kind in zip(selected,kinds))
                coeff=seed_kernel((l,target,h),inputs)/counts
                transfer=(0,1/M) if l==1 else ((M,1) if target=='G' else (1,M))
                for p in range(2):
                    out[p]+=coeff*transfer[p]*amp*k**powers
    return tuple(sp.series(v.subs(M,sp.sqrt(1+k**2)),k,0,maximum+1).removeO().expand()
                 for v in map(sp.factor,out))


def examples():
    q,o=sp.symbols('q o')
    T=x*(x*x-3*y*y)
    triangle=((3*z*z-r2)/2,T,T*(r2-9*z*z))
    half=((x*x-y*y)/2,x*y*z,x*y*z*(r2-3*z*z))
    axis=((3*z*z-r2)/2,(5*z**3-3*z*r2)/2,
          (63*z**5-70*z**3*r2+15*z*r2**2)/8)
    for name,(quad,octu,test5) in [('triangle',triangle),('half turn',half),('axis',axis)]:
        for source in ('second tower','gravity only'):
            data=[(2,quad,-q/2,q/2),(3,octu,-5*o/8,5*o/8)] if source=='second tower' else [
                (2,quad,-q,0),(3,octu,-5*o/4,0)]
            for l,h in [(3,octu),(5,test5)]:
                dn,de=moment((l,h),data)
                print(name,source,'degree',l,'N =',dn,'Phi =',de,flush=True)


if __name__=='__main__':
    examples()
