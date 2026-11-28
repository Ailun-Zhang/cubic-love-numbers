"""Strong-form field equations on t and the two-sphere, independent of the
quartic vertex. Solve the projected cubic equations with a polynomial and
degree derivatives of horizon-regular Legendre solutions.
"""
from functools import cache
from itertools import combinations_with_replacement
import sympy as sp
from sympy.polys.rings import ring
import response as angular
import radial_kernel as rad

R,t,x,y,z=ring("t,x,y,z",sp.QQ)
n=(x,y,z)
d=t*t-1
Z=R.zero
P=R.one
terms=[[(i,j-i) for i in range(j+1)] for j in range(4)]


def set_polarized(active):
    global terms
    terms=([[(i,j^i) for i in range(j+1) if i&j==i] for j in range(8)]
           if active else [[(i,j-i) for i in range(j+1)] for j in range(4)])


def lift(f,radial=False):
    return R.from_dict({(a[0],0,0,0) if radial else (0,*a):v for a,v in f.items()})


def prime(a):
    return a.diff(t)


def euler(a):
    return sum((v*a.diff(v) for v in n),Z)


def dot(f,g):
    return sum((f.diff(v)*g.diff(v) for v in n),Z)-euler(f)*euler(g)


def lap(a):
    return sum((a.diff(v).diff(v) for v in n),Z)-euler(euler(a))-euler(a)


def bracket(a,b):
    return sum((n[i]*(a.diff(n[(i+1)%3])*b.diff(n[(i+2)%3])
                     -a.diff(n[(i+2)%3])*b.diff(n[(i+1)%3])) for i in range(3)),Z)


def jet(a=Z,b=Z,c=Z):
    return [a,b,c]+[Z]*(len(terms)-3)


def add(*args):
    return [sum(v,Z) for v in zip(*args)]


def mul(a,b):
    return [sum((a[i]*b[j] for i,j in pairs if a[i] and b[j]),Z) for pairs in terms]


def sc(c,a):
    return [c*v for v in a]


def exp(a):
    aa=mul(a,a)
    return add(jet(P),a,sc(sp.Rational(1,2),aa),sc(sp.Rational(1,6),mul(a,aa)))


def cross(op,a,b):
    return [sum((op(a[i],b[j]) for i,j in pairs if a[i] and b[j]),Z) for pairs in terms]


def apply(op,a):
    return [op(v) for v in a]


def div_grad(c,f):
    return add(mul(c,apply(lap,f)),cross(dot,c,f))


def field_equations(fields):
    u,b,a,w,shift=fields
    ep=exp(add(sc(2,b),sc(-1,a)))
    ea=exp(a)
    def adv(f):
        return cross(bracket,shift,f)
    def vel(f):
        return add(apply(prime,f),sc(-1,adv(f)))
    ub,bb=vel(u),vel(b)
    flux=add(jet(P),sc(d,ub))
    normal_w=add(sc(d,vel(w)),sc(t,w))
    ww=mul(w,w)
    cos2=add(jet(P),sc(-d,ww))
    # sin(chi)cos(chi)/sqrt(d) up to cubic order.
    sw=add(w,sc(-2*d/3,mul(ww,w)))
    fu=mul(mul(ep,cos2),flux)
    gu=add(apply(prime,fu),div_grad(mul(ea,cos2),u),sc(-1,adv(fu)))
    fw=mul(ep,normal_w)
    gw=add(sc(d,apply(prime,fw)),sc(t,fw),sc(d,div_grad(ea,w)),sc(-d,adv(fw)),
           sc(-1,mul(sw,add(mul(ep,mul(flux,flux)),sc(d,mul(ea,cross(dot,u,u)))))))
    radial=add(jet(P),ww,sc(2*t,bb),sc(-2,mul(cos2,ub)),
               sc(d,add(mul(bb,bb),sc(-1,mul(cos2,mul(ub,ub))))),mul(normal_w,normal_w))
    curvature=add(jet(P),sc(-1,apply(lap,b)),sc(-1,mul(cos2,cross(dot,u,u))),sc(d,cross(dot,w,w)))
    common=mul(ep,radial)
    fb=mul(ep,add(jet(t),sc(d,bb)))
    gb=add(sc(-sp.Rational(1,2),apply(lap,ea)),common,sc(-1,apply(prime,fb)),adv(fb))
    ga=add(mul(ea,curvature),sc(-1,common))
    return [sc(2,gu),sc(2,gb),ga,sc(-2,gw)]


def spin_shear(F,s):
    """curl[div(F S(*grad s))] on the unit sphere."""
    b=[F.diff(v) for v in n]
    gF=[b[i]-n[i]*euler(F) for i in range(3)]
    v=[n[(i+1)%3]*s.diff(n[(i+2)%3])-n[(i+2)%3]*s.diff(n[(i+1)%3]) for i in range(3)]
    q=[sum((gF[j]*(v[i].diff(n[j])+v[j].diff(n[i])) for j in range(3)),Z)/2 for i in range(3)]
    curl=sum((n[i]*(q[(i+2)%3].diff(n[(i+1)%3])-q[(i+1)%3].diff(n[(i+2)%3]))
              for i in range(3)),Z)
    ell=(lap(s)+2*s)/2
    return curl+dot(F,ell)+F*lap(ell)


def shift_equation(fields):
    u,b,a,w,shift=fields
    ep=exp(add(sc(2,b),sc(-1,a)))
    def vel(v):
        return add(apply(prime,v),sc(-1,cross(bracket,shift,v)))
    z=add(sc(d,vel(w)),sc(t,w))
    cos2=add(jet(P),sc(-d,mul(w,w)))
    fb=mul(ep,add(jet(t),sc(d,vel(b))))
    fu=mul(mul(ep,cos2),add(jet(P),sc(d,vel(u))))
    fw=mul(ep,z)
    return add(sc(d,cross(spin_shear,ep,shift)),sc(-2,cross(bracket,fb,b)),
               sc(2,cross(bracket,fu,u)),sc(-2*d,cross(bracket,fw,w)))


def conserved_currents(fields):
    """Three angular flux densities (divide out the background k). The two
    transverse Noether charges use the target involution (sigma,chi)->(-sigma,-chi)."""
    u,b,a,w,shift=fields
    ep=exp(add(sc(2,b),sc(-1,a)))
    def vel(v):
        return add(apply(prime,v),sc(-1,cross(bracket,shift,v)))
    w2=mul(w,w)
    sig=mul(mul(ep,add(jet(P),sc(-d,w2))),add(jet(P),sc(d,vel(u))))
    sw=add(w,sc(-2*d/3,mul(w2,w)))
    zw=add(sc(d,vel(w)),sc(t,w))
    plus=sc(t+1,mul(mul(ep,exp(sc(-1,u))),add(mul(sw,add(jet(P),sc(d,vel(u)))),zw)))
    minus=sc(t-1,mul(mul(ep,exp(u)),add(mul(sw,add(jet(P),sc(d,vel(u)))),
                                        sc(-1,zw))))
    return sig,plus,minus


def make_fields(seeds):
    """(label,solid harmonic,dimensionless seed amplitude) triples."""
    fields=[jet() for _ in range(5)]
    for lab,h,amplitude in seeds:
        for slot,f in zip((0,1,3),rad.mode(lab)):
            fields[slot][1]+=lift(f,True)*lift(h)*amplitude
    for i,j in combinations_with_replacement(range(len(seeds)),2):
        a,f,ai=seeds[i]
        b,g,aj=seeds[j]
        amp=ai*aj/(1+(i==j))
        tot=a[0]+b[0]
        for L in range(abs(a[0]-b[0]),tot+1):
            if (tot-L)%2==0:
                H=angular.project(f*g,tot,L)
                if H:
                    for slot,v in enumerate(rad.second(a,b,L)):
                        fields[slot][2]+=lift(v,True)*lift(H)*amp
            elif L>=2:
                H=angular.project(angular.bracket(f,g),tot-1,L)
                if H:
                    v=rad.axial(a,b,L)
                    fields[4][2]-=lift(v,True)*lift(H)*amp/rad.J(L)
    return fields


@cache
def unit_average(ex,ey,ez,H):
    return angular.average(angular.x**ex*angular.y**ey*angular.z**ez*H)/angular.average(H**2)


def component(pol,H):
    result=rad.zero
    for (et,ex,ey,ez),c in pol.items():
        a=unit_average(ex,ey,ez,H)
        if a:
            result+=rad.t**et*(rad.number(c)*a)
    return result


@cache
def cubic_matrix(L,top):
    """Unknown polynomial coefficients plus the regular log amplitudes."""
    cols=[]
    for slot in range(4):
        deg=(top,top+1,top+1,top)[slot]
        parity=(L,L-1,L-1,L-1)[slot]%2
        basis=rad.d if slot in (0,2) else rad.one
        for j in range(parity,deg-int(basis.degree())+1,2):
            vals=[rad.zero]*4
            vals[slot]=basis*rad.t**j
            cols.append(rad.linear(*vals,L))
    n=len(cols)
    label=[]
    for kind in ('G','E'):
        if L==0 or (kind=='G' and L==1):
            continue
        u,b,w=rad.mode((L,kind))
        col=(2*(2*L+1)*u,rad.zero,-(2*L+1)*b,-2*(2*L+1)*rad.d*w)
        cols.append(col)
        label.append(kind)
    rows=sorted({(s,p) for c in cols for s,f in enumerate(c) for p in f})
    mat=sp.Matrix([[rad.number(c[s].get(p,sp.QQ.zero)) for c in cols] for s,p in rows])
    _,piv=mat.rref()
    red=mat[:,list(piv)]
    _,rr=red.T.rref()
    return n,label,cols,piv,[rows[i] for i in rr],red[list(rr),:].inv()


def solve_strong(eq,L,H,top=10,profiles=False):
    src=tuple(component(e[-1],H) for e in eq)
    n,labels,cols,piv,rows,inv=cubic_matrix(L,top)
    vec=inv*sp.Matrix([-rad.number(src[s].get(p,sp.QQ.zero)) for s,p in rows])
    sol=dict(zip(piv,vec))
    residual=[f+sum((cols[j][s]*v for j,v in sol.items()),rad.zero) for s,f in enumerate(src)]
    assert not any(residual), (L,[str(f) for f in residual])
    logs={kind:sol.get(n+j,0) for j,kind in enumerate(labels)}
    if not profiles:
        return logs
    fields=[rad.zero]*4
    i=0
    for slot in range(4):
        deg=(top,top+1,top+1,top)[slot]
        parity=(L,L-1,L-1,L-1)[slot]%2
        basis=rad.d if slot in (0,2) else rad.one
        for j in range(parity,deg-int(basis.degree())+1,2):
            fields[slot]+=basis*rad.t**j*sol.get(i,0)
            i+=1
    return fields,logs


def f3(L,Q,D,O):
    h2,h4=angular.project(Q*Q,4,2),angular.project(Q*Q,4,4)
    pr=angular.project
    if L==3:
        return (-20*pr(D*h2,3,L)/21+5*pr(D*h4,5,L)/7
                +15*pr(O*h2,5,L)/28-55*pr(O*h4,7,L)/126)
    return -57*pr(O*h2,5,L)/22+1235*pr(O*h4,7,L)/396


def compare(data,tests,kval,verbose=True):
    """Fixed physical k. All comparisons here use exact arithmetic."""
    kval=sp.Rational(kval)
    mass=sp.sqrt(1+kval**2)
    assert mass.is_Rational
    seeds=[]
    for l,h,g,e in data:
        for kind,am in [('G',mass*g-e),('E',mass*e-g)]:
            am=sp.sympify(am).subs(angular.M,mass)*kval**(l-1)
            if am:
                seeds.append(((l,kind),h,am))
    fields=make_fields(seeds)
    eq=field_equations(fields)
    for L,H in tests:
        for row in eq:
            assert component(row[1],H)==component(row[2],H)==0
        logs=solve_strong(eq,L,H)
        vals={}
        for kind,c in logs.items():
            decay=c*angular.legendre_ratio(L,kind)
            other=0
            for indices in combinations_with_replacement(range(len(seeds)),3):
                vals3=[seeds[s] for s in indices]
                if (sum(v[0][0] for v in vals3)-L)%2 or (sum(v[0][1]=='E' for v in vals3)+(kind=='E'))%2:
                    continue
                inds=[(v[0][0],v[0][1],v[1]) for v in vals3]
                factor=sp.prod(v[2] for v in vals3)/sp.prod(sp.factorial(indices.count(i)) for i in set(indices))
                other+=angular.seed_kernel((L,kind,H),inds)*factor
            assert decay==other,(L,kind,decay,other)
            vals[kind]=decay
        if verbose:
            print('k',kval,'L',L,'regular degree derivatives',logs,'decays',vals,'PASS',flush=True)
    return eq


if __name__=='__main__':
    x,y,z,r=angular.x,angular.y,angular.z,angular.r2
    e=sp.S.One
    T=x*(x*x-3*y*y)
    data=[(2,(3*z*z-r)/2,-e/2,e/2),(3,T,-5*e/8,5*e/8)]
    compare(data,[(3,T),(5,T*(r-9*z*z))],sp.Rational(9,40))
