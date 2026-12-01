"""Exact radial part of the static RN four-mode vertex, t=rho/k.

Polynomials are over QQ. G labels longitudinal seed gravity, E transverse
seed electricity. Angular scalar products and curls are factored out.
"""
from functools import cache
from itertools import combinations, permutations
from math import prod

import sympy as sp
from sympy.polys.rings import ring

R, t = ring("t", sp.QQ)
d = t*t-1
zero, one = R.zero, R.one
Q = sp.Rational


def prime(f):
    return f.diff(t)


def number(a):
    return sp.QQ.to_sympy(a)


def integral(f):
    return sum((2*number(a)/(n+1) for (n,), a in f.items() if n % 2 == 0), sp.S.Zero)


def J(l):
    return l*(l+1)


@cache
def mode(label):
    l, kind = label
    x = sp.Symbol('x')
    p = sp.Poly(sp.legendre(l,x),x)
    P = sum((t**i * a for (i,),a in p.terms()),zero)
    if kind == "G":
        scale = p.LC()*l*(l-1)
        return d*prime(prime(P))/scale, -2*prime(P)/scale, zero
    return zero, zero, prime(P)/(l*p.LC())


def zz(w):
    return d*prime(w)+t*w


@cache
def sources(i,j,L):
    u,b,w = mode(i)
    v,c,h = mode(j)
    z, y = zz(w), zz(h)
    up,bp,vp,cp=map(prime,(u,b,v,c))
    grad = Q(J(i[0])+J(j[0])-J(L),2)
    eu = 2*prime(4*b*c-2*d*w*h+2*d*(b*vp+c*up))
    k2=2*(w*h+d*(bp*cp-up*vp)+z*y)-4*(b*vp+c*up)
    eb=2*(k2-prime(2*d*(b*cp+c*bp)))
    ea=2*grad*(-u*v+d*w*h)-(4*b*c+4*t*(b*cp+c*bp)+k2)
    ew=4*(b*h+c*w+t*(b*y+c*z)-prime(d*(b*y+c*z))+d*(w*vp+h*up))
    # Curl of the Euler derivative with respect to the divergence-free shift.
    curl=2*(-d*(bp*c-cp*b)+(2*b+d*up)*v-(2*c+d*vp)*u-d*(z*h-y*w))
    return eu,eb,ea,ew,curl


def linear(U,B,A,W,L):
    lam=J(L)
    return (2*(prime(d*prime(U))-lam*U+2*prime(B)-prime(A)),
            -2*prime(d*prime(B))-4*prime(U)+lam*A+2*t*prime(A),
            (lam-2)*B-2*t*prime(B)+2*prime(U)+2*A,
            -2*d*(d*prime(prime(W))+4*t*prime(W)+(2-lam)*W))


@cache
def matrices(n,L):
    # Polynomial class regular at both ends. Gauge kernels at L=0,1 are
    # fixed by setting free coefficients to zero in reduced row echelon form.
    cols=[]
    for slot in range(4):
        degree=(n-1,n,n,n-2)[slot]
        basis=d if slot in [0,2] else one
        rem=degree-int(basis.degree())
        for power in range(rem%2,rem+1,2):
            fields=[zero]*4
            fields[slot]=basis*t**power
            cols.append(tuple(fields))
    images=[linear(*c,L) for c in cols]
    keys=sorted({(j,e) for img in images for j,p in enumerate(img) for e in p})
    matrix=sp.Matrix([[number(img[j].get(e,sp.QQ.zero)) for img in images] for j,e in keys])
    _,pivots=matrix.rref()
    reduced=matrix[:,list(pivots)]
    _, rows=reduced.T.rref()
    inverse=reduced[list(rows),:].inv() if rows else sp.zeros(0)
    return [cols[p] for p in pivots],[keys[i] for i in rows],inverse


@cache
def second(i,j,L):
    src=sources(i,j,L)[:4]
    cols,keys,inverse=matrices(i[0]+j[0],L)
    vec=inverse*sp.Matrix([-number(src[s].get(e,sp.QQ.zero)) for s,e in keys])
    fields=tuple(sum((col[p]*v for col,v in zip(cols,vec)),zero) for p in range(4))
    residual=tuple(x+y for x,y in zip(linear(*fields,L),src))
    if any(residual):
        raise ValueError((i,j,L,[str(z) for z in residual]))
    return fields


@cache
def axial(i,j,L):
    if L<=1:
        assert not sources(i,j,L)[4] or L==0
        return zero
    return (2*sources(i,j,L)[4]).exquo(d)/(J(L)-2)


@cache
def exchange(i,j,p,q,L,odd):
    if odd:
        if L<2:
            return 0
        return integral(sources(i,j,L)[4]*axial(p,q,L))/J(L)
    return integral(sum((s*f for s,f in zip(sources(i,j,L),second(p,q,L))),zero))


@cache
def contact(labels):
    """Angle-independent contact and the six labelled gradient contacts."""
    modes=[mode(a) for a in labels]
    base=zero
    for i,j,k,l in permutations(range(4)):
        u,b,w=modes[i]
        v,c,h=modes[j]
        f,g,y=modes[k]
        m,n,z=modes[l]
        base+=(-d*w*h*y*z/3 + d**2*w*h*prime(f)*prime(m)
               -8*b*c*g*prime(m)/3
               +2*b*c*(y*z+d*(prime(g)*prime(n)-prime(f)*prime(m))+zz(y)*zz(z))
               +4*b*d*h*y*prime(m))
    gradients={}
    for i,j in combinations(range(4),2):
        k,l=sorted(set(range(4))-{i,j})
        gradients[i,j]=integral(4*d*modes[i][0]*modes[j][0]*modes[k][2]*modes[l][2])
    return integral(base),gradients


if __name__=="__main__":
    labels=[(1,'E'),(2,'G'),(2,'E'),(3,'G'),(3,'E')]
    count=0
    for i in labels:
        for j in labels:
            for L in range(abs(i[0]-j[0]),i[0]+j[0]+1):
                if (i[0]+j[0]-L)%2==0:
                    second(i,j,L)
                else:
                    axial(i,j,L)
                count+=1
    print(count,"ordered second-order angular channels, exact zero residual")
