"""Derive Q^2 T obstructions in affine Gaussian null gauge.

Independent algebra: tensor contractions come from the included GNC equations.
Coefficients live in Q or Q(c). Keys are north-pole Wigner components of Q,T.
Projection uses only the five possible quadratic or cubic angular offsets.
"""
from __future__ import annotations
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import argparse
import json
import sys
import time
import sympy as sp

sys.dont_write_bytecode = True
root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root.parent / "non_axisymmetric/implementation_a"))
from gnc import BACKGROUND, EQ, equations

# The seven unknowns are (b,a,P+,P-,h,shear++,shear--).  h=gamma+-.
unit = None
rad_c = None
tidal_j = None
qcap, tcap = 2, 1
empty = ((), None)
MONOPOLE = 3  # distinguished level-one spin-zero input, outside the five Q indices


def sc(v):
    return unit * v


def put(d, key, value):
    if value:
        old = d.get(key)
        if old is not None:
            value = old + value
        if value:
            d[key] = value
        elif old is not None:
            del d[key]


class Jet:
    """Sparse Q,T polynomial truncated modulo Q^3,T^2, including radial weight."""
    __slots__ = ("d",)

    def __init__(self, d=None):
        self.d = {} if d is None else d

    @staticmethod
    def const(v):
        return Jet({empty: sc(v)}) if v else Jet()

    def __bool__(self):
        return bool(self.d)

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = Jet.const(other)
        d = self.d.copy()
        for key,val in other.d.items():
            put(d,key,val)
        return Jet(d)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k,v in self.d.items()})

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def times(self, amp):
        if not amp:
            return Jet()
        if amp == 1:
            return self
        return Jet({k:v*amp for k,v in self.d.items()})

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return self.times(other)
        d = {}
        for (qs,t),v in self.d.items():
            for (rs,u),w in other.d.items():
                if t is not None and u is not None:
                    continue
                if len(qs)+len(rs)>qcap or (tcap==0 and (t is not None or u is not None)):
                    continue
                key = tuple(sorted(qs+rs)), t if t is not None else u
                put(d,key,v*w)
        return Jet(d)

    __rmul__ = __mul__

    def inv(self):
        bg = self.d[empty]
        tail = self.times(-1/bg) + 1
        result = Jet.const(1)
        for _ in range(qcap+tcap):
            result = result*tail + 1
        return result.times(1/bg)

    def half(self):
        return self.times(unit/2)

    def rad(self,w):
        return Jet({k:y for k,v in self.d.items()
                    if (y:=v*(w+len(k[0])+(rad_c if k[1] is not None else 0)))})

    def angular(self, sign, spin=None):
        d = {}
        for (qs,t),v in self.d.items():
            for i,h in enumerate(qs):
                if h == MONOPOLE:
                    continue
                coeff = 2-h if sign==1 else -(2+h)
                if coeff:
                    new = tuple(sorted(qs[:i]+(h+sign,)+qs[i+1:]))
                    put(d,(new,t),v*coeff)
            if t is not None:
                coeff = tidal_j-t if sign==1 else -(tidal_j+t)
                if coeff:
                    put(d,(qs,t+sign),v*coeff)
        return Jet(d)

    def grade(self, q, t):
        return Jet({k:v for k,v in self.d.items() if len(k[0])==q and (k[1] is not None)==t})

    def casimir(self):
        # Here called only at spin zero: C=-D_-D_+.
        return -self.angular(1).angular(-1)

    def project(self,L,allowed):
        cur = self
        for j in allowed:
            if j!=L:
                h = j*(j+1)
                cur = (cur.casimir()-cur.times(h)).times(unit/(L*(L+1)-h))
        return cur


def add_fields(a,b):
    return [x+y for x,y in zip(a,b)]


def linear(mode, tower, include_monopole=False):
    if mode == "Q":
        Q = Jet({((0,),None):unit})
        z = Jet()
        s = Jet({((MONOPOLE,),None):unit}) if include_monopole else z
        return [s.times(-2),Q+s,z,z,Q.times(8)-s.times(4),z,z]
    a = Jet({((),0):unit})
    b = a.times(-2 if tower=="mp" else 2*(rad_c-1)/(rad_c+2))
    pp,pm = [b.angular(s).times(unit/(rad_c-1)) for s in (1,-1)]
    cp,cm = [p.angular(s).times(2/rad_c) for p,s in ((pp,1),(pm,-1))]
    return [b,a,pp,pm,Jet(),cp,cm]


def only_source(ys,gq,gt):
    global qcap,tcap
    qcap,tcap = gq,gt
    return {k:v.grade(gq,gt) for k,v in zip(EQ,equations(ys))}


def scalar_system(t,J):
    h = J*(J+1)
    A = (t+1)*((t+2)-h/(t-1))/2
    B = 2*(t+1)
    C = -h/(t-1)
    D = h-t*(t+1)
    return A,B,C,D


def induced(src,t,allowed):
    trace = src["E11"].times(2/(t*(t-1)))
    U = trace.times(t/2)-src["E01"]
    V = trace.times(t/2)-src["M0"]
    b,a = Jet(),Jet()
    for J in allowed:
        A,B,C,D = scalar_system(t,J)
        det = A*D-B*C
        up,vp = U.project(J,allowed),V.project(J,allowed)
        b = b+(up.times(D)-vp.times(B)).times(1/det)
        a = a+(vp.times(A)-up.times(C)).times(1/det)
    pp,pm = [b.angular(s).times(unit/(t-1)) for s in (1,-1)]
    cp,cm = [p.angular(s).times(2/t)+src[name].times(2/(t*(t+1)))
             for s,p,name in ((1,pp,"E22"),(-1,pm,"E33"))]
    return [b,a,pp,pm,trace,cp,cm]


def cubic_log(src,t,L,allowed):
    h = L*(L+1)
    trace = src["E11"].times(2/(t*(t-1)))
    U = trace.times(t/2)-src["E01"]
    V = trace.times(t/2)-src["M0"]
    A,B,C,D = scalar_system(t,L)
    # Differentiate AD-BC at fixed angular eigenvalue.
    Aprime = ((t+2)-h/(t-1))/2+(t+1)*(1+h/(t-1)**2)/2
    slope = Aprime*D - A*(2*t+1) - 2*C-B*h/(t-1)**2
    assert A*D-B*C == 0
    return (V.times(A)-U.times(C)).project(L,allowed).times(1/slope)


def candidate_spins(j, width):
    if isinstance(j,Fraction):
        return [j+d for d in range(-width,width+1,2) if j+d>=0]
    return [j+d for d in range(-width,width+1,2)]


def output_modes(poly,L,samples=2):
    if isinstance(tidal_j,Fraction):
        samples=min(samples,int(tidal_j),int(L))
    result = []
    for m in range(samples+1):
        result.append(poly.d.get(((0,0),m),sc(0)))
        if m<samples:
            poly=poly.angular(1).times(unit/(L-m))
    return result


def run(tower,c,log=print,return_full=False,include_monopole=False):
    global rad_c,tidal_j,unit
    rad_c=c
    tidal_j=c+(-1 if tower=="mp" else 1)
    unit=c/c
    bg=[Jet.const(v) for v in BACKGROUND]
    q=linear("Q",tower,include_monopole=include_monopole)
    tdata=linear("T",tower)
    ys=add_fields(add_fields(bg,q),tdata)
    log("induced Q^2", flush=True)
    qqsource=only_source(add_fields(bg,q),2,0)
    qq=induced(qqsource,sc(2),list(map(sc,(0,2,4))))
    log("induced QT", flush=True)
    qtsource=only_source(ys,1,1)
    qt=induced(qtsource,c+1,candidate_spins(tidal_j,2))
    log("cubic source",flush=True)
    cubic=only_source(add_fields(add_fields(ys,qq),qt),2,1)
    result=[]
    for L in (c+1,c+3):
        allowed=candidate_spins(tidal_j,4)
        if L not in allowed:
            p=Jet()
        else:
            p=cubic_log(cubic,c+2,L,allowed)
        result.append(p if return_full else output_modes(p,L))
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tower",choices=["mp","black"])
    parser.add_argument("c",help="integer or symbol")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    if args.c=="symbol":
        from sympy.polys.fields import field
        field_,c = field("c",sp.QQ)
    else:
        c=Fraction(int(args.c))
    start=time.time()
    result=run(args.tower,c)
    def stringify(v):
        if args.c!="symbol":
            return str(v)
        return str(sp.factor(v.as_expr()))
    formatted=[[stringify(v) for v in row] for row in result]
    print(formatted)
    if args.output:
        args.output.write_text(json.dumps({"c":args.c,"tower":args.tower,"rows_m012":formatted},indent=2)+"\n")
    print("elapsed",round(time.time()-start,3),"seconds")


if __name__=="__main__":
    main()

