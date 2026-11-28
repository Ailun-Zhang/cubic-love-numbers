"""First log of the static Einstein-Maxwell quotient in geodesic polar gauge.

Use an independent spherical scalar recurrence. No GNC solver or data files are
imported. Keep terms through Q^2 T, then project the scalar equations. The
default calculation keeps c symbolic at m=1,2. Units give B_Q=P2/2 for q=1.
"""
from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import json
import sys
import sympy as sp
from sympy.polys.fields import field

K, c = field("c", sp.QQ)
one = K.one
zero = K.zero
finite_c = None


def put(mapping, key, value):
    if value:
        updated = mapping.get(key, zero) + value
        if updated:
            mapping[key] = updated
        else:
            mapping.pop(key, None)


def degree(k, h):
    return k*c + h


@lru_cache(None)
def multiply_zonal(p, h, k, m):
    """A-amplitude expansion of P_p(z) phi_{l,m}, where l=k*c+h.
    For pure zonal factors k=0 and m=0. Return offsets of the output l.
    """
    if p == 0:
        return {h: one}
    prev = multiply_zonal(p-1, h, k, m)
    result = {}
    for b, value in prev.items():
        l = degree(k, b)
        up = ((l+1)**2 - m*m)/((l+1)*(2*l+1))
        dn = l/(2*l+1)
        put(result, b+1, (2*p-1)*value*up/p)
        if not k or finite_c is None or finite_c+b > m:
            put(result, b-1, (2*p-1)*value*dn/p)
    if p > 1:
        for b, value in multiply_zonal(p-2, h, k, m).items():
            put(result, b, -(p-1)*value/p)
    return result


class Jet:
    """Linear combinations of (Q^i T^k, harmonic degree k*c+h)."""
    def __init__(self, data=None):
        self.a = {} if data is None else data

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = seed(0, 0, 0, other)
        data = dict(self.a)
        for index, value in other.a.items():
            put(data, index, value)
        return Jet(data)

    __radd__ = __add__

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def scale(self, a):
        return Jet({i: x*a for i, x in self.a.items()}) if a else Jet()

    def __mul__(self, other):
        return self.combine(other, False) if isinstance(other, Jet) else self.scale(other)

    __rmul__ = __mul__

    def combine(self, other, gradient):
        out = {}
        for (i, k, h), a in self.a.items():
            for (j, s, d), b in other.a.items():
                if i+j > 2 or k+s > 1:
                    continue
                p, start = (d, h) if k else (h, d)
                l1, l2 = degree(k, h), degree(s, d)
                evsum = l1*(l1+1)+l2*(l2+1) if gradient else 0
                for f, mult in multiply_zonal(p, start, k+s, azimuth if k+s else 0).items():
                    L = degree(k+s, f)
                    coeff = (evsum-L*(L+1))/2 if gradient else 1
                    put(out, (i+j, k+s, f), a*b*mult*coeff)
        return Jet(out)

    def part(self, index):
        return Jet({a: b for a, b in self.a.items() if a[:2] == index})

    def D(self, add=0):
        return Jet({(i,k,h): y for (i,k,h),x in self.a.items() if (y:=x*(i+k*c+add))})

    def lap(self):
        return Jet({(i,k,h): y for (i,k,h),x in self.a.items()
                    if (y:=-x*degree(k,h)*(degree(k,h)+1))})

    def inverse_pencil(self, index, offset):
        i, k = index
        a = i+k*c+offset
        return Jet({(i,k,h): v/(a*(a+1)-degree(k,h)*(degree(k,h)+1))
                    for (_,_,h), v in self.part(index).a.items()})


def seed(i, k, h, value):
    return Jet({(i,k,h): one*value}) if value else Jet()


def grad(f, g):
    return f.combine(g, True)


def div_tensor(f, g, z):
    """div[(df dg+dg df-Omega*(df.dg)) grad z], with indices raised."""
    return (f.lap()*grad(g,z) + g.lap()*grad(f,z) - grad(f,g)*z.lap()
            + grad(f,grad(g,z)) + grad(g,grad(f,z)) - grad(z,grad(f,g)))


def solve(tower, m):
    global azimuth
    azimuth = m
    shift = -1 if tower == "mp" else 1
    j = c+shift
    q_b = seed(1,0,2,one/2)
    q_h = -q_b
    t_b = seed(0,1,shift,zero if tower=="mp" else (2*j-1)/(2*(j+1)))
    t_h = seed(0,1,shift,-one) if tower=="mp" else t_b.scale(-3/(2*j-1))

    B = q_b+t_b
    H = 1+q_h+t_h
    trace = 8*B
    psi = Jet({(i,k,h): v/(2*(i+k*c)) for (i,k,h),v in trace.a.items()})
    primary = ((one,q_h,q_b),(c,t_h,t_b))

    def lap_change(z, target):
        # gamma=exp(2 psi)*(Omega+p), p is trace free and starts at degree 2.
        change = (-2*psi+2*psi*psi)*z.lap()
        if target == (2,1):
            # p_ab=-8 SUM[(dH_1 dB_1 + dB_1 dH_1)^TF]/[w(w+1)].
            for a, f, _ in primary:
                for b, _, g in primary:
                    if f.a and g.a:
                        change += div_tensor(f,g,z).scale(8/((a+b)*(a+b+1)))
        return change.part(target)

    def b_rhs(target):
        b1 = B.D(1)
        # 1/(1-HB)=1+HB+...; the norm is already quadratic.
        norm = b1*b1 + (1-2*psi)*grad(B,B)
        return (-trace*b1 - lap_change(B,target) - 2*H*(1+H*B)*norm).part(target)

    def trace_rhs(target):
        hb = H*B
        # tr(K^2)=k^2/2 until order four. Radial derivative is exact in this gauge.
        return (-trace*trace* (one/2) -
                8*H.D(-1)*B.D(1)*(1+2*hb+3*hb*hb)).part(target)

    def h_rhs(target):
        h1 = H.D(-1)
        hb = H*B
        norm = h1*h1 + (1-2*psi)*grad(H,H)
        return (-trace*h1 - lap_change(H,target) -
                2*B*(1+hb+hb*hb)*norm).part(target)

    induced = {}
    for target in ((2,0),(1,1)):
        w = target[0]+c*target[1]
        bnew = b_rhs(target).inverse_pencil(target, 1)
        B += bnew
        knew = trace_rhs(target).scale(1/(w+1))
        trace += knew
        psi += knew.scale(1/(2*w))
        hnew = h_rhs(target).inverse_pencil(target,-1)
        H += hnew
        induced[str(target)] = {str(k[2]): render(v) for k,v in bnew.a.items()}

    target = (2,1)
    n = c+2
    low, high = c+1,c+3
    bs = b_rhs(target)
    # Upper B log comes from the radial derivative of (D+1)(D+2).
    upper_b_log = bs.a.get((2,1,3),zero)/(2*n+3)
    high_a = upper_b_log*2*(high+1)/(2*high-1)

    # B has an analytic particular coefficient in the lower resonant H channel.
    lower_b = bs.a.get((2,1,1),zero)/((n+1)*(n+2)-low*(low+1))
    B += seed(2,1,1,lower_b)
    trace += trace_rhs(target).scale(1/(n+1))
    lower_h_source = h_rhs(target).a.get((2,1,1),zero)
    low_a = -lower_h_source/(2*n-1)
    return low_a,high_a,induced


def expected(tower, m):
    u=m*m
    if tower=="mp":
        a = (-6*u*(c+4)*(c*c-u)*((c+1)**2-u)*(2*c*c+7)
             /(c*(c+1)**2*(c+2)*(2*c-1)*(2*c+1)*(2*c+3)*(2*c+5)))
        return a,zero
    b=(18*u*(c-1)*(c+4)*(3*c*c+9*c+5-5*u)
       /((c+1)*(c+2)**2*(2*c+1)*(2*c+3)*(2*c+5)**2))
    d=(-6*u*(c-1)*(c+4)*((c+2)**2-u)*((c+3)**2-u)*(2*c*c+12*c+25)
       /((c+1)*(c+2)**3*(c+3)*(2*c+3)*(2*c+5)**2*(2*c+7)))
    return b,d


def render(value):
    return str(value) if isinstance(value,Fraction) else str(sp.factor(value.as_expr()))


def finite_checks(levels):
    global c,one,zero,finite_c
    one,zero = Fraction(1),Fraction(0)
    records={}
    for level in levels:
        c,finite_c=Fraction(level),level
        multiply_zonal.cache_clear()
        cases={}
        for tower,j in (("mp",level-1),("black",level+1)):
            for m in range(1,j+1):
                low,high,_=solve(tower,m)
                assert isinstance(low,Fraction) and isinstance(high,Fraction)
                assert (low,high)==expected(tower,m),(level,tower,m,low,high)
                cases[f"{m},{tower}"]=[str(low),str(high)]
        records[str(level)]=cases
        print(f"c={level}: {2*len(cases)} exact physical entries verified",flush=True)
    Path(__file__).with_name("polar_finite.json").write_text(json.dumps(records,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--finite"]:
        finite_checks(list(map(int,sys.argv[2:])) or [2,3,4,5,6,7,8,10])
        raise SystemExit
    cases = [(s, m) for s in ("mp","black") for m in (1,2)]
    if len(sys.argv)>1:
        cases = [(sys.argv[1],int(sys.argv[2]))]
    report = {}
    for tower,m in cases:
        a,b,induced = solve(tower,m)
        print(f"{tower} m={m}",[str(sp.factor(z.as_expr())) for z in (a,b)],flush=True)
        test=expected(tower,m)
        assert (a,b)==test,(tower,m, tuple(sp.factor((x-y).as_expr()) for x,y in zip((a,b),test)))
        report[f"{tower},{m}"] = {"derived":[str(sp.factor(z.as_expr())) for z in (a,b)],
                                  "residuals":["0","0"],"quadratic_B":induced}
    if len(sys.argv)==1:
        Path(__file__).with_name("polar_check.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")

