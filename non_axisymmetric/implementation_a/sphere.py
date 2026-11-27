"""Exact polynomials on the free multipoles in a parallel round-sphere frame.

Each entire equivariant field is determined by its value polynomial at the
north pole for independently variable input multipoles. At another point,
rotate all the input multipoles. The dyad is e1 +/- i e2, with q[+,-]=2.
At the pole, horizontal derivatives act by D+ A_m=(j-m) A_(m+1)
and D- A_m=-(j+m) A_(m-1). Leibniz extends them to all monomials.
Their commutator on a spin-s covariant component is -2s, the unit
sphere curvature. A scalar has Laplacian D-D+. Smooth angular fields are
finite Wigner representations at each radial order. A polynomial
identity at the pole for every input therefore holds on the whole sphere.
"""
from functools import lru_cache
from math import gcd, lcm


BITS = 5                     # each exponent must be below 32
MASK = (1 << BITS) - 1
labels = [None]              # digit zero is the power of log(r)
ident = {}


def variables(nmax):
    for n in range(1, nmax + 1):
        for j in (n-1, n+1):
            for m in range(-j, j+1):
                key = (n, j, m)
                if key not in ident:
                    ident[key] = 1 << (BITS * len(labels))
                    labels.append(key)


@lru_cache(None)
def factors(k):
    parts = []
    while k:
        bit = (k & -k).bit_length()-1
        base = bit - bit % BITS
        exponent = (k >> base) & MASK
        parts.append((base // BITS, exponent))
        k -= exponent << base
    return tuple(parts)


@lru_cache(None)
def ladder(k, sign):
    terms = []
    for idx, power in factors(k):
        if not idx:
            continue
        n, j, m = labels[idx]
        a = j-m if sign == 1 else -(j+m)
        if a:
            terms.append((k - (1 << (BITS*idx)) + ident[n,j,m+sign], power*a))
    return tuple(terms)


class Poly:
    """Sparse integer numerator with one positive, reduced denominator."""
    __slots__ = ('d','den')

    def __init__(self, d, den=1):
        self.d = {k:v for k,v in d.items() if v}
        div = abs(den)
        if div != 1:
            for v in self.d.values():
                div = gcd(div, v)
                if div == 1:
                    break
        if den < 0:
            div = -div
        self.den = den // div
        if div != 1:
            self.d = {k:v//div for k,v in self.d.items()}

    def __bool__(self):
        return bool(self.d)

    def __neg__(self):
        return self.scale(-1)

    def scale(self, p, q=1):
        if not p or not self:
            return ZERO
        if p == q:
            return self
        return Poly({k:v*p for k,v in self.d.items()}, self.den*q)

    def __add__(self, other):
        if not isinstance(other, Poly):
            other = const(other)
        if not other:
            return self
        if not self:
            return other
        den = lcm(self.den, other.den)
        a, b = den//self.den, den//other.den
        d = {k:v*a for k,v in self.d.items()}
        for k,v in other.d.items():
            d[k] = d.get(k, 0) + v*b
        return Poly(d, den)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return self.scale(other)
        if not self or not other:
            return ZERO
        d = {}
        for k,v in self.d.items():
            for h,w in other.d.items():
                t = k+h
                d[t] = d.get(t,0) + v*w
        return Poly(d, self.den*other.den)

    __rmul__ = __mul__

    def ang(self, sign):
        d = {}
        for k,v in self.d.items():
            for h,a in ladder(k, sign):
                d[h] = d.get(h,0) + a*v
        return Poly(d, self.den)

    def logdiff(self):
        return Poly({k-1:(k & MASK)*v for k,v in self.d.items() if k & MASK}, self.den)

    def logpart(self, p):
        return Poly({k-p:v for k,v in self.d.items() if (k & MASK) == p}, self.den)

    def withlog(self, p):
        return Poly({k+p:v for k,v in self.d.items()}, self.den)


ZERO = Poly({})
ONE = Poly({0:1})


def const(n):
    return ONE.scale(n)


def seed(n,j):
    return Poly({ident[n,j,0]:1})


def spin_to_zero(p, s):
    for _ in range(abs(s)):
        p = p.ang(-1 if s>0 else 1)
    return p


def spin_factor(j, s):
    """Unnormalized ladder from spin s to 0, acting on one copy of V_j."""
    a = 1
    for k in range(1,abs(s)+1):
        a *= -(j+k) if s>0 else (j+k)
    return a


def from_zero(p, j, s):
    a = 1
    for k in range(abs(s)):
        p = p.ang(1 if s>0 else -1)
        a *= (j-k) if s>0 else -(j-k)
    return p.scale(1,a)


def split_scalar(p, limit):
    """Spectral interpolation on exact eigenvalues j(j+1) of -Delta."""
    if not p:
        return {}
    newton = [p]
    for j in range(limit):
        cur = newton[-1]
        nxt = -cur.ang(1).ang(-1) - cur.scale(j*(j+1))
        if not nxt:
            break
        newton.append(nxt)
    out = {}
    # Newton divided differences of the spectral delta at each eigenvalue.
    for j in range(len(newton)):
        field = ZERO
        denom = 1
        for k in range(j):
            denom *= j*(j+1)-k*(k+1)
        for k in range(j,len(newton)):
            if k>j:
                denom *= j*(j+1)-k*(k+1)
            field += newton[k].scale(1,denom)
        if field:
            out[j] = field
    return out


class Series:
    """Normalized radial coefficients; powers of r on tensor indices are external."""
    N = 0
    __slots__ = ('c',)

    def __init__(self, c):
        self.c = c

    @classmethod
    def num(cls, v):
        return cls([const(v)] + [ZERO]*cls.N)

    def __add__(self, o):
        if not isinstance(o, Series):
            o = self.num(o)
        return Series([a+b for a,b in zip(self.c,o.c)])

    __radd__ = __add__

    def __neg__(self):
        return Series([-a for a in self.c])

    def __sub__(self, o):
        return self + -o

    def __rsub__(self, o):
        return -self + o

    def __mul__(self, o):
        if not isinstance(o, Series):
            return Series([a.scale(o) for a in self.c])
        out = [ZERO]*(self.N+1)
        for i,a in enumerate(self.c):
            if a:
                for j in range(self.N+1-i):
                    if o.c[j]:
                        out[i+j] += a*o.c[j]
        return Series(out)

    __rmul__ = __mul__

    def inv(self):
        c = self.c[0]
        assert set(c.d)=={0}
        recip = (c.den, c.d[0])
        out = [ONE.scale(*recip)]
        for n in range(1,self.N+1):
            v = sum((self.c[k]*out[n-k] for k in range(1,n+1)), ZERO)
            out.append((-v).scale(*recip))
        return Series(out)

    def half(self):
        return Series([a.scale(1,2) for a in self.c])

    def rad(self, w):
        return Series([a.scale(n+w) + a.logdiff() for n,a in enumerate(self.c)])

    def angular(self, sign, spin):
        return Series([a.ang(sign) for a in self.c])
