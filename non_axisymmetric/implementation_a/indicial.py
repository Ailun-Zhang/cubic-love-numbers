"""Indicial pencil before angular or radial specialization, including both helicities.

At t>1 E_rr fixes the trace, staticity fixes both P components and E_++,
E_-- fix the two shears when present. With J=j(j+1) the scalar rows reduce to
  [(t+2)(t-1)-J] b + 4(t-1) a = 0,
  -J b/(t-1) + [J-t(t+1)] a = 0.
The determinant is -(t-j-1)(t-j+1)(t+j)(t+j+2). Thus arbitrarily high
smooth multipoles add no other homogeneous kernels. The raw pencil verifies
existence and full log-column rank at each of the two allowed spins.
At t=1 the cut sets P=0. Then b is constant, the shears vanish, and for
j>0 the trace is 8a and (J-6)a=0. The monopole has b=-2a, trace=-4a.
Here 'trace' denotes the +- dyad component, equal to the round trace.
"""
from functools import lru_cache
import sympy as sp
from gnc import BACKGROUND, SPINS, EQSPIN, equations

t,j = sp.symbols('t j')           # real indicial exponent, nonnegative integer spin


class Linear:
    __slots__ = ('c','v')
    def __init__(self,c,v=0):
        self.c,self.v = sp.sympify(c),sp.sympify(v)

    def __add__(self,o):
        if isinstance(o,Linear):
            return Linear(self.c+o.c,self.v+o.v)
        return Linear(self.c+o,self.v)

    __radd__ = __add__

    def __neg__(self):
        return Linear(-self.c,-self.v)

    def __sub__(self,o):
        return self + -o

    def __rsub__(self,o):
        return -self + o

    def __mul__(self,o):
        if isinstance(o,Linear):
            return Linear(self.c*o.c,self.c*o.v+self.v*o.c)
        return Linear(self.c*o,self.v*o)

    __rmul__ = __mul__

    def half(self):
        return self*sp.Rational(1,2)

    def inv(self):
        return Linear(1/self.c,-self.v/self.c**2)

    def rad(self,w):
        return Linear(self.c*w,(w+t)*self.v)

    def angular(self,sign,s):
        return Linear(0,(j-s if sign==1 else -(j+s))*self.v)


@lru_cache(None)
def pencil():
    amps = sp.symbols('u:7')
    residual = equations([Linear(c,u) for c,u in zip(BACKGROUND,amps)])
    assert all(v.c==0 for v in residual)
    return sp.Matrix([v.v.expand() for v in residual]).jacobian(amps).applyfunc(sp.factor)


@lru_cache(None)
def block(n,ell):
    cols = [k for k,s in enumerate(SPINS) if abs(s)<=ell]
    rows = [k for k,s in enumerate(EQSPIN) if abs(s)<=ell]
    mat = pencil().extract(rows,cols).subs(j,ell)
    row_ids = rows.copy()
    if n==1:                     # P_1=0 fixes the cut of the horizon
        for c in (2,3):
            if c in cols:
                extra = sp.zeros(1,len(cols))
                extra[cols.index(c)] = 1
                mat = mat.col_join(extra)
                row_ids.append(16+c-2)
    M,dm,d2 = (v.subs(t,n) for v in (mat,mat.diff(t),mat.diff(t,2)/2))
    ker = M.nullspace()
    assert len(ker)==int(ell in (n-1,n+1)), (n,ell,M,ker)
    extended = M
    K = None
    normal = None
    if ker:
        K = ker[0]
        normcol = next(c for c in (1,0,4,5,6,2,3) if c in cols and K[cols.index(c)])
        normal = cols.index(normcol)
        K /= K[normal]
        extended = M.row_join(dm*K)
        normrow = sp.zeros(1,extended.cols)
        normrow[normal]=1
        extended = extended.col_join(normrow)
    # Identity for arbitrary RHS in the column space; all unused rows are also checked.
    independent = list(extended.T.rref()[1])
    assert len(independent)==extended.cols, (n,ell,'defective root')
    right = extended.extract(independent,list(range(extended.cols))).inv()
    return cols,row_ids,M,dm,d2,K,normal,independent,right


if __name__=='__main__':
    from gnc import EQ,FIELDS
    m = pencil()
    for name,row in zip(EQ,m.tolist()):
        print(name,dict((k,str(v)) for k,v in zip(FIELDS,row) if v))
