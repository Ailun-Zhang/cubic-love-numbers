"""Compare the level 4 and 5 angular formulas against exact GNC source data.

All azimuths are retained. Restriction to diagonal Q is without loss of
generality by rotational covariance for real Q. A Legendre integral supplies
the projection, independently of the Cartesian projector in harmonic_checks.wl.
"""
from functools import lru_cache
from pathlib import Path
from math import factorial
import hashlib
import sys
import json
import sympy as sp

here = Path(__file__).resolve().parent
repo = here.parents[2]
source = Path(sys.argv[1]) if len(sys.argv)>1 else repo / 'non_axisymmetric' / 'implementation_a' / 'exact_logs.json'
raw=source.read_bytes()
logs=json.loads(raw)
print('sha256',hashlib.sha256(raw).hexdigest())
a,b,s,z=sp.symbols('a b s z')
rat=sp.Rational

@lru_cache(None)
def ff(j,m):
    """Phi_{j,m} stripped of (x+i sign(m)y)^|m|."""
    h=abs(m)
    return rat(factorial(j),factorial(j+h))*sp.diff(sp.legendre(j,z),z,h)

def integral(p):
    return sum(2*val/(k+1) for (k,),val in sp.Poly(p,z).terms() if k%2==0)

@lru_cache(None)
def proj(i,mi,j,mj,l):
    m=mi+mj
    if abs(m)>l or (i+j+l)%2 or not (abs(i-j)<=l<=i+j):
        return 0
    ref=ff(l,m)
    h=(abs(mi)+abs(mj)+abs(m))//2
    return sp.cancel(integral(ff(i,mi)*ff(j,mj)*ref*(1-z*z)**h)/
                     integral(ref*ref*(1-z*z)**abs(m)))

def combine(l,*parts):
    return {m:sp.expand(sum(coef*d.get(m,0) for coef,d in parts)) for m in range(-l,l+1)}

def multiply(i,F,j,G,l):
    out={m:0 for m in range(-l,l+1)}
    for mi,f in F.items():
        for mj,g in G.items():
            m=mi+mj
            if abs(m)<=l:
                out[m]+=f*g*proj(i,mi,j,mj,l)
    return {m:sp.expand(h) for m,h in out.items()}

def seed(n,j):
    return {m:sp.Symbol(f'A{n}_{j}_{m}') for m in range(-j,j+1)}

def expected(lev,l,m,values):
    # The archived dyad has D_- A_m=-(l+m)A_{m-1} (sphere.py).
    # Relative to the no-phase pair Phi_{j,+/-m} one branch carries (-1)^m.
    # A common reversal of the azimuthal orientation has no effect here.
    def phase(m0):
        return -1 if m0<0 and m0%2 else 1
    row=logs[str(lev)][str(l)]['1'][str(m)]
    return sp.expand(phase(m)*sum(v*sp.prod((phase(mm)*values.get((n,j,mm),0))**k for n,j,mm,k in mono)
                         for v,mono in row['terms'])/sp.Integer(row['denominator']))

def compare(lev,l,result,values):
    for m,p in result.items():
        resid=sp.expand(p-expected(lev,l,m,values))
        if resid!=0:
            raise AssertionError((lev,l,m,resid))
    print(f'level {lev}, lambda_{l}, {len(result)} components, all residuals zero')

Q={0:a,-2:b,2:b}
H2=multiply(2,Q,2,Q,2)
H4=multiply(2,Q,2,Q,4)
B=combine(2,(rat(7,4),H2))
mu=[(-a+b)/2,(-a-b)/2,a]
I2=sum(x**2 for x in mu)
I3=sum(x**3 for x in mu)
D,O=seed(2,1),seed(2,3)
X,Y=seed(3,2),seed(3,4)
Z3,Z5=seed(4,3),seed(4,5)

def hh(input_j,input_dict,l,alpha,beta):
    return combine(l,(alpha,multiply(input_j,input_dict,2,H2,l)),
                   (beta,multiply(input_j,input_dict,4,H4,l)))

values={(1,0,0):s}
for n,j,F in [(1,2,Q),(2,1,D),(2,3,O),(3,2,X),(3,4,Y),(4,3,Z3),(4,5,Z5)]:
    for m,coef in F.items():
        values[(n,j,m)]=coef

L3=combine(3,(1,hh(1,D,3,-rat(20,21),rat(5,7))),(1,hh(3,O,3,rat(15,28),-rat(55,126))))
L5=hh(3,O,5,-rat(57,22),rat(1235,396))
compare(4,3,L3,values)
compare(4,5,L5,values)
values={k:v for k,v in values.items() if k[0]!=2}
J4=combine(4,(I2,H4),(-6,multiply(2,B,2,B,4)))
P4=combine(4,(I3,H4),(-I2,multiply(2,Q,2,B,4)))
P6=multiply(2,Q,4,J4,6)
L4=combine(4,(rat(4881344,8085825),P4),(rat(3808,7425)*s,J4),
           (1,hh(2,X,4,-rat(175,99),rat(35,18))),
           (1,hh(4,Y,4,rat(189,275),-rat(182,297))))
L6=combine(6,(rat(1071392,353925),P6),
           (1,hh(4,Y,6,-rat(15484,3575),rat(3871,715))))
compare(5,4,L4,values)
compare(5,6,L6,values)
print('PASS')
