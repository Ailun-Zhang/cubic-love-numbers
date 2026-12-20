"""Check the polynomial level-five obstruction from the archived exact GNC data.

The monopole is arbitrary. All level-three and level-four amplitudes are
independent, including positive and negative m. No generic rank hypothesis is used.
"""
from pathlib import Path
import json
import hashlib
import sys
import sympy as sp

here = Path(__file__).resolve().parent
repo = here.parents[2]
source = Path(sys.argv[1]) if len(sys.argv) > 1 else repo / 'non_axisymmetric' / 'implementation_a' / 'exact_logs.json'
raw = source.read_bytes()
logs = json.loads(raw)
print('sha256', hashlib.sha256(raw).hexdigest())
a,b,s = sp.symbols('a b s')
data = {(1,2,0):a, (1,2,2):b, (1,2,-2):b, (1,0,0):s}
for n in (3,4):
    for j in (n-1,n+1):
        for m in range(-j,j+1):
            data[(n,j,m)] = sp.Symbol(f'A{n}_{j}_{m}')

def poly(lev,j,m):
    record=logs[str(lev)][str(j)]['1'][str(m)]
    return sp.expand(sum(val * sp.prod(data.get((wt,l,mm),0)**e for wt,l,mm,e in mono)
                      for val,mono in record['terms'])/sp.Integer(record['denominator']))

def block(j):
    return (poly(5,j,0), sp.expand((poly(5,j,2)+poly(5,j,-2))/2))

f0,f2 = block(4)
g0,g2 = block(6)
witness = sp.factor(474*a*f0 - 158*b*f2 + 221*a*g0 - 65*b*g2)
mu = [(-a+b)/2,(-a-b)/2,a]
disc = sp.factor(sp.prod((u-v)**2 for u,v in [(mu[0],mu[1]),(mu[1],mu[2]),(mu[2],mu[0])]))
assert sp.expand(witness-sp.Rational(25600,18711)*disc)==0
assert sp.expand(f0.coeff(s) - sp.Rational(2073456,56600775)*b**2*(9*a**2-b**2)) == 0
assert not any(p.has(s) for p in [g0,g2])
print('independent arbitrary higher inputs',len(data)-4)
print('monopole coefficient of F0',sp.factor(f0.coeff(s)))
print('witness',witness)
print('eigenvalue discriminant',disc)
print('ratio',sp.cancel(witness/disc))
print('PASS')
