"""Independent of the quartic vertex formula. Invoke the released direct
field-equation solver on extra polarized configurations (not a fresh
derivation of those equations). Use python -B strong_rows.py <repo>."""
from pathlib import Path
import sys
from math import prod,factorial
from collections import Counter
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'away_from_extremality'/'route_a'))
import sympy as s
import response as r
import direct_fields as f
from verify_coefficients import full_sources
x,y,z=r.x,r.y,r.z
q=(3*z*z-r.r2)/2
other=(3*x*x-r.r2)/2
tri=x*(x*x-3*y*y)
mode2=(x*x-y*y)*z
data=[]
def calc(group,harm,kinds,l,test):
    eq=full_sources(group,harm,custom=[(1,0) if w=='G' else (0,1) for w in kinds])
    vals=f.solve_strong(eq,l,test)
    div=prod(factorial(x) for x in Counter(zip(group,kinds,harm)).values())
    return [s.cancel(vals[w]*r.legendre_ratio(l,w)/div) for w in 'GE']

for qq,ee,n,e in [(q,q,0,0),
                   (q,other,s.Rational(136,735),-s.Rational(136,735)),
                   (x*x-y*y,2*x*y,-s.Rational(128,19845),s.Rational(128,19845))]:
    gn=calc('QQQ',[qq,ee,ee],'GEE',2,qq)
    el=calc('QQQ',[qq,qq,ee],'GGE',2,ee)
    assert gn==[n,0] and el==[0,e],(gn,el)
    print('degree 2 independent shapes',gn,el)
    data+=[gn,el]
for ee,exp in [(x*z,-s.Rational(128,2205)),(x*x-y*y,-s.Rational(544,2205))]:
    el=calc('QQQ',[q,q,ee],'GGE',2,ee)
    assert el==[0,exp]
    print('degree 2 axial background electric output',el)
    data.append(el)
u,v=s.symbols('x y')
for oc,test,l,ref in [(mode2,mode2,3,(128*(392+81*u*u+55*u*v)/363825,-64*(110*u+228*v+91*u*u*v)/363825)),
                       (tri,tri,3,(8*(2744+717*u*u-260*u*v)/121275,-16*(-130*u+672*v+85*u*u*v)/121275)),
                       (tri,tri*(r.r2-9*z*z),5,(9*16*(784-303*u*u+260*u*v)/66891825,9*64*(143*u-1020*v+136*u*u*v)/468242775))]:
    response=s.zeros(2,1)
    for kinds in ('GGG','EEG','GEE','GGE','GEG','EEE'):
        pair=calc('QQO',[q,q,oc],kinds,l,test)
        response+=s.Matrix(pair)*u**kinds[:2].count('E')*v**kinds[2].count('E')
        data.append(pair)
    assert list((response-s.Matrix(ref)).applyfunc(s.expand))==[0,0],response
    print('degree',l,'A_G, A_E',*(s.factor(vv) for vv in response))
o2=calc('QOO',[q,tri,tri],'GGG',2,q)
assert o2==[s.Rational(8,5)*s.Rational(448,2475),0]
data.append(o2)
print('reciprocal QOO -> 2',o2)
f.set_polarized(False)
print(len(data),'additional exact polarized equation solves passed, each checking two output kinds.')
