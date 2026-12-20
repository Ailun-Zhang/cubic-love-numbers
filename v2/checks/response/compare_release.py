"""Read-only cross-check against the original ad7c345 cubic-love-numbers repo.
Pass the local release directory as the only argument. Run with Python -B.
This is a test of extracted conventions using the original VERTEX. The
independent variational derivation and analytic angular tests are in *.wl.
"""
from pathlib import Path
from itertools import product
import sys
sys.dont_write_bytecode = True
repo = Path(sys.argv[1]).resolve()
sys.path.insert(0,str(repo/'away_from_extremality'/'route_a'))
import sympy as sp
import response as A

x,y,z=A.x,A.y,A.z
q0=A.project(3*x*x+5*y*y+2*x*z-7*y*z+x*y,2,2)
o0=A.project(3*x**3+2*y**3-z**3+2*x*y*z-7*x*x*y+3*y*y*z,3,3)
q1=A.project(x*x-7*y*z+3*y*y+5*x*y,2,2)
o1=A.project(5*x**3+7*z**3-3*y**3-3*x*y*z+2*x*x*y,3,3)
p1=A.project(3*x**5+2*x*y*y*z*z-5*y**4*x+3*x*y*z**3,5,5)
qz,oZ=(3*z*z-A.r2)/2,(5*z**3-3*z*A.r2)/2
ot=x*(x*x-3*y*y);h5=ot*(A.r2-9*z*z)
v=sp.Symbol('v',real=True)
c2=sp.Rational(16,11025)*v*v*(4+v*v)
c4=sp.Rational(8,1091475)*(2744+1541*v*v+170*v**4)
b2=sp.Rational(16,33075)*v*(2+13*v*v)
b4=sp.Rational(8,33075)*v*(116+19*v*v)
c5=sp.Rational(16,468242775)*(5488+3207*v*v-544*v**4)
b5=sp.Rational(16,36018675)*v*(692-65*v*v)

def chi(l,target,degree,first,second):
    # - Pi_l L_first Pi_degree L_first(second), projected on target
    u=A.project(A.bracket(first,second),4,degree)
    return -A.average(target*A.bracket(first,u))/A.average(target*target)

def raw(l,target,inp):
    out=[0,0]
    for h,s in enumerate('GE'):
        for kinds in product('GE',repeat=3):
            ne=kinds.count('E')
            if (ne+h)%2:
                continue
            src=tuple((a,k,b) for k,(a,b) in zip(kinds,inp))
            out[h]+=(-v)**ne*sp.Rational(A.seed_kernel((l,s,target),src))/2
    return (sp.expand(out[0]+v*out[1]),sp.expand(v*out[0]+out[1]))

def compare(l,targ,qu,oc):
    if l==2:
        # one quadrupole and two octupoles
        ref=raw(l,targ,[(3,oc),(3,oc),(2,qu)])[0]
        calc=sp.Rational(7,5)*(c2*chi(2,targ,2,oc,qu)+c4*chi(2,targ,4,oc,qu))
        assert sp.cancel(ref-calc)==0,(l,ref,calc)
        return 1
    ref=raw(l,targ,[(2,qu),(2,qu),(3,oc)])
    j2,j4=(chi(l,targ,j,qu,oc) for j in (2,4))
    if l==3:
        calc=(c2*j2+c4*j4,b2*j2+b4*j4)
    if l==5:
        assert j2==0
        calc=(-c5*j4,-b5*j4)
    assert all(sp.cancel(a-b)==0 for a,b in zip(ref,calc)),(l,ref,calc)
    return 2

total=0
for qu,oc in [(q0,o0),(q1,o1),(qz,ot),(qz,oZ)]:
    for l,targ in [(2,q0),(2,q1),(3,o0),(3,o1),(5,p1),(5,h5)]:
        total+=compare(l,targ,qu,oc)
print(total,'exact tests against the released seed kernel for symbolic signed charge ratio passed.')
print('Includes nonaligned rational tensors, reciprocal degree two, both sectors at degrees three and five, triangle and coaxial control.')
# All charge, independent gravity and electric quadrupoles. The k^5 M^4
# common cubic prefactor leaves (1-v^2)^2 in both output coefficients.
def independent_quadrupoles(qu,el,targ):
    fields=[('G',qu,1),('E',qu,-v),('G',el,-v),('E',el,1)]
    seed=[0,0]
    for h,s in enumerate('GE'):
        for modes in product(fields,repeat=3):
            if (sum(k=='E' for k,_,_ in modes)+h)%2:
                continue
            src=tuple((2,k,f) for k,f,_ in modes)
            seed[h]+=sp.prod(a for _,_,a in modes)*sp.Rational(A.seed_kernel((2,s,targ),src))/6
    ref=(seed[0]+v*seed[1],v*seed[0]+seed[1])
    h=A.bracket(qu,el)
    ans=[]
    for f in (el,qu):
        vec=sum(w*A.average(targ*A.bracket(f,A.project(h,3,J))) for w,J in [(-64,1),(136,3)])
        ans.append((1-v*v)**2*vec/(2835*A.average(targ*targ)))
    assert all(sp.cancel(a-b)==0 for a,b in zip(ref,ans)),(ref,ans)

for qu,el in [(q0,q1),(qz,(3*x*x-A.r2)/2),(x*x-y*y,2*x*y)]:
    for targ in (qu,el,q0):
        independent_quadrupoles(qu,el,targ)
print('18 further quadrupole readings confirm both signs, the k^9 factor and signed-charge boost for independent angular shapes.')
# Triangle has an independent cubic octupole response in addition to the mixed term.
d=sp.Rational(A.seed_kernel((3,'G',ot),((3,'G',ot),)*3))/6
assert d==sp.Rational(-256,17875),d
print('Triangle G3^3 pure-gravity octupole coefficient at M=1, Q=0:',d)
