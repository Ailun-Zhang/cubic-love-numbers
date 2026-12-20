"""Direct field-equation checks for the tilted sources and the two triangle conventions.
Run python -B signed_direct.py <cubic-love-numbers directory>.
All reads use original strong equations. No table of fitted angular vertices.
"""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/'away_from_extremality'/'route_a'))
from sympy import Rational as R
import response as a
import direct_fields as f
from verify_coefficients import full_sources
x,y,u,r=a.x,a.y,a.z,a.r2
q=(3*u*u-r)/2
p=(5*u**3-3*r*u)/2
h=u*(x*x-y*y)
x3=3*x*(5*u*u-r)/2
x5=15*x*(21*u**4-14*r*u*u+r*r)/8
ot=x*(x*x-3*y*y)
yt=ot*(r-9*u*u)
count=0
def solve(gq,go,ell,target,mass,charge,pairs):
    """Coefficient divided by K^(ell+4). K powers factored from all legs.
    In dimensionless examples, mass=1 and charge=z. In S149, Q=1.
    The two identical quadrupole labels require the 2! divisor.
    """
    global count
    seed=[(mass*g-charge*e,mass*e-charge*g) for g,e in pairs]
    equations=full_sources('QQO',(gq,gq,go),custom=[seed[0],seed[0],seed[1]])
    sol=f.solve_strong(equations,ell,target)
    count+=1
    return (mass*a.legendre_ratio(ell,'G')*sol['G']+
            charge*a.legendre_ratio(ell,'E')*sol['E'])/2
unit=[(1,0)]*2
for O,Y,expected in [(x3,x5,-R(1024,3185325)),(ot,yt,R(1792,1061775))]:
    assert solve(q,O,5,Y,1,0,unit)==expected
for s in (R(3,5),-R(3,5),R(4,5),-R(4,5),R(1),-R(1)):
    c=R(4,5) if abs(s)==R(3,5) else (R(3,5) if abs(s)==R(4,5) else R(0))
    v=c*u+s*x
    tilt=(5*v**3-3*v*r)/2
    res=solve(q,tilt,5,x5,1,0,unit)
    assert res==-R(1024,3185325)*s*(5*c*c-1)/4
    pr=solve(q,tilt,3,tilt,1,0,unit)*a.average(tilt*tilt)
    assert pr==R(64,3465)*(1-c**4)
print('Eq 15, S13-S14, End Matter 20-22. Exact unit modes, triangle and six signed orientations passed.')
for z in (R(0),R(3,100),R(1,5),-R(3,5)):
    c2=16*z*z*(4+z*z)/11025
    c4=8*(2744+1541*z*z+170*z**4)/1091475
    for e in (R(1,500),R(1,150),R(1,50),R(1,15),R(1,5),R(2,3),-R(1,5)):
        shapeq=q+(x*x-y*y)*e/2
        shapeo=p+h*R(5,4)*e
        y0=solve(shapeq,shapeo,3,p,1,z,unit)
        y2=solve(shapeq,shapeo,3,h,1,z,unit)
        assert y0==R(6,5)*c2*e**2
        assert y2==9*c2*e+R(5,3)*c4*e**3
        pairing=y0*a.average(p*p)+R(5,4)*e*y2*a.average(h*h)
        assert pairing==R(3,5)*c2*e**2+R(5,63)*c4*e**4
print('S15-S18. Both harmonic components and spherical pairing at 7 deformations and 4 charge ratios passed.')
tower=[(-R(1,2),R(1,2)),(-R(5,8),R(5,8))]
for m in (R(1),R(5,4),R(17,15)):
    # m=1 evaluates the polynomial after removing K^9, a one-sided limit.
    t=solve(q,ot,5,yt,m,1,tower)
    g=solve(q,ot,5,yt,m,1,unit)
    assert t==-2*(m+1)**3*(7*m+4)*R(19,44)/24255
    assert g==16*(5488*m**4+3207*m**2-544)/52026975
    if m==1:
        assert (t,g,t/g)==(-R(76,24255),R(4,11025)*R(76,11),-R(5,4))
    print('S149 at Q=1, M=',m,' selected, grav G2=G3=1, ratio=',t,g,t/g)
f.set_polarized(False)
print(count,'polarized field-equation projections passed.')
