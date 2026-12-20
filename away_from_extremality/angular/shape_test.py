"""Reconstruct the correlated real-tide family directly from the released radial solver.

Run python -B shape_test.py PATH_TO_CUBIC_LOVE_NUMBERS [markers.csv] [seeds.csv]. It requires SymPy.
The amplitudes A^2 B have been divided out. Deformation u is dimensionless,
a=Q/M is real and |a|<1, k=sqrt(1-a^2). The results below are divided by k^7.
The two tested octupoles span the subspace invariant under x and y reflections.
"""
from pathlib import Path
from math import prod,factorial
from collections import Counter
import sys, csv
import sympy as sp

def main(repo):
    sys.dont_write_bytecode=True
    sys.path.insert(0,str(repo/'away_from_extremality'/'route_a'))
    import response as r
    import direct_fields as f
    from verify_coefficients import full_sources
    x,y,z=r.x,r.y,r.z
    u,a=sp.symbols('u a',real=True)
    o0=(5*z**3-3*z*r.r2)/2
    o2=z*(x**2-y**2)
    seed_rows=[]
    def radial(value):
        q=(3*z**2-r.r2+value*(x**2-y**2))/2
        o=o0+sp.Rational(5,4)*value*o2
        result=sp.zeros(2,1)
        for kinds in ('GGG','EEG','GEE','GGE','GEG','EEE'):
            eq=full_sources('QQO',[q,q,o],custom=[(1,0) if j=='G' else (0,1) for j in kinds])
            den=prod(factorial(v) for v in Counter(zip(kinds,[q,q,o])).values())
            for i,H in enumerate([o0,o2]):
                log=f.solve_strong(eq,3,H)
                G,E=[sp.cancel(log[j]*r.legendre_ratio(3,j)/den) for j in 'GE']
                seed_rows.append((value,kinds,i*2,G,E))
                result[i]+=(-a)**kinds.count('E')*(G+a*E)
        return list(result.applyfunc(sp.factor))
    data={t:radial(t) for t in (0,1,-1,2,sp.Rational(1,3))}
    # Further points are fresh field solves, not evaluations of either fitted or bracket formulas.
    coords=[sp.Rational(1,500),sp.Rational(1,150),sp.Rational(1,50),sp.Rational(1,15),sp.Rational(1,5),sp.Rational(2,3)]
    rows=['deformation,m0_octupole_over_k7,m2_octupole_over_k7,P_z0,P_z003,P_z020']
    more={t:radial(t) for t in coords}
    for t,(b0,b2) in more.items():
        ps=sp.factor(b0/7+t*b2/21)
        points=[sp.N((ps.subs(a,charge)*(1-charge**2)**sp.Rational(7,2)),21) for charge in (sp.Integer(0),sp.Rational(3,100),sp.Rational(1,5))]
        rows.append(','.join(map(str,[t,b0,b2]+points)))
    f.set_polarized(False)
    # D3 is cubic in u by multilinearity in two quadrupoles and one octupole.
    # Recover its polynomial first. The final test is outside the interpolation set.
    fits=[sp.factor(sp.interpolate([(v,data[v][j]) for v in (0,1,-1,2)],u)) for j in range(2)]
    for j in range(2):
        assert sp.cancel(fits[j].subs(u,sp.Rational(1,3))-data[sp.Rational(1,3)][j])==0
    print('Full-field projections of D3/k^7 on P3 and z(x^2-y^2)',fits,flush=True)
    # The two real basis harmonics have norms squared 1/7 and 4/105.
    proj=sp.factor(fits[0]/7+u*fits[1]/21)
    a2=16*a**2*(4+a**2)/11025
    a4=8*(2744+1541*a**2+170*a**4)/1091475
    assert sp.cancel(fits[0]-sp.Rational(6,5)*a2*u**2)==0
    assert sp.cancel(fits[1]-9*a2*u-sp.Rational(5,3)*a4*u**3)==0
    assert sp.cancel(proj-sp.Rational(3,5)*a2*u**2-sp.Rational(5,63)*a4*u**4)==0
    assert sp.cancel(proj.subs(a,0)-sp.Rational(64,40095)*u**4)==0
    for t,pair in more.items():
        assert all(sp.cancel(fits[j].subs(u,t)-pair[j])==0 for j in range(2))
    (Path(sys.argv[2]) if len(sys.argv)>2 else Path.cwd()/'shape_samples.csv').write_text('\n'.join(rows)+'\n',encoding='ascii',newline='\n')

    if len(sys.argv) > 3:
        with Path(sys.argv[3]).open('w', newline='', encoding='ascii') as output:
            table = csv.writer(output, lineterminator='\n')
            table.writerow(('epsilon','input_modes','m','G_seed','E_seed'))
            table.writerows(seed_rows)
    print('P/k^7 =',proj)
    print('P at Q=0 =',sp.factor(proj.subs(a,0)))
    print('PASS. 132 exact radial projections. Includes seven independent checks off the interpolation set.')
if __name__=='__main__':main(Path(sys.argv[1]).resolve(strict=True))
