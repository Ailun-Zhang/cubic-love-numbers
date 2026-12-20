"""One independent signed-tilt benchmark for the RN Letter.

Use Python 3 with SymPy. Run python -B tilt_test.py PATH_TO_CUBIC_LOVE_NUMBERS [seed_output.csv].
The external inputs are purely gravitational in the charged problem.
Each output is the term linear in the angle and proportional to A^2 B, M=1.
The angular basis is X_j = n1 P'_j(n3), with the ordinary polynomial derivative.
"""
import sys, json, hashlib, csv
from pathlib import Path
from math import prod, factorial
from collections import Counter
import sympy as sp

def test(repo):
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(repo/'away_from_extremality'/'route_a'))
    import response as r
    import direct_fields as f
    from verify_coefficients import full_sources
    x,y,z=r.x,r.y,r.z
    q=(3*z*z-r.r2)/2
    x3=x*(15*z*z-3*r.r2)/2
    x5=x*(315*z**4-210*z**2*r.r2+15*r.r2**2)/8
    axes=[q,q,x3]
    zeta=sp.Symbol('zeta',real=True)
    seed_rows=[]
    seed={3:sp.zeros(2,1),5:sp.zeros(2,1)}
    for kinds in ('GGG','EEG','GEE','GGE','GEG','EEE'):
        eq=full_sources('QQO',axes,custom=[(1,0) if c=='G' else (0,1) for c in kinds])
        den=prod(factorial(c) for c in Counter(zip(kinds,axes)).values())
        for ell,probe in [(3,x3),(5,x5)]:
            logs=f.solve_strong(eq,ell,probe)
            pair=sp.Matrix([sp.cancel(logs[c]*r.legendre_ratio(ell,c)/den) for c in 'GE'])
            seed_rows.append((kinds,ell,*pair))
            seed[ell]+=pair*(-zeta)**kinds.count('E')
            print('input',kinds,'target',ell,'seed',list(pair),flush=True)
    f.set_polarized(False)
    d={l:sp.factor(vec[0]+zeta*vec[1]) for l,vec in seed.items()}
    print('Lapse slopes divided by k^(l+4)',d)
    # Independent horizon calculation from the affine logarithm polynomial.
    raw=(repo/'non_axisymmetric'/'implementation_a'/'exact_logs.json').read_bytes()
    log_data=json.loads(raw)['4']['5']['1']
    print('Affine coefficients SHA256',hashlib.sha256(raw).hexdigest())
    # In the no-phase basis Phi_{j,+/-1}=(x+/-iy)P'_j(z)/(j+1).
    # X_3=2(Phi_{3,1}+Phi_{3,-1}), X_5=3(Phi_{5,1}+Phi_{5,-1}).
    # The archive uses an extra (-1)^m for negative azimuths.
    def phase(m):return (-1 if m<0 and m%2 else 1)
    def extract(m):
        row=log_data[str(m)]
        weights={(1,2,0):-1,(2,3,1):-sp.Rational(8,5),(2,3,-1):-sp.Rational(8,5)}
        return sp.cancel(phase(m)*sum(v*sp.prod((phase(t)*weights.get((n,j,t),0))**p for n,j,t,p in mono) for v,mono in row['terms'])/sp.Integer(row['denominator']))
    hms={m:extract(m) for m in range(-5,6)}
    assert hms[-1]==hms[1] and not any(hms[k] for k in hms if abs(k)!=1)
    h5=-20*hms[1]/3
    print('Horizon H5 slope',h5)
    a2=16*zeta**2*(4+zeta**2)/11025
    a4=8*(2744+1541*zeta**2+170*zeta**4)/1091475
    conversion=sp.Rational(4,11025)*(1-(2119*(1-zeta**2)+544*(1-zeta**2)**2)/8151)
    assert sp.cancel(d[3]-sp.Rational(72,35)*a2-sp.Rational(15,7)*a4)==0
    assert sp.cancel(d[5]-conversion*h5)==0
    assert d[5].subs(zeta,0)==-sp.Rational(1024,3185325)
    assert h5==-sp.Rational(304,231)

    if len(sys.argv) > 2:
        with Path(sys.argv[2]).open('w', newline='', encoding='ascii') as output:
            table = csv.writer(output, lineterminator='\n')
            table.writerow(('input_modes','ell','G_seed','E_seed'))
            table.writerows(seed_rows)
    print('PASS. 12 radial solves, two parity-related horizon projections and exact matching for all real |Q/M|<1.')
if __name__=='__main__':test(Path(sys.argv[1]).resolve(strict=True))
