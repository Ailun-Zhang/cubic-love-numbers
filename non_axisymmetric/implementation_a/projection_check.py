"""Recover every resonant log from *lower* GNC jets by scalar elimination.

Put H=L(L+1), D=div(P), h=gamma_+-, z=n+d/dlog(r). In a polar
harmonic the linear rows (E_rr,E_vr,Maxwell_r,div(static)) have
columns (b,a,h,D) given by the matrix in scalar_pencil(). Its adjugate
eliminates b,h,D. For n>1 the common z(z-1)/4 is invertible. The
determinant has a simple physical zero; hence the scalar a has exactly
one integration constant, its unlogged amplitude.
"""
import json
from math import factorial
from time import perf_counter
import sympy as sp
from chart_check import ROOT, readjet, coordinate_residual, taylor
from sphere import Poly, ZERO, MASK, factors, labels, ident

z,H = sp.symbols('z H')
ROWS = ('E11','E01','M1')


def scalar_pencil():
    A=sp.Matrix([[0,0,-z*(z-1)/2,0],
                 [(z+1)*(z+2)/2,2*(z+1),-z/2,(z+1)/2],
                 [0,H-z*(z+1),-z/2,1],
                 [H,0,0,z-1]])
    common=z*(z-1)/4
    det=sp.factor(A.det()/common)
    row=[sp.factor(e/common) for e in A.adjugate()[1,:]]
    assert (sp.Matrix([row])*A-sp.Matrix([[0,det,0,0]])).applyfunc(sp.simplify)==sp.zeros(1,4)
    return det,row


def projected(p,L,n):
    # For a scalar the ordinary coordinate derivative d_x d_y at the
    # pole is Delta. This is the Lagrange, rather than Newton, projector.
    ev=L*(L+1)
    for k in range(2*n+1):
        if k!=L:
            h=k*(k+1)
            p=(taylor(p,(1,1))+p.scale(h)).scale(1,h-ev)
    return p


def shifted_coeffs(expr,n):
    coeff=[sp.diff(expr,z,k).subs(z,n)/factorial(k) for k in range(sp.degree(expr,z)+1)]
    assert all(c.is_Integer for c in coeff)
    return list(map(int,coeff))


def ode(coeff,p):
    total=ZERO
    for c in coeff:
        total+=p.scale(c)
        p=p.logdiff()
    return total


def decode(entry):
    return Poly({sum(ident[w,l,m]*e for w,l,m,e in mon):v for v,mon in entry['terms']},entry['denominator'])


def explain_source(src):
    def describe(p):
        return dict(denominator=p.den,terms=[[v,[[*labels[i],e] for i,e in factors(k) if i]]
                   for k,v in p.d.items() if all(labels[i][:2] in ((1,0),(1,2),(2,3)) for i,e in factors(k) if i)])
    return {name:describe(p) for name,p in zip(ROWS,src)}


def verify(tag='exact'):
    start=perf_counter()
    det,adj=scalar_pencil()
    data=readjet(tag)
    logs=json.loads((ROOT/f'{tag}_logs.json').read_text())
    checked=[]
    for n in range(2,len(data[0])):
        step=perf_counter()
        # All weight-n fields, including all weight-n logs, are absent here.
        lower=[row[:n]+[ZERO] for row in data]
        coord,_=coordinate_residual(lower,scalar_rows_only=True)
        src=[coord[k].c[n] for k in ROWS]
        if n==4:
            (ROOT/'witness_source.json').write_text(json.dumps(explain_source(src),separators=(',',':')))
        report=[]
        for L in (n-1,n+1):
            h=L*(L+1)
            op=shifted_coeffs(det.subs(H,h),n)
            assert op[0]==0 and op[1]
            # The fourth (staticity) equation is exactly linear.
            rhs=-sum((ode(shifted_coeffs(e.subs(H,h),n),s) for e,s in zip(adj,src)),ZERO)
            rhs=projected(rhs,L,n)
            remainder=rhs
            reconstructed=ZERO
            highest=max((k & MASK for k in rhs.d), default=0)
            for p in range(highest,-1,-1):
                term=remainder.logpart(p).scale(1,(p+1)*op[1]).withlog(p+1)
                reconstructed+=term
                remainder-=ode(op,term)
            assert not remainder
            saved=logs[str(n)][str(L)]
            assert all(str(k & MASK) in saved for k in reconstructed.d)
            for power, comps in saved.items():
                base=reconstructed.logpart(int(power))
                modes={0:base}
                for sign,xy in ((1,(1,0)),(-1,(0,1))):
                    for m in range(1,L+1):
                        modes[sign*m]=taylor(modes[sign*(m-1)],xy).scale(1,sign*(L-m+1))
                for m,p in modes.items():
                    assert not(p-decode(comps[str(m)])), (n,L,power,m)
            report.append(dict(ell=L,indicial_slope=op[1],checked_component_polynomials=(2*L+1)*len(saved),
                               recovered_nonzero_terms_m0=len(reconstructed.d)))
        checked.append(dict(n=n,checks=report,seconds=round(perf_counter()-step,3)))
        print(checked[-1],flush=True)
    out=dict(determinant=str(det),adjugate_row=list(map(str,adj)),levels=checked,
             seconds=round(perf_counter()-start,3))
    (ROOT/f'{tag}_projection_check.json').write_text(json.dumps(out,indent=2))


if __name__=='__main__':
    verify()
