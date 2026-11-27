"""Axis restriction on the whole sphere, RN limit, and compact level-four formulas.

The azimuthal amplitudes are in a rational Wigner basis; for real input,
A[w,l,-m]=(-1)^m conjugate(A[w,l,m]). The physical free fields are the
degree l=n+-1 harmonic projections of the nonlogarithmic coefficient of
a=Phi/r, with their m=0 component equal to the value at the north pole.

All json entries in exact_logs have the hierarchy n,L,log-power,m. A
polynomial is terms / denominator, each term [v,[[w,l,m,power], ...]]
meaning v times the product of the listed free amplitudes to those powers.
The gzip file contains all seven fields, level and log power included.
The hexadecimal integers in that file encode one base-32 exponent digit
per variable in its labels array; digit zero holds the logarithm power.
"""
import json
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb
from time import perf_counter
import sympy as sp
from chart_check import ROOT, readjet
from projection_check import decode
from sphere import ZERO, labels, factors, seed, split_scalar


@lru_cache(None)
def zonal_factor(l,m):
    # Numerator of a rotated zonal input at tan(theta/2)=t, phi=0.
    return {i+k:comb(l-m,i)*comb(l+m,k)*(-1)**k
            for i in range(l-m+1) for k in range(l+m+1) if i-k==-m}


@lru_cache(None)
def zonal_product(js):
    if not js:
        return {0:1}
    prev=zonal_product(js[:-1])
    out=Counter()
    for i,a in prev.items():
        for j,b in zonal_factor(*js[-1]).items():
            out[i+j]+=a*b
    return out


def axis_check(poly):
    # At fixed species multidegree, every term has the same denominator
    # (1+t^2)^sum(l). Check its numerator identically in t and the zonal seeds.
    groups=defaultdict(Counter)
    for k,v in poly.d.items():
        terms=factors(k)
        if not terms or terms[0][0]!=0:
            continue
        p=terms[0][1]
        entries=[labels[i] for i,e in terms[1:] for _ in range(e)]
        species=tuple(sorted((w,l) for w,l,m in entries))
        group=groups[p,species]
        for j,c in zonal_product(tuple(sorted((l,m) for w,l,m in entries))).items():
            group[j]+=v*c
    assert all(not any(row.values()) for row in groups.values())
    return len(groups)


def compact_formula(logs):
    q2=split_scalar(seed(1,2)*seed(1,2),4)
    out={}
    for L in (3,5):
        goal=decode(logs['4'][str(L)]['1']['0'])
        base=[]
        for j in (1,3):
            for k in (0,2,4):
                p=split_scalar(q2[k]*seed(2,j),k+j).get(L,ZERO)
                if p:
                    base.append((j,k,p))
        keys=sorted(set(goal.d).union(*(p.d for j,k,p in base)))
        mat=sp.Matrix([[sp.Rational(p.d.get(i,0),p.den) for j,k,p in base] for i in keys])
        vec=sp.Matrix([sp.Rational(goal.d.get(i,0),goal.den) for i in keys])
        c,params=mat.gauss_jordan_solve(vec)
        assert params.rows==0 and mat*c==vec
        out[L]=[dict(input_l=j,quadrupole_squared_l=k,coefficient=str(v))
                for (j,k,p),v in zip(base,c) if v]
    return out


def rn_test(jet):
    for i,field in enumerate(jet):
        for n,p in enumerate(field):
            val=0
            for k,v in p.d.items():
                f=factors(k)
                if all(idx and labels[idx]==(1,0,0) for idx,e in f):
                    val+=v*(-1)**n
            target=((1,2,1)+(0,)*len(field))[n]
            expected=(target,(-1)**n,0,0,2*target,0,0)[i]
            assert val==p.den*expected,(i,n)


def run():
    start=perf_counter()
    jet=readjet()
    logs=json.loads((ROOT/'exact_logs.json').read_text())
    rows=json.loads((ROOT/'exact_summary.json').read_text())
    rn_test(jet)
    data=[]
    for r in rows:
        n=r['n']
        axis_groups=sum(axis_check(field[n]) for field in jet)
        counts={}
        for L,powers in logs[str(n)].items():
            for power,modes in powers.items():
                for m,polynomial in modes.items():
                    for num,mono in polynomial['terms']:
                        assert sum(e for w,l,h,e in mono)%2
                        assert sum(w*e for w,l,h,e in mono)==n
                        assert sum(h*e for w,l,h,e in mono)==int(m)
                counts[f'L{L}_log{power}']=sum(len(v['terms']) for v in modes.values())
        data.append(dict(n=n,axis_log_numerators_checked=axis_groups,
                         nonzero_magnetic_monomial_coefficients=counts))
    result=dict(full_axis_log_numerators_zero=True,exact_RN_substitution=True,
                levels=data,level4_recoupling=compact_formula(logs),
                seconds=round(perf_counter()-start,3))
    (ROOT/'exact_audit.json').write_text(json.dumps(result,indent=2))
    print(json.dumps(result['level4_recoupling']),result['seconds'])


if __name__=='__main__':
    run()
