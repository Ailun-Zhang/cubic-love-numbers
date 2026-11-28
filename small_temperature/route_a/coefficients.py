"""Exact recoupling onto one pair of harmonics. No radial solve is needed
when using the resulting table. The random generator only selects basis
vectors for an exact finite-dimensional change of basis.
"""
from pathlib import Path
from functools import cache
from itertools import product
from math import factorial, prod
from random import Random
import json
import sympy as sp
import response as a

degrees={'D':1,'Q':2,'O':3,'A':2,'B':3}
groups=['QQD','QQO','DDD','DDO','OOD','OOO','QAD','QAO','QQB']
R=sp.Rational


@cache
def real_basis(l):
    z=sp.Symbol('z')
    rs=[]
    for m in range(l+1):
        d=sp.Poly(sp.diff(sp.legendre(l,z),z,m),z)
        h=sum((c*a.z**j*a.r2**((l-m-j)//2) for (j,),c in d.terms()),a.A.zero)
        for s in range(1+(m>0)):
            f=sum(((-1)**((j-s)//2)*sp.binomial(m,j)*a.x**(m-j)*a.y**j
                   for j in range(s,m+1,2)),a.A.zero)
            rs.append(h*f)
    return tuple(rs)


def basis_row(ls,harm,same):
    l,i,j,m=ls
    H,f,g,h=harm
    js=range(max(abs(i-j),abs(l-m)),min(i+j,l+m)+1)
    vals={}
    for J in js:
        if (i+j-J)%2:
            if same:
                continue
            first=a.project(a.bracket(f,g),i+j-1,J)
            second=a.bracket(H,h)
        else:
            first=a.project(f*g,i+j,J)
            second=H*h
        vals[J]=a.average(first*second)/a.average(H*H)
    return vals


@cache
def frame(ls,same):
    rng=Random(19427)
    samples=[]; rows=[]
    bases=[real_basis(l) for l in ls]
    while True:
        sample=tuple(rng.choice(b) for b in bases)
        if sample in samples:
            continue
        vals=basis_row(ls,sample,same)
        row=list(vals.values())
        if not any(row):
            continue
        if len(rows)==len(row):
            # independent data rows are retained for post-fit checks
            samples.append(sample); rows.append(row)
            continue
        if len(rows)>len(row):
            samples.append(sample); rows.append(row)
            break
        if sp.Matrix(rows+[row]).rank()>len(rows):
            samples.append(sample); rows.append(row)
    return tuple(vals),samples,sp.Matrix(rows)


def physical(l,group,harm):
    # w is k^2. Only the linear term in w can contribute at this accuracy.
    s=sum(degrees[g] for g in group)
    p=l+s-3+2*group.count('D')+2*sum(c in 'AB' for c in group)+2*(l==1)
    ans=[sp.S.Zero]*4     # (N7,E7,N9,E9)
    if p>9 or s<l:
        return ans
    den=prod(factorial(group.count(g)) for g in set(group))
    pair={'D':{'E':(1,-R(1,2))},'Q':{'G':(-1,-R(1,4)),'E':(1,R(1,4))},
          'O':{'G':(-R(5,4),-R(5,16)),'E':(R(5,4),R(5,16))},
          'A':{'G':(R(1,2),-R(1,8)),'E':(R(1,2),-R(1,8))}}
    pair['B']=pair['A']
    for types in product(*[pair[g] for g in group]):
        weights=[pair[g][kind] for g,kind in zip(group,types)]
        c0=sp.prod(z[0] for z in weights)
        c1=sum(v[1]*sp.prod(w[0] for j,w in enumerate(weights) if j!=i) for i,v in enumerate(weights))
        inputs=tuple((degrees[g],typ,h) for g,typ,h in zip(group,types,harm[1:]))
        for test in ('E',) if l==1 else ('G','E'):
            if (types.count('E')+(test=='E'))%2:
                continue
            v=a.seed_kernel((l,test,harm[0]),inputs)/den
            out=((0,0),(1,-R(1,2))) if l==1 else (
                (1,R(1,2) if test=='G' else 0),(1,R(1,2) if test=='E' else 0))
            for j,(f0,f1) in enumerate(out):
                ans[p-7+j]+=v*c0*f0
                if p==7:
                    ans[2+j]+=v*(c1*f0+c0*f1)
    return ans


def make_table():
    table={}
    for l in (1,3,5):
        for group in groups:
            ls=(l,*(degrees[g] for g in group))
            top=sum(ls[1:])
            p=l+top-3+2*group.count('D')+2*sum(c in 'AB' for c in group)+2*(l==1)
            if top<l or p>9:
                continue
            js,samples,mat=frame(ls,group[0]==group[1])
            desired=sp.Matrix([physical(l,group,sample) for sample in samples])
            coeff=mat[:len(js),:].inv()*desired[:len(js),:]
            assert mat*coeff==desired
            for i,J in enumerate(js):
                row=list(coeff.row(i))
                if any(row):
                    table[l,group,J]=row
    return table


if __name__=='__main__':
    table=make_table()
    for (l,s,j),row in table.items():
        print(l,s,j,*row,sep='\t')
    with open(Path(__file__).resolve().parent / 'angular_coefficients.json','w',encoding='utf-8') as f:
        json.dump([dict(l=l,inputs=s,j=j,N7=str(v[0]),Phi7=str(v[1]),N9=str(v[2]),Phi9=str(v[3]))
                   for (l,s,j),v in table.items()],f,indent=2)
