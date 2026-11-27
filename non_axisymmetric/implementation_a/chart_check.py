"""Independent 4D substitution in a stereographic coordinate chart.

No covariant angular ladders, reference-connection curvature or indicial solve
from gnc.py are used. Rotate the data by the finite spin-j matrix and take
its ordinary bivariate Taylor jet. Metric inversion is ordinary elimination.
"""
import gzip
import json
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import perf_counter
from math import comb
from sphere import Poly, Series, ZERO, ONE, MASK, BITS, labels, ident, factors, variables

ROOT = Path(__file__).resolve().parent
I = range(4)
XY = ((0,0),(1,0),(0,1),(2,0),(1,1),(0,2))
W = (1,-1,0,0)
BI = list(combinations(I,2))


def readjet(tag='exact'):
    with gzip.open(ROOT/f'{tag}_jet.json.gz','rt') as f:
        data = json.load(f)
    n = data['radial_order']
    variables(n)
    assert all(tuple(row)==labels[i] for i,row in enumerate(data['labels']) if i and i<len(labels))
    return [[Poly({int(k,16):v for k,v in d.items()},den) for den,d in levels] for levels in data['jet']]


@lru_cache(None)
def monomial_taylor(k):
    """(u+x v)^(j-m) (v-y u)^(j+m)/(1+xy)^j in each spin-j factor.

    Keep only coordinate degree <=2. Coefficients at x=y=0 are still full
    polynomials in independent data. No harmonic collocation or sampling.
    """
    first, second = [], []
    for idx,e in factors(k):
        if not idx:
            continue
        w,j,m = labels[idx]
        unit = 1 << (BITS*idx)
        def shift(d):
            return ident[w,j,m+d]-unit
        attr = {}
        for i,h in ((1,0),(0,1),(2,0),(0,2),(1,1)):
            a = comb(j-m,i)*comb(j+m,h)*(-1)**h
            if (i,h)==(1,1):
                a -= j
            if a:
                attr[i,h] = (shift(i-h),a)
        first.extend([[(i,h,d,c) for (i,h),(d,c) in attr.items() if i+h==1]]*e)
        second.extend([[(i,h,d,c) for (i,h),(d,c) in attr.items() if i+h==2]]*e)
    out = {xy:{} for xy in XY[1:]}
    def add(xy,num,v):
        row = out[xy]
        row[num] = row.get(num,0)+v
    for idx,row in enumerate(first):
        for i,h,d,c in row+second[idx]:
            add((i,h),k+d,c)
        for i,h,d,c in row:
            for later in first[idx+1:]:
                for ii,hh,dd,cc in later:
                    add((i+ii,h+hh),k+d+dd,c*cc)
    return out


def taylor(p,xy):
    if xy==(0,0):
        return p
    d = {}
    for k,v in p.d.items():
        for h,c in monomial_taylor(k)[xy].items():
            d[h] = d.get(h,0)+c*v
    return Poly(d,p.den)


def chart_field(coeffs, legs):
    # e_+=(1+xy) d/dx, e_-=(1+xy) d/dy. Each angular covariant
    # coordinate index supplies one factor (1+xy)^(-1).
    D = {xy:Series([taylor(p,xy) for p in coeffs]) for xy in XY}
    D[1,1] -= legs*D[0,0]
    return D


def jet_mul(a,b):
    return {(i,j):sum(a[k,h]*b[i-k,j-h] for k in range(i+1) for h in range(j+1)) for i,j in XY}


def jet_inverse(a):
    b = {(0,0):a[0,0].inv()}
    for i,j in XY[1:]:
        b[i,j] = -b[0,0]*sum(a[k,h]*b[i-k,j-h]
                              for k in range(i+1) for h in range(j+1) if k+h)
    return b


def inverse_matrix(g):
    z,one = Series.num(0),Series.num(1)
    aug = [list(row)+[one if i==j else z for j in I] for i,row in enumerate(g)]
    for j in I:
        p = next(i for i in range(j,4) if aug[i][j].c[0])
        aug[p],aug[j] = aug[j],aug[p]
        iv = aug[j][j].inv()
        aug[j] = [x*iv for x in aug[j]]
        for i in I:
            if i!=j:
                v = aug[i][j]
                aug[i] = [x-v*y for x,y in zip(aug[i],aug[j])]
    return [row[4:] for row in aug]


def coordinate_residual(jet, scalar_rows_only=False):
    """Return all ten Ricci-Maxwell and four covariant Maxwell residuals.

    Also return the closedness of the static time one-form and Maxwell
    Bianchi identity, and the physical scalar F_mn F^mn.
    """
    Series.N = len(jet[0])-1
    b,phi,px,py,hxy,hxx,hyy = [chart_field(p,k) for p,k in zip(jet,(0,0,1,1,2,2,2))]
    z,one = Series.num(0),Series.num(1)
    zero = {xy:z for xy in XY}
    unit = dict(zero)
    unit[0,0]=one
    g = [[zero for i in I] for j in I]
    B = jet_inverse(b)
    g[0][0]={xy:-s for xy,s in B.items()}
    g[0][1]=g[1][0]=unit
    g[0][2]=g[2][0]=jet_mul(B,px)
    g[0][3]=g[3][0]=jet_mul(B,py)
    g[2][2],g[3][3],g[2][3],g[3][2] = hxx,hyy,hxy,hxy
    gi = inverse_matrix([[x[0,0] for x in row] for row in g])

    def partial(f,w,*dirs):
        if 0 in dirs:
            return z
        i,j=dirs.count(2),dirs.count(3)
        v=f[i,j]
        if max(i,j)==2:
            v=2*v
        for k in range(dirs.count(1)):
            v=v.rad(w-k)
        return v
    @lru_cache(None)
    def metric(i,j,*dirs):
        return partial(g[i][j],W[i]+W[j],*dirs)
    @lru_cache(None)
    def low(i,j,k):
        return (metric(i,k,j)+metric(i,j,k)-metric(j,k,i)).half()
    @lru_cache(None)
    def gam(i,j,k):
        return sum(gi[i][a]*low(a,j,k) for a in I)
    @lru_cache(None)
    def riem(a,b,c,d):
        # R_abcd from second ordinary coordinate derivatives and Christoffel squares.
        linear=(metric(a,d,b,c)+metric(b,c,a,d)-metric(b,d,a,c)-metric(a,c,b,d)).half()
        return linear+sum(low(k,b,c)*gam(k,a,d)-low(k,b,d)*gam(k,a,c) for k in I)
    def curvature(a,b,c,d):
        if a==b or c==d:
            return z
        sign = (-1 if a>b else 1)*(-1 if c>d else 1)
        ab,cd=sorted((tuple(sorted((a,b))),tuple(sorted((c,d)))))
        return sign*riem(*ab,*cd)
    # Signed dt components and their first derivatives. Phi carries one radial power.
    tau = [unit,b,px,py]
    def T(i,*dirs):
        return (1 if i==0 else -1)*partial(tau[i],W[i]-1,*dirs)
    def V(i,*dirs):
        return partial(phi,1,i,*dirs)
    @lru_cache(None)
    def F(i,j):
        return V(i)*T(j)-V(j)*T(i)
    @lru_cache(None)
    def dF(i,j,k):
        return V(i,k)*T(j)+V(i)*T(j,k)-V(j,k)*T(i)-V(j)*T(i,k)

    # Middle indices in the stress tensor are raised directly with the inverse metric.
    H = [[sum(gi[a][k]*F(i,k) for k in I) for a in I] for i in I]
    Fsq = -sum(H[i][a]*H[a][i] for i in I for a in I)
    answer={}
    pairs=[(1,1),(0,1)] if scalar_rows_only else [(b,d) for b in I for d in range(b,4)]
    for b,d in pairs:
        ric=sum(gi[a][c]*curvature(a,b,c,d) for a in I for c in I)
        answer[f'E{b}{d}']=ric-2*sum(F(d,k)*H[b][k] for k in I)+(metric(b,d)*Fsq).half()
    for b in ([1] if scalar_rows_only else I):
        answer[f'M{b}']=sum(gi[i][k]*(dF(k,b,i)-sum(gam(p,i,k)*F(p,b)+gam(p,i,b)*F(k,p)
                                               for p in I)) for i in I for k in I)
    if not scalar_rows_only:
        for i,j in combinations(I,2):
            answer[f'dt{i}{j}']=T(j,i)-T(i,j)
        for i,j,k in combinations(I,3):
            answer[f'dF{i}{j}{k}']=dF(j,k,i)+dF(k,i,j)+dF(i,j,k)
    return answer,Fsq


def witness(p):  # RN monopole, real triaxial quadrupole and zonal octupole
    from fractions import Fraction
    from math import prod
    value={(1,0,0):-1,(1,2,2):1,(1,2,-2):1,(2,3,0):1}
    return Fraction(sum(v*prod(value.get(labels[i],0)**e for i,e in factors(k) if i)
                        for k,v in p.d.items()),p.den)


def verify(tag='exact'):
    start=perf_counter()
    jet=readjet(tag)
    residual,fsq=coordinate_residual(jet)
    counts={name:sum(len(v.d) for v in s.c) for name,s in residual.items()}
    assert not any(counts.values()), counts
    # Control: deleting the first logarithms leaves an uncancellable residual
    # for the same ordinary jet. The adjugate test checks its cokernel independently.
    pure4=[[p for p in row[:4]]+[row[4].logpart(0)] for row in jet]
    missing,_=coordinate_residual(pure4,True)
    control={k:str(witness(v.c[4])) for k,v in missing.items()}
    invariant=witness(fsq.c[4].logpart(1))
    assert invariant and any(x!='0' for x in control.values())
    out=dict(through=len(jet[0])-1,residual_monomials=counts,
             deleting_level_4_logs_at_witness=control,F_squared_level_4_log_at_witness=str(invariant),
             seconds=round(perf_counter()-start,3))
    (ROOT/f'{tag}_coordinate_check.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2),flush=True)


if __name__=='__main__':
    verify()
