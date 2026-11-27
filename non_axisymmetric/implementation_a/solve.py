"""Run: python -B solve.py 8. All amplitudes are independent indeterminates over Q.

At each n insert the lower jet into the equations. On an angular multiplet
L, apply the indicial pencil M(n+d/dlog r). Solve from the largest logarithm
power down using the extra column M'(n)K for the normalized kernel K.
The free coefficient is the projected ordinary coefficient of a=Phi/r.
An n-th level monomial has sum of input angular momenta <=2n, so the
finite decomposition covers every possible source including all descendants.
See audit.py for the serialized data format and the rational Wigner basis.
"""
import argparse
import gzip
import json
from pathlib import Path
from time import perf_counter
from gnc import BACKGROUND, EQ, EQSPIN, FIELDS, SPINS, equations
from indicial import block
from channels import channels
from sphere import (Series, Poly, ZERO, MASK, const, variables, seed, labels, factors,
                    spin_factor, spin_to_zero, from_zero, split_scalar)

ROOT = Path(__file__).resolve().parent


def act(matrix, values):
    return [sum((v.scale(int(c.p),int(c.q)) for c,v in zip(row,values) if c and v),ZERO)
            for row in matrix.tolist()]


def pack(p):
    return [p.den, {format(k,'x'):v for k,v in sorted(p.d.items())}]


def unpack(entry):
    den,d = entry
    return Poly({int(k,16):v for k,v in d.items()},den)


def encode_component(p):
    terms = []
    for k,v in sorted(p.d.items()):
        mono = [[*labels[i],e] for i,e in factors(k) if i]
        terms.append([v,mono])
    return dict(denominator=p.den,terms=terms)


def static_check(n, solution):
    for field,spin in zip(solution,SPINS):
        for k in field.d:
            vs = [(labels[i],e) for i,e in factors(k) if i]
            assert sum(a[0]*e for a,e in vs)==n
            assert sum(a[2]*e for a,e in vs)==spin


def solve_level(n,sources):
    # Lift each row to spin zero, then project the actual polynomial onto total J.
    projected = [split_scalar(spin_to_zero(p,s),2*n) for p,s in zip(sources,EQSPIN)]
    result = [ZERO]*len(FIELDS)
    logpolys = {}
    diagnostics = {}
    for j in range(2*n+1):  # max sum of input spins at total weight n is 2n
        cols,rows,M,dm,d2,K,norm,piv,inverse = block(n,j)
        src = [projected[i].get(j,ZERO).scale(1,spin_factor(j,EQSPIN[i]))
               if i<len(EQ) else ZERO for i in rows]
        if not any(src) and K is None:
            continue
        pmax = max((k & MASK for f in src for k in f.d),default=0)
        # Polynomial in log r, L(n+d/dlog r); the free kernel at power
        # p+1 is determined by the ordinary (log r)^p equations.
        y = [[ZERO]*len(cols) for _ in range(pmax+3)]
        lambdas = {}
        for p in range(pmax,-1,-1):
            one = act(dm,y[p+1])
            two = act(d2,y[p+2])
            rhs = [-f.logpart(p)-u.scale(p+1)-v.scale((p+1)*(p+2))
                   for f,u,v in zip(src,one,two)]
            extended_rhs = rhs+[ZERO] if K is not None else rhs
            ans = act(inverse,[extended_rhs[i] for i in piv])
            y[p] = ans[:len(cols)]
            if K is not None:
                amp = ans[-1].scale(1,p+1)
                lambdas[p+1] = amp
                delta = act(K,[amp])
                y[p+1] = [u+v for u,v in zip(y[p+1],delta)]
            check = act(M,y[p])
            extra = act(dm,delta) if K is not None else [ZERO]*len(check)
            assert all(not(u+v.scale(p+1)-w) for u,v,w in zip(check,extra,rhs)), (n,j,p,'range')
        if K is not None:
            y[0] = [u+v for u,v in zip(y[0],act(K,[seed(n,j)]))]
            logpolys[j] = lambdas
            diagnostics[j] = dict(rank=M.rank(), columns=len(cols), log_rank_gain=1,
                                  normalized_field=FIELDS[cols[norm]],
                                  source_terms=sum(len(f.d) for f in src))
        for p,yp in enumerate(y):
            for i,v in zip(cols,yp):
                if v:
                    result[i] += from_zero(v,j,SPINS[i]).withlog(p)
    static_check(n,result)
    return result,logpolys,diagnostics


def run(limit, tag):
    start = perf_counter()
    variables(limit)
    jet = [[const(c)] for c in BACKGROUND]
    summary = []
    all_logs = {}
    for n in range(1,limit+1):
        step = perf_counter()
        Series.N = n
        src = equations([Series(v+[ZERO]) for v in jet])
        assert all(not p for s in src for p in s.c[:-1])
        level,logs,stats = solve_level(n,[s.c[n] for s in src])
        for v,u in zip(jet,level):
            v.append(u)
        cs = channels(n)
        all_logs[n] = {}
        axis_zero = True
        nonzero = []
        for j, powers in logs.items():
            all_logs[n][j] = {}
            for p,amp in powers.items():
                coeffs = {m:from_zero(amp,j,m) for m in range(-j,j+1)}
                axis_zero &= all(not any(all(labels[i][2]==0 for i,e in factors(k) if i)
                                          for k in f.d) for f in coeffs.values())
                if any(coeffs.values()):
                    nonzero.append([j,p])
                all_logs[n][j][p] = {m:encode_component(f) for m,f in coeffs.items()}
        row = dict(n=n, multiplets=[n-1,n+1], kernel_dimension=4*n+2,
                   channels=cs, copies=sum(c['multiplicity'] for c in cs),
                   type_target_pairs=len(cs), magnetic_candidates=sum(c['magnetic_candidates'] for c in cs),
                   zero_axis=axis_zero, nonzero_log_channels=nonzero,
                   resonant_blocks=stats, solution_terms=[len(p.d) for p in level],
                   seconds=round(perf_counter()-step,3))
        summary.append(row)
        print(f"n={n} dim={4*n+2} type-target={len(cs)} copies={row['copies']} "
              f"nonzero={nonzero} axis_zero={axis_zero} terms={row['solution_terms']} "
              f"seconds={row['seconds']}",flush=True)
        # Preserve each completed level if a higher calculation is interrupted.
        (ROOT/f'{tag}_summary.json').write_text(json.dumps(summary,indent=2))
        with gzip.open(ROOT/f'{tag}_jet.json.gz','wt',encoding='utf8') as f:
            json.dump(dict(fields=FIELDS,labels=labels,radial_order=n,
                           jet=[[pack(p) for p in v] for v in jet]),f,separators=(',',':'))
        (ROOT/f'{tag}_logs.json').write_text(json.dumps(all_logs,separators=(',',':')))
    final = equations([Series(v) for v in jet])
    assert all(not p for s in final for p in s.c), 'final unspecialized substitution'
    runtime = dict(level=limit,full_residuals=len(final),all_coefficients_zero=True,
                   seconds=round(perf_counter()-start,3))
    (ROOT/f'{tag}_run.json').write_text(json.dumps(runtime,indent=2))
    print(runtime,flush=True)


if __name__=='__main__':
    ag = argparse.ArgumentParser(description=__doc__)
    ag.add_argument('limit',type=int,nargs='?',default=6)
    ag.add_argument('--tag',default='exact')
    args = ag.parse_args()
    assert 1<=args.limit<16
    run(args.limit,args.tag)
