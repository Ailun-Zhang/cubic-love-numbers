"""sanity tests: (i) kernel structure, (ii) monopole data reproduce extremal RN,
(iii) harmonic decomposition utilities."""
import time
import gnc_nonaxis as G
from sympy import QQ
R = G.R
t=time.time()
# kernel structure without the level-1 gauge condition
for n in (1,2,3,4):
    sol = G.start_solution()
    # only linear structure: look at per-l nullity of L_n for m=0 and m=l
    for l in range(0, 7):
        for m in sorted({0, l}):
            active, be, f2 = G.linear_block(l, m)
            from sympy.polys.matrices import DomainMatrix
            rows = {}
            for name,(K,parts,off) in be.items():
                for i,p in parts.items():
                    for ab,c in G.zw_coeffs(G.at_nu(p,n)).items():
                        rows.setdefault((name,ab),{})[active.index(i)] = c.LC
            M = DomainMatrix({i:r for i,r in enumerate(rows.values())},(max(len(rows),1),len(active)),QQ)
            rk = M.rank()
            if len(active)-rk:
                ns = M.nullspace().to_list()
                print(f"n={n} l={l} m={m}: active u={ [i+1 for i in active] } nullity={len(active)-rk}  kernel={[[str(c) for c in v] for v in ns]}")
print("time",time.time()-t)
sol, res = G.run(4, {1: {(0,0): R(-1)}})
for f in G.FIELDS:
    print(f, [ (str(s.p.as_expr()), s.K) for s in sol[f]])
