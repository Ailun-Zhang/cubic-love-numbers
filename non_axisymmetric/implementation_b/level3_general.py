"""
Level-3 logarithm for GENERAL (complexified, all m) level-1 and level-2 data, symbolic:
  level 1: A_(1,0,0) = -1 (RN monopole) and A_(1,2,m) = q2_m          (5 parameters)
  level 2: A_(2,1,m) = d1_m (3 parameters), A_(2,3,m) = o3_m          (7 parameters)
The 14 level-3 log coefficients lambda_(2,m), lambda_(4,m) are polynomials in the 15 parameters.
A second run keeps the monopole symbolic too (A_(1,0,0) = q0).
"""
import sys, time
import gnc_nonaxis as G
nm = lambda m: f"m{-m}" if m < 0 else f"p{m}"
names = [f"q2_{nm(m)}" for m in range(-2, 3)] + [f"d1_{nm(m)}" for m in range(-1, 2)] + [f"o3_{nm(m)}" for m in range(-3, 4)] + ["q0"]
G.init(names); G._mk_consts()
R = G.R
out = open("out_level3_general.txt", "w")
def log(s):
    print(s, flush=True); out.write(s+"\n"); out.flush()
for mono in (R(-1), G.PARS["q0"]):
    log(f"=== general data, monopole A_(1,0,0) = {mono.as_expr()}")
    data = {1: {(0, 0): mono}, 2: {}}
    for m in range(-2, 3):
        data[1][(2, m)] = G.PARS[f"q2_{nm(m)}"]
    for m in range(-1, 2):
        data[2][(1, m)] = G.PARS[f"d1_{nm(m)}"]
    for m in range(-3, 4):
        data[2][(3, m)] = G.PARS[f"o3_{nm(m)}"]
    t0 = time.time()
    sol, res = G.run(3, data, log=log)
    lam = res[3]["lambda"]
    log(f"   number of level-3 log coefficients: {len(lam)}; identically zero: {sum(1 for v in lam.values() if v == 0)}")
    log(f"   level-2 log coefficients identically zero: {all(v == 0 for v in res[2]['lambda'].values())};"
        f" level-1: {all(v == 0 for v in res[1]['lambda'].values())}   [{time.time()-t0:.0f}s]")
