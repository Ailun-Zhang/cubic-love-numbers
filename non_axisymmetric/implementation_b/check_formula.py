"""
Test of the closed formula of implementation A (the level-four formula of the Letter),
  lambda_3 = Pi_3[ D(-20/21 H_2 + 5/7 H_4) + O(15/28 H_2 - 55/126 H_4) ],
  lambda_5 = Pi_5[ O(-57/22 H_2 + 1235/396 H_4) ],     H_k = Pi_k(U^2),
against this solver for random generic (complexified, all m) data U = A_{1,2}, D = A_{2,1}, O = A_{2,3},
monopole A_{1,0} = -1, random level-3 data as well (they must not matter).
"""
import random, time
import gnc_nonaxis as G
from sympy import QQ
R = G.R
random.seed(20261127)
rq = lambda: QQ(random.randint(-9, 9), random.randint(1, 7))
out = open("out_check_formula.txt", "w")
def log(s):
    print(s, flush=True); out.write(s+"\n"); out.flush()
U = {(2, m): rq() for m in range(-2, 3)}
Dd = {(1, m): rq() for m in range(-1, 2)}
O = {(3, m): rq() for m in range(-3, 4)}
L3 = {(l, m): rq() for l in (2, 4) for m in range(-l, l+1)}
log(f"U = {U}\nD = {Dd}\nO = {O}\nlevel-3 data = {L3}")
data = {1: {(0, 0): R(-1), **{k: R(v) for k, v in U.items()}},
        2: {k: R(v) for k, v in {**Dd, **O}.items()}, 3: {k: R(v) for k, v in L3.items()}}
sol, res = G.run(4, data, log=log)
lam = res[4]["lambda"]
Us, Ds, Os = G.from_harmonics(U), G.from_harmonics(Dd), G.from_harmonics(O)
dec = G.decompose(Us*Us)
H = {k: G.from_harmonics({lm: c for lm, c in dec.items() if lm[0] == k}) for k in (2, 4)}
t3 = G.decompose(Ds*(H[2]*QQ(-20, 21) + H[4]*QQ(5, 7)) + Os*(H[2]*QQ(15, 28) + H[4]*QQ(-55, 126)))
t5 = G.decompose(Os*(H[2]*QQ(-57, 22) + H[4]*QQ(1235, 396)))
ok = True
for L, t in ((3, t3), (5, t5)):
    for m in range(-L, L+1):
        mine = lam[(L, m)].LC if lam[(L, m)] != 0 else QQ(0)
        form = t.get((L, m), QQ(0))
        ok &= (mine == form)
        log(f"   lambda_({L},{m}): solver {mine}   formula {form}   {'OK' if mine == form else 'MISMATCH'}")
log(f"formula reproduced exactly for all 18 components: {ok}")
