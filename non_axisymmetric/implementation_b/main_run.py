"""
Level-4 logarithm for non-axisymmetric data and controls.
usage: python main_run.py CASE
  example   : A_{1,0} = -1, A_{1,2} = tU (X^2-Y^2)/2, A_{2,3} = tO P_3(Z)   (tU, tO symbolic)
  axisZ   : A_{1,2} = tU P_2(Z), A_{2,3} = tO P_3(Z)      (common axis Z; control)
  axisX   : A_{1,2} = P_2(X),    A_{2,3} = P_3(X)         (common axis X; control through all m)
  crossed : A_{1,2} = P_2(X),    A_{2,3} = P_3(Z)         (two axisymmetric tides, different axes)
  examplenum: same as example with tU = tO = 1 (numeric; exported for the residual check)
  exampleX  : A_{1,2} = (X^2-Y^2)/2, A_{2,3} = P_3(X)       (octupole along a principal axis of U)
"""
import sys, time
import gnc_nonaxis as G
from sympy import QQ, legendre_poly, Symbol, Poly

case = sys.argv[1]
sym = case in ("example", "axisZ")
G.init(["tU", "tO"] if sym else [])
G._mk_consts()
R = G.R
tU = G.PARS["tU"] if sym else R.one
tO = G.PARS["tO"] if sym else R.one
out = open(f"out_main_{case}.txt", "w")


def log(s):
    print(s, flush=True); out.write(s+"\n"); out.flush()


def legendre_of(sf, l):
    t = Symbol("t")
    acc = G.SFZ
    for c in Poly(legendre_poly(l, t), t, domain="QQ").all_coeffs():
        acc = acc*sf + G.SF(R(QQ(c.p, c.q)), 0)
    return acc.norm()


Xs = G.SF(G.z + G.w, 1)             # X = (z + w) J
Zs = G.sfZ()
if case in ("example", "exampleX", "examplenum"):
    quad = {(2, 2): QQ(1, 12), (2, -2): QQ(1, 12)}          # (X^2 - Y^2)/2
    chk = G.decompose((Xs*Xs*2 + Zs*Zs - G.SF(R.one, 0))*QQ(1, 2))   # X^2 - Y^2 = 2X^2 + Z^2 - 1
    assert chk == quad, chk
elif case == "axisZ":
    quad = G.decompose(legendre_of(Zs, 2))
else:
    quad = G.decompose(legendre_of(Xs, 2))
octu = G.decompose(legendre_of(Xs if case in ("axisX", "exampleX") else Zs, 3))
assert all(l == 2 for l, m in quad) and all(l == 3 for l, m in octu)
log(f"case {case}")
log(f"level-1 data: A_(1,0,0) = -1;  A_(1,2,m) = tU * {dict((k, str(v)) for k, v in quad.items())}")
log(f"level-2 data: A_(2,3,m) = tO * {dict((k, str(v)) for k, v in octu.items())};  A_(2,1,m) = 0;  level-3, level-4 data = 0")
data = {1: {(0, 0): R(-1)}, 2: {}}
for lm, c in quad.items():
    data[1][lm] = tU*c
for lm, c in octu.items():
    data[2][lm] = tO*c
t0 = time.time()
sol, res = G.run(4, data, log=log)
log(f"total time {time.time()-t0:.0f}s")
r4 = res[4]
log("\nkernel vectors of L_4 (amplitudes u1..u9 = F, a, T, H_z, H_w, B_z, B_w, g_zz, g_ww potentials; a-amplitude 1):")
for l, vec in sorted(G.kernel_table(4, r4).items()):
    log(f"   l={l}: " + ", ".join(f"u{i+1}={c}" for i, c in sorted(vec.items())))
lam = r4["lambda"]
for L in (3, 5):
    log(f"\nl={L} multiplet: log term in a = r^4 log r * sum_m lambda_({L},m) e_({L},m)")
    for m in range(-L, L+1):
        if lam[(L, m)] != 0:
            log(f"   lambda_({L},{m}) = {lam[(L, m)].as_expr()}")
    log(f"   value at the north pole (Z=1; only m=0, e_(l,0)=P_l(1)=1): {lam[(L, 0)].as_expr()}")
f2 = G.f2_log_coefficient(4, r4)
log("\ncoefficient of r^4 log r in F_mn F^mn = sum c_(l,m) e_(l,m):")
for lm, c in sorted(f2.items()):
    log(f"   c_{lm} = {c.as_expr()}")
np_ = sum((c for (l, m), c in f2.items() if m == 0), R.zero)
log(f"   value at the north pole: {np_.as_expr()}")
log("\ne_(l,m) = (X+iY)^m d^m P_l/dZ^m (m>=0), (X-iY)^|m| d^|m| P_l/dZ^|m| (m<0)")
if not sym:
    log("")
    log("harmonic content of the level-n coefficient of a (a = Phi/r):")
    for n in range(1, 5):
        dec = G.decompose(sol["a"][n])
        log(f"   a_{n} = " + " + ".join(f"({c}) e_{lm}" for lm, c in sorted(dec.items())))
    G.export(sol, res, 4, f"solution_{case}.json")
    log(f"solution exported to solution_{case}.json")
else:
    # export the numerical member tU = tO = 1 for the independent residual check
    pass
