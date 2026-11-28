"""Independent check with implementation B (exact level-by-level solve with the data inserted, harmonics restricted
to m = 0 mod N by symmetry): the N-gon tide Q = P2(Z), T_N = sin^N(theta) cos(N phi) at level N-1, A_(1,0,0) = -1
(Reissner-Nordstrom), solved through level N+1. Reports the forced logarithms, converts them to
alpha_L (a contains alpha_L sin^N th R_L(cos th) cos(N phi) r^(N+1) log r, R_N = 1, R_(N+2) = (2N+3) x^2 - 1), and the
coefficient of r^(N+1) log r in F_mn F^mn.
B basis: e_(l,+-m) = (X +- iY)^m d^m P_l/dZ^m, so e_(N,N) + e_(N,-N) = 2 (2N-1)!! sin^N cos(N phi)."""
import json
import sys
import time
from pathlib import Path

B_DIR = sys.argv[2] if len(sys.argv) > 2 else str(Path(__file__).resolve().parents[1] / "non_axisymmetric" / "implementation_b")
sys.path.insert(0, B_DIR)
import gnc_nonaxis as G  # noqa: E402
from sympy import QQ, Rational, Symbol, diff, factorial2, legendre_poly  # noqa: E402

N = int(sys.argv[1])
out = open(Path(__file__).with_name(f"out_b_N{N}.txt"), "w", encoding="utf-8")


def log(s):
    print(s, flush=True)
    out.write(s + "\n")
    out.flush()


G.init([])
G._mk_consts()
R = G.R
dfN = int(factorial2(2 * N - 1))
c = QQ(1, 2 * dfN)
data = {1: {(0, 0): R(-1), (2, 0): R(1)}}
data.setdefault(N - 1, {})
data[N - 1][(N, N)] = R(c)
data[N - 1][(N, -N)] = R(c)
log(f"N={N}: level-1 data A(1,0,0)=-1, A(1,2,0)=1; level-{N-1} data A({N},+-{N}) = {c}; harmonics m = 0 mod {N}")
t0 = time.time()
sol, res = G.run(N + 1, data, log=log, msel=lambda m: m % N == 0)
r = res[N + 1]
lam = {k: v for k, v in r["lambda"].items() if v != 0}
log(f"level {N+1} nonzero lambda (B basis): {{{', '.join(f'{k}: {v.as_expr()}' for k, v in sorted(lam.items()))}}}")
Z = Symbol("Z")
kappa = -diff(legendre_poly(N + 2, Z), Z, N).subs(Z, 0)        # d^N P_(N+2)/dZ^N = kappa ((2N+3) Z^2 - 1)
check = sorted((diff(legendre_poly(N + 2, Z), Z, N) - kappa * ((2 * N + 3) * Z**2 - 1)).expand().free_symbols)
assert not check, "P_(N+2)^(N) not of the assumed form"
lamN = Rational(str(r["lambda"][(N, N)].as_expr()))
lamN2 = Rational(str(r["lambda"][(N + 2, N)].as_expr()))
assert r["lambda"][(N, N)] == r["lambda"][(N, -N)] and r["lambda"][(N + 2, N)] == r["lambda"][(N + 2, -N)]
alphaN = 2 * dfN * lamN
alphaN2 = 2 * kappa * lamN2
log(f"alpha_{N} = {alphaN},  alpha_{N+2} = {alphaN2}")
f2 = G.f2_log_coefficient(N + 1, r)
f2n = {k: Rational(str(v.as_expr())) for k, v in f2.items() if v != 0}
log(f"F^2 log coefficient (B basis): {f2n}")
ratios = {k: f2n[k] / Rational(str(r['lambda'][k].as_expr())) for k in f2n if r['lambda'].get(k, 0) != 0}
log(f"F^2 / a ratios per harmonic: {ratios}  (expected -4(n+1) = {-4*(N+2)})")
log(f"total time {time.time()-t0:.0f}s")
json.dump({"N": N, "alpha_N": str(alphaN), "alpha_N2": str(alphaN2), "ratios": {str(k): str(v) for k, v in ratios.items()},
           "seconds": round(time.time() - t0)}, open(Path(__file__).with_name(f"res_b_N{N}.json"), "w"))
