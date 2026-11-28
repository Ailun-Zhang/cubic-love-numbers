"""Implementation B: first obstruction from one non-coaxial level-c datum with an axisymmetric quadrupole.
usage: python solver_B.py c m col [B_DIR]      (col = mp: l = c-1, black: l = c+1; c >= 3, 1 <= m <= l)
Data: A(1,0,0) = -1 (Reissner-Nordstrom), A(1,2,0) = 1 (Q = P2), and at level c the B-basis coefficient 1 on
e_(l, m) and e_(l, -m). Harmonics restricted to m' in {0, +-m} (the obstruction is linear in the datum; products
quadratic in it first appear at level 2c > c+2). Reports lambda_(L, m) at level c+2 for L = c+1, c+3 and the same
numbers converted to implementation A's Wigner basis: A_m = (l+m)!/l! times the B coefficient of e_(l,m)."""
import json
import sys
import time
from math import factorial
from pathlib import Path

c, m, col = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
B_DIR = sys.argv[4] if len(sys.argv) > 4 else str(Path(__file__).resolve().parents[1] / "non_axisymmetric" / "implementation_b")
sys.path.insert(0, B_DIR)
import gnc_nonaxis as G  # noqa: E402
from sympy import Rational  # noqa: E402

ell = c - 1 if col == "mp" else c + 1
assert c >= 3 and 1 <= m <= ell
G.init([])
G._mk_consts()
R = G.R
data = {1: {(0, 0): R(-1), (2, 0): R(1)}, c: {(ell, m): R(1), (ell, -m): R(1)}}
quiet = []
t0 = time.time()
sol, res = G.run(c + 2, data, log=quiet.append, msel=lambda k: k in (0, m, -m))
r = res[c + 2]
lower = [res[n]["lambda"] for n in range(1, c + 2)]
assert all(v == 0 for lam in lower for v in lam.values()), "log below level c+2"
kappa = lambda l: Rational(factorial(l + m), factorial(l))
out = {"c": c, "m": m, "col": col, "ell": ell, "seconds": round(time.time() - t0)}
for L in (c + 1, c + 3):
    lb = Rational(str(r["lambda"][(L, m)].as_expr()))
    out[f"lamB_{L}"] = str(lb)
    out[f"MA_{L}"] = str(lb * kappa(L) / kappa(ell))
name = Path(__file__).with_name("runs_B") / f"c{c}_m{m}_{col}.json"
name.parent.mkdir(exist_ok=True)
name.write_text(json.dumps(out))
print(json.dumps(out))
