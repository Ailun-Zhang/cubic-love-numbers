"""Held-out check of Codex's closed form (report.md, Eqs. (1)-(2)) against implementation-B runs at c = 9."""
import json
import sys
from pathlib import Path

import sympy as sp

c, u = sp.symbols("c u")
H = lambda j: ((j + 1)**2 - u) * ((j + 2)**2 - u)
a = 6*(c+4)*(2*c**2+7) / (c*(c+1)**2*(c+2)*(2*c-1)*(2*c+1)*(2*c+3)*(2*c+5))
b = 18*(c-1)*(c+4) / ((c+1)*(c+2)**2*(2*c+1)*(2*c+3)*(2*c+5)**2)
d = 6*(c-1)*(c+4)*(2*c**2+12*c+25) / ((c+1)*(c+2)**3*(c+3)*(2*c+3)*(2*c+5)**2*(2*c+7))
M = {("L1", "mp"): -a*u*H(c-1), ("L1", "black"): b*u*(3*c**2+9*c+5-5*u), ("L3", "mp"): 0, ("L3", "black"): -d*u*H(c+1)}
ok = bad = 0
for f in sorted(Path(__file__).with_name("runs_B").glob("c9_*.json")):
    r = json.load(open(f))
    for L, key in ((r["c"] + 1, "L1"), (r["c"] + 3, "L3")):
        pred = sp.nsimplify(M[(key, r["col"])]).subs({c: r["c"], u: r["m"]**2}) if M[(key, r["col"])] != 0 else 0
        got = sp.Rational(r[f"MA_{L}"])
        status = "ok" if sp.Rational(pred) == got else "MISMATCH"
        ok += status == "ok"; bad += status != "ok"
        print(f"c={r['c']} m={r['m']} {r['col']} L={L}: B {got}  closed form {pred}  {status}")
print("ok", ok, "mismatch", bad)
