"""Assemble implementation B's obstruction maps (A's basis) from coaxial_b_runs/, compare with implementation A for c <= 6,
and test injectivity for every (c, m) available (c = 3..8)."""
import json
import sys
from pathlib import Path

import sympy as sp

sys.stdout.reconfigure(encoding="utf-8")
H = Path(__file__).resolve().parent
A = json.load(open(H / "maps_A.json"))
runs = {}
for f in (H / "runs_B").glob("*.json"):
    r = json.load(open(f))
    runs[(r["c"], r["m"], r["col"])] = r
summary = {"agree": 0, "disagree": [], "injective": 0, "not_injective": [], "missing": []}
for c in range(3, 9):
    for m in range(1, c + 2):
        cols = (["mp"] if m <= c - 1 else []) + ["black"]
        if any((c, m, col) not in runs for col in cols):
            summary["missing"].append((c, m))
            continue
        M = sp.Matrix([[sp.Rational(runs[(c, m, col)][f"MA_{L}"]) for col in cols] for L in (c + 1, c + 3)])
        if f"{c},{m}" in A:
            MA = sp.Matrix([[sp.Rational(x) for x in row] for row in A[f"{c},{m}"]["M"]])
            if MA == M:
                summary["agree"] += 1
            else:
                summary["disagree"].append((c, m))
        inj = (M.det() != 0) if M.shape[1] == 2 else any(x != 0 for x in M)
        if inj:
            summary["injective"] += 1
        else:
            summary["not_injective"].append((c, m))
        if c >= 7:
            print(f"c={c} m={m}: " + (f"det = {sp.factor(M.det())}" if M.shape[1] == 2 else f"column = {list(M)}"))
print(summary)
