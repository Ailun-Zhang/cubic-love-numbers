"""First obstruction from the lowest non-coaxial multipole when the quadrupole is axisymmetric (implementation A).

Q = P2 about z (A[1,2,0] = 1), the l = 0 level-one datum s, and at level c (2 <= c <= 6) the two kernel data with
azimuthal number m != 0: the Majumdar-Papapetrou mode l = c-1 and the second-tower mode l = c+1. Parity makes every
obstruction odd and the weights then leave only Q^2 T, s Q T and s^2 T at level c+2, in the channels L = c+1, c+3.
For each (c, m) this script reads the matrix M[L][l] of that linear map from exact_logs.json and checks that no other
monomial built from these data survives. Injective (det != 0, or a nonzero column when only l = c+1 exists, |m| >= c)
means: the lowest non-coaxial multipole always forces r^(c+2) log r."""
import json
import sys
from pathlib import Path
from fractions import Fraction as F

import sympy as sp

sys.stdout.reconfigure(encoding="utf-8")
A_DIR = sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[1] / "non_axisymmetric" / "implementation_a")
logs = json.loads(open(A_DIR + "/exact_logs.json").read())
s = sp.symbols("s")


def entry(poly, c, ell, m):
    """Coefficient polynomial (in s, with Q = 1) of the single factor A[c,ell,m]; also report foreign survivors."""
    tot, foreign = 0, 0
    for v, mono in poly["terms"]:
        keys = {(w, l, mm): e for w, l, mm, e in mono}
        other = {k: e for k, e in keys.items() if k not in ((1, 2, 0), (1, 0, 0))}
        allowed_level_c = {(c, c - 1, m), (c, c + 1, m)}
        if not set(other) <= allowed_level_c:
            continue                                    # contains data we set to zero
        single = len(other) == 1 and list(other.values())[0] == 1
        if single and (c, ell, m) in other:
            tot += sp.Rational(v, poly["denominator"]) * s ** keys.get((1, 0, 0), 0)
        elif not single:
            foreign += 1                                # pure Q, s terms or two level-c factors
    return sp.expand(tot), foreign


DUMP = {}
for c in range(2, 7):
    n = c + 2
    for m in range(1, c + 2):
        cols = [ell for ell in (c - 1, c + 1) if abs(m) <= ell]
        M, bad = [], 0
        for L in (c + 1, c + 3):
            comps = logs[str(n)][str(L)]
            for p in comps:
                if p != "1":       # higher log powers must vanish on these data
                    for ell in cols:
                        e2, f2 = entry(comps[p][str(m)], c, ell, m)
                        assert e2 == 0 and f2 == 0, (c, m, L, p)
            row = []
            for ell in cols:
                e, f = entry(comps["1"][str(m)], c, ell, m)
                row.append(e)
                bad += f
            M.append(row)
        Mm = sp.Matrix(M)
        if len(cols) == 2:
            det = sp.factor(Mm.det())
            verdict = f"det = {det}"
            ok = all(det.subs(s, v) != 0 for v in (0, -1))
        else:
            verdict = f"column = {[sp.factor(x) for x in Mm[:, 0]]}"
            ok = any(x.subs(s, v) != 0 for x in Mm[:, 0] for v in (0,)) and any(x.subs(s, -1) != 0 for x in Mm[:, 0])
        sdep = any(sp.diff(x, s) != 0 for x in Mm)
        DUMP[f"{c},{m}"] = {"cols": cols, "M": [[str(x.subs(s, 0)) for x in row] for row in M]}
        print(f"c={c} m={m} cols l={cols}: {'INJECTIVE' if ok else 'NOT injective'}; s-dependence {sdep}; "
              f"foreign terms {bad}; {verdict}")

json.dump(DUMP, open(Path(__file__).with_name('maps_A.json'), 'w'), indent=1)
