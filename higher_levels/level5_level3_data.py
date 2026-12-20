"""For which quadrupole shapes can level-three data cancel the level-five logarithm (D = O = 0)? Symbolic in the shape.

Q = diag(1, t, -1-t) in its principal frame as in SM Sec. S7: A[1,2,0] = -(1+t), A[1,2,+-2] = 1-t (axisymmetric iff
t = 1, -1/2, -2); the l = 0 datum of level one s = 0 and s = -1 (Reissner-Nordstrom). The log at level 5 is P5(t) + M(t) d3 (implementation A);
cancellation iff P5 is orthogonal to the left null space of M. Output: the common factor of w.P5 over a left null basis."""
import json
import sys
from pathlib import Path

import sympy as sp

sys.stdout.reconfigure(encoding="utf-8")
logs = json.loads(open((sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[1] / "non_axisymmetric" / "implementation_a")) + "/exact_logs.json").read())
t, s = sp.symbols("t s")
D3 = [(3, 2, m) for m in range(-2, 3)] + [(3, 4, m) for m in range(-4, 5)]


def build(qa, qb, sval):
    vals = {(1, 2, 0): qa, (1, 2, 2): qb, (1, 2, -2): qb, (1, 0, 0): sval}
    rows, rhs = [], []
    for L in (4, 6):
        for m in range(-L, L + 1):
            poly = logs["5"][str(L)]["1"][str(m)]
            const, lin = 0, {k: 0 for k in D3}
            for v, mono in poly["terms"]:
                term = sp.Rational(v, poly["denominator"])
                d3, ok = None, True
                for w, l, mm, e in mono:
                    if (w, l, mm) in vals:
                        term *= vals[(w, l, mm)] ** e
                    elif (w, l, mm) in D3 and e == 1 and d3 is None:
                        d3 = (w, l, mm)
                    else:
                        ok = False
                        break
                if not ok:
                    continue
                if d3 is None:
                    const += term
                else:
                    lin[d3] += term
            rows.append([sp.expand(lin[k]) for k in D3])
            rhs.append(sp.expand(const))
    return sp.Matrix(rows), sp.Matrix(rhs)


for label, (qa, qb) in (("S = diag(1, t, -1-t)", (-(1 + t), 1 - t)),):
    for sval in (0, -1):
        M, P = build(qa, qb, sval)
        null = M.T.nullspace()          # left null space of M over Q(t)
        nums = []
        for w in null:
            val = sp.together(sp.expand((w.T * P)[0]))
            nums.append(sp.factor(sp.numer(val)))
        g = 0
        for n in nums:
            g = sp.gcd(g, n)
        print(f"{label}, s = {sval}: rank M = {M.rank()}, left null dim = {len(null)}; "
              f"common factor of w.P5 = {sp.factor(g)}")
