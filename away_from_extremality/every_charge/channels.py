"""Which cubic channels respond: inputs of degree two and three, all outputs allowed by parity, random harmonics.

For each triple of input degrees and each output degree the script evaluates the seed vertex on random rational
harmonics (different shapes for each slot) for every assignment of kinds, and reports whether all values vanish.

Run from this folder:  python -B channels.py
"""
import os
import sys
import random
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route_a"))
import sympy as sp
import response as R

x, y, z, r2 = R.x, R.y, R.z, R.r2
rng = random.Random(2026113002)


def basis(l):
    mons = [x**a*y**b*z**(l - a - b) for a in range(l + 1) for b in range(l + 1 - a)]
    out = []
    for m in mons:
        p = R.project(m, l, l)
        if p:
            out.append(p)
    return out


BASIS = {l: basis(l) for l in range(1, 10)}


def rand_h(l):
    while True:
        c = [rng.randint(-2, 2) for _ in BASIS[l]]
        f = sum((ci*b for ci, b in zip(c, BASIS[l])), R.A.zero)
        if f:
            return f


for degs in ((2, 2, 2), (2, 2, 3), (2, 3, 3), (3, 3, 3)):
    n = sum(degs)
    for l in range(n, 1, -2):
        res = {}
        for trial in range(2):
            ins = [rand_h(d) for d in degs]
            h = rand_h(l)
            for target in ("G", "E"):
                for kinds in product("GE", repeat=3):
                    if (kinds.count("E") + (target == "E")) % 2:
                        continue
                    val = R.seed_kernel((l, target, h), tuple((d, kd, f) for d, kd, f in zip(degs, kinds, ins)))
                    key = "".join(kinds) + ">" + target
                    res[key] = res.get(key, False) or (val != 0)
                    # the same shapes with one common shape per degree
                    same = {d: ins[i] for i, d in enumerate(degs)}
                    val2 = R.seed_kernel((l, target, h), tuple((d, kd, same[d]) for d, kd in zip(degs, kinds)))
                    res[key + " (one shape per degree)"] = res.get(key + " (one shape per degree)", False) or (val2 != 0)
        nonzero = sorted(k_ for k_, v in res.items() if v)
        print(f"inputs {degs} -> l={l}:", "all vertices vanish" if not nonzero else "nonzero: " + ", ".join(nonzero), flush=True)
