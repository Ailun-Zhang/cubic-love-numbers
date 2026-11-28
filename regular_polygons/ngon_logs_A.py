"""Logarithms of the extremal RN horizon for the tide of N equal masses at the vertices of a regular N-gon in the
equatorial plane, from implementation A's exact level-8 log polynomials (exact_logs.json, all free data symbolic).

Inputs (horizon data, unit amplitudes):
  Q   = P2(cos th)              -> A[1,2,0] = 1
  T_N = sin^N th cos(N phi)     -> A[N-1,N,+-N] = (+-1)^N 2^(N-1)   (second tower, l = N, c = N-1)
  everything else zero (optionally the l = 0 level-one datum A[1,0,0] = s).
Wigner components: A_m = d_zeta^m f(0) / (j!/(j-m)!), A_-m = d_zetabar^m f(0) / ((-1)^m j!/(j-m)!),
zeta = tan(th/2) e^(i phi) (implementation A, projection_check.py). A log component with only m = +-N in channel L is
alpha sin^N th R_L(cos th) cos(N phi) with R_N = 1, R_{N+2} = (2N+3)x^2 - 1, and
alpha = A_N (L!/(L-N)!) / (N! 2^(N-1) R_L(1))."""
import json
import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8")
A_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else str(Path(__file__).resolve().parents[1] / "non_axisymmetric" / "implementation_a"))
logs = json.loads((A_DIR / "exact_logs.json").read_text())


def evaluate(poly, inputs):
    tot = F(0)
    for v, mono in poly["terms"]:
        t = F(v)
        for w, l, m, e in mono:
            x = inputs.get((w, l, m), 0)
            if x == 0:
                t = 0
                break
            t *= F(x) ** e
        tot += t
    return tot / poly["denominator"]


def R1(L, N):
    return 1 if L == N else (2 * N + 3) - 1


def run(N, s=0):
    inputs = {(1, 2, 0): 1, (N - 1, N, N): 2 ** (N - 1), (N - 1, N, -N): (-1) ** N * 2 ** (N - 1)}
    if s:
        inputs[(1, 0, 0)] = s
    found = []
    for n in sorted(logs, key=int):
        for L, powers in logs[n].items():
            for p, comps in powers.items():
                for m, poly in comps.items():
                    val = evaluate(poly, inputs)
                    if val:
                        found.append((int(n), int(L), int(p), int(m), val))
    return found


for N in range(3, 8):
    for s in (0, F(1, 3)):
        found = run(N, s)
        first = min((f[0] for f in found), default=None)
        print(f"N={N} s={s}: first log level {first}; nonzero components at that level:")
        for n, L, p, m, val in found:
            if n == first:
                extra = ""
                if m == N:
                    alpha = val * F(factorial(L), factorial(L - N)) / (factorial(N) * 2 ** (N - 1) * R1(L, N))
                    extra = f"  -> alpha_L = {alpha}"
                print(f"   level {n} L={L} log^{p} m={m}: {val}{extra}")
        lv = sorted({(f[0], f[1]) for f in found})
        print("   all (level, L) with nonzero logs:", lv[:12])
