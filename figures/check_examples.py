"""Check three closed forms against the level-four formula (projections by quadrature).

(1) Q = q(x^2-y^2)/2, O = o xyz, D = 0 (three half-turn symmetries):
    lambda_3 = q^2 o xyz/63,  lambda_5 = -(19/99) q^2 o xyz (1-3z^2).
(2) Q = P2(z), O = sin^3(th) cos(3 phi), D = 0 (equilateral triangle):
    lambda_3 = -sin^3 cos3phi/14, lambda_5 = (19/44)(1-9cos^2) sin^3 cos3phi.
(3) Q = P2(z), D = sin(beta) x (tilted dipole), O = 0:
    lambda_3 = -(sin beta/7)(5cos^2 - 1) sin cos(phi);  ||lambda_3||^2 = (32 pi/1029) sin^2 beta.
"""
import importlib.util
from math import pi
from pathlib import Path

import numpy as np

spec = importlib.util.spec_from_file_location("lm", Path(__file__).with_name("level4_map.py"))
lm = importlib.util.module_from_spec(spec)
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(lm)
X, PH, TH, W = lm.X, lm.PH, lm.TH, lm.W
x, y, z = lm.n1, lm.n2, lm.n3
st, ct = np.sin(TH), np.cos(TH)


def lam(Q, D, O):
    g3, g5 = lm.lambdas(Q, D, O)
    return lm.proj(3, g3), lm.proj(5, g5)


def err(a, b):
    return float(np.max(np.abs(a - b)))


q, o = 1.3, 0.7
l3, l5 = lam(q * (x**2 - y**2) / 2, 0 * X, o * x * y * z)
print("half-turn example: lambda_3 err", err(l3, q**2 * o * x * y * z / 63),
      " lambda_5 err", err(l5, -19 / 99 * q**2 * o * x * y * z * (1 - 3 * z**2)))
F2 = -20 * (l3 + l5)
print("   F2 log coefficient at (1,1,1)/sqrt3 vs -20 q^2 o/(189 sqrt3):",
      -20 * q**2 * o * (1 / 63 - 19 / 99 * (1 - 1)) / 3**1.5, -20 * q**2 * o / (189 * 3**0.5))

P2 = (3 * z**2 - 1) / 2
l3, l5 = lam(P2, 0 * X, st**3 * np.cos(3 * PH))
print("triangle example: lambda_3 err", err(l3, -st**3 * np.cos(3 * PH) / 14),
      " lambda_5 err", err(l5, 19 / 44 * (1 - 9 * ct**2) * st**3 * np.cos(3 * PH)))

for beta in (0.0, 0.4, 1.1):
    l3, l5 = lam(P2, np.sin(beta) * x, 0 * X)
    pred = -(np.sin(beta) / 7) * (5 * ct**2 - 1) * st * np.cos(PH)
    norm2 = float(np.sum(l3**2 * W))
    print(f"tilted dipole beta={beta}: lambda_3 err {err(l3, pred):.2e}, lambda_5 max {np.max(np.abs(l5)):.1e},"
          f" ||lambda_3||^2 {norm2:.6f} vs {32*pi/1029*np.sin(beta)**2:.6f}")
