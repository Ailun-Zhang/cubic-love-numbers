"""Level-four obstruction of static tides at the extremal Reissner-Nordstrom horizon, as a function on the sphere.

lambda_3 = Pi_3[ D(-20/21 H2 + 5/7 H4) + O(15/28 H2 - 55/126 H4) ],
lambda_5 = Pi_5[ O(-57/22 H2 + 1235/396 H4) ],   H_k = Pi_k(Q^2),
a ⊃ (lambda_3 + lambda_5) r^4 log r, and F_{mu nu}F^{mu nu} ⊃ -20 (lambda_3 + lambda_5) r^4 log r in Gaussian null
coordinates with M = Q = 1 (F^2 = -2 F_{vr}^2 there, and the background has F_{vr} = 1).

Checks: the example Q = (n1^2 - n2^2)/2, O = P3(n3), D = 0 gives lambda_3 = -1/63 and lambda_5 = 95/693 at the north
pole; data axisymmetric about a common axis give zero everywhere.
Usage: python -I level4_map.py   (writes level4_map.npz next to this file)
"""
from math import factorial, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import lpmv

HERE = Path(__file__).resolve().parent
NTH, NPH = 48, 96
x, wx = np.polynomial.legendre.leggauss(NTH)          # x = cos(theta)
ph = 2 * pi * np.arange(NPH) / NPH
X, PH = np.meshgrid(x, ph, indexing="ij")
W = np.outer(wx, np.full(NPH, 2 * pi / NPH))           # quadrature weights for dOmega
TH = np.arccos(X)
n1, n2, n3 = np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), X


def ylm(l, m, xx, pp):
    am = abs(m)
    norm = sqrt((2 * l + 1) / (4 * pi) * factorial(l - am) / factorial(l + am))
    y = norm * lpmv(am, l, xx) * np.exp(1j * am * pp)
    return y if m >= 0 else (-1) ** am * np.conj(y)


def proj(l, f):
    """Pi_l f on the quadrature grid."""
    out = np.zeros_like(f, dtype=complex)
    for m in range(-l, l + 1):
        y = ylm(l, m, X, PH)
        out += np.sum(f * np.conj(y) * W) * y
    return out.real


def proj_at(l, f, xx, pp):
    out = 0j
    for m in range(-l, l + 1):
        out += np.sum(f * np.conj(ylm(l, m, X, PH)) * W) * ylm(l, m, xx, pp)
    return np.real(out)


def lambdas(Q, D, O):
    H2, H4 = proj(2, Q * Q), proj(4, Q * Q)
    g3 = D * (-20 / 21 * H2 + 5 / 7 * H4) + O * (15 / 28 * H2 - 55 / 126 * H4)
    g5 = O * (-57 / 22 * H2 + 1235 / 396 * H4)
    return g3, g5


P3 = lambda t: (5 * t**3 - 3 * t) / 2
P2 = lambda t: (3 * t**2 - 1) / 2

# example of the paper
Q, D, O = (n1**2 - n2**2) / 2, 0 * X, P3(n3)
g3, g5 = lambdas(Q, D, O)
l3N, l5N = proj_at(3, g3, 1.0, 0.0), proj_at(5, g5, 1.0, 0.0)
print(f"north pole: lambda_3 = {l3N:.15f} (-1/63 = {-1/63:.15f}), lambda_5 = {l5N:.15f} (95/693 = {95/693:.15f})")
print(f"F^2 coefficient at the north pole: {-20*(l3N+l5N):.15f} (-80/33 = {-80/33:.15f})")

# axisymmetric data about a common axis must give zero
Qa, Da, Oa = P2(n3), 0.7 * n3, P3(n3)
g3a, g5a = lambdas(Qa, Da, Oa)
print("axisymmetric data: max |lambda_3 + lambda_5| =", float(np.max(np.abs(proj(3, g3a) + proj(5, g5a)))))

# map on a regular grid for plotting
lat = np.linspace(-pi / 2, pi / 2, 181)
lon = np.linspace(-pi, pi, 361)
LON, LAT = np.meshgrid(lon, lat)
XX, PP = np.sin(LAT), LON
lam = np.zeros_like(XX)
for l, g in ((3, g3), (5, g5)):
    for m in range(-l, l + 1):
        c = np.sum(g * np.conj(ylm(l, m, X, PH)) * W)
        lam += np.real(c * ylm(l, m, XX, PP))
coefF2 = -20 * lam
print(f"map: min {coefF2.min():.4f}, max {coefF2.max():.4f}; north pole {coefF2[-1, 180]:.6f}")


def grid_map(g3, g5):
    out = np.zeros_like(XX)
    for l, g in ((3, g3), (5, g5)):
        for m in range(-l, l + 1):
            c = np.sum(g * np.conj(ylm(l, m, X, PH)) * W)
            out += np.real(c * ylm(l, m, XX, PP))
    return -20 * out


# three equal masses at the vertices of an equilateral triangle in the equatorial plane:
# Q = P2(cos theta) (axisymmetric), O = sin^3(theta) cos(3 phi), D = 0; unit amplitudes
st_ = np.sin(TH)
g3t, g5t = lambdas(P2(n3), 0 * X, st_**3 * np.cos(3 * PH))
coefF2_tri = grid_map(g3t, g5t)
LATg, LONg = LAT, LON
closed = (np.cos(LATg)**3 * np.cos(3 * LONg)) * (10 / 7 - 95 / 11 * (1 - 9 * np.sin(LATg)**2))
print(f"triangle map: min {coefF2_tri.min():.4f}, max {coefF2_tri.max():.4f}; "
      f"closed form -20(l3+l5) = sin^3 cos3phi [10/7 - (95/11)(1 - 9 cos^2)]: max err {np.max(np.abs(coefF2_tri - closed)):.1e}")
np.savez(HERE / "level4_map.npz", lat=lat, lon=lon, coefF2=coefF2, coefF2_tri=coefF2_tri, l3N=l3N, l5N=l5N)
