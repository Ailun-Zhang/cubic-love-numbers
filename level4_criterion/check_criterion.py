"""Numerical check of two formulas used in the proof of the level-four criterion (SM Secs. S1 and S6).

lambda_3 = Pi_3[ D(-20/21 H2 + 5/7 H4) + O(15/28 H2 - 55/126 H4) ],  lambda_5 = Pi_5[ O(-57/22 H2 + 1235/396 H4) ],
H_k = Pi_k(Q^2), with Q = mu1 x^2 + mu2 y^2 + mu3 z^2 (mu1+mu2+mu3 = 0) on the unit sphere.

Claims (from the analytic proof):
 (1) lambda_3 for D = z, O = 0 equals (4/63)(mu1-mu2)^2 P3(z) + (10/21) mu3 (mu1-mu2) z (x^2 - y^2).
 (2) lambda_5 as a map O -> V5 is injective for non-axisymmetric Q; for mu1 = mu2 its kernel is spanned by P3(z).
 (3) lambda_3(D) = 0 forces D = 0 for non-axisymmetric Q; for mu1 = mu2 the kernel is spanned by z.
Projections are computed exactly for polynomials of degree <= 8 by least squares on the real spherical harmonics
up to degree 8 evaluated at many random points (the fit is exact up to rounding).
"""
import numpy as np
from scipy.special import sph_harm_y

rng = np.random.default_rng(1)
NPTS = 4000
v = rng.normal(size=(NPTS, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
x, y, z = v.T
theta = np.arccos(z); phi = np.arctan2(y, x)
LMAX = 8


def real_basis():
    cols, labels = [], []
    for l in range(LMAX + 1):
        for m in range(-l, l + 1):
            Y = sph_harm_y(l, abs(m), theta, phi)
            if m > 0:
                f = np.sqrt(2) * Y.real
            elif m < 0:
                f = np.sqrt(2) * Y.imag
            else:
                f = Y.real
            cols.append(f); labels.append(l)
    return np.array(cols).T, np.array(labels)


B, L = real_basis()
pinv = np.linalg.pinv(B)


def proj(f, l):
    c = pinv @ f
    return B[:, L == l] @ c[L == l]


def coeffs(f, l):
    c = pinv @ f
    return c[L == l]


def setup(mu1, mu2):
    mu3 = -mu1 - mu2
    Q = mu1 * x**2 + mu2 * y**2 + mu3 * z**2
    Q2 = Q**2
    return mu3, Q, proj(Q2, 2), proj(Q2, 4)


def lam3(D, O, H2, H4):
    return proj(D * (-20/21 * H2 + 5/7 * H4) + O * (15/28 * H2 - 55/126 * H4), 3)


def lam5(O, H2, H4):
    return proj(O * (-57/22 * H2 + 1235/396 * H4), 5)


P3 = (5 * z**3 - 3 * z) / 2
# (1)
worst = 0.0
for mu1, mu2 in [(1.0, 0.3), (0.7, -1.9), (2.0, 2.0), (-0.4, 1.1)]:
    mu3, Q, H2, H4 = setup(mu1, mu2)
    lhs = lam3(z, 0 * z, H2, H4)
    rhs = 4/63 * (mu1 - mu2)**2 * P3 + 10/21 * mu3 * (mu1 - mu2) * z * (x**2 - y**2)
    worst = max(worst, np.max(np.abs(lhs - rhs)))
print(f"(1) max |lambda_3(D=z) - claimed formula| over 4 shapes: {worst:.2e}")

# (2), (3): singular values of the maps on V3 -> V5 and V1 -> V3
V3 = [proj(f, 3) for f in (x**3, y**3, z**3, x*x*y, x*x*z, y*y*x, y*y*z, z*z*x, z*z*y, x*y*z)]
V3 = np.array(V3).T
U, s, _ = np.linalg.svd(V3, full_matrices=False)
basis3 = U[:, s > 1e-8 * s[0]]            # orthonormal basis of degree-3 harmonics at the sample points (7 dims)
V1 = np.array([x, y, z]).T
for mu1, mu2, label in [(1.0, 0.3, "triaxial"), (0.7, -1.9, "triaxial"), (1.0, 1.0, "axisymmetric about z")]:
    mu3, Q, H2, H4 = setup(mu1, mu2)
    M5 = np.array([coeffs(lam5(basis3[:, j], H2, H4), 5) for j in range(basis3.shape[1])]).T
    sv5 = np.linalg.svd(M5, compute_uv=False)
    M3 = np.array([coeffs(lam3(V1[:, j], 0 * z, H2, H4), 3) for j in range(3)]).T
    sv3 = np.linalg.svd(M3, compute_uv=False)
    print(f"{label:22s} mu=({mu1},{mu2},{mu3:+.2f}): O->lambda_5 rank {np.sum(sv5 > 1e-9 * sv5[0])}/7 "
          f"(min sv {sv5.min():.2e}); D->lambda_3 rank {np.sum(sv3 > 1e-9 * sv3[0])}/3 (min sv {sv3.min():.2e})")
    if label.startswith("axi"):
        # kernel vectors should be P3(z) and z
        _, _, vt = np.linalg.svd(M5); kerO = basis3 @ vt[-1]
        corr = abs(np.dot(kerO, P3)) / (np.linalg.norm(kerO) * np.linalg.norm(P3))
        _, _, vt3 = np.linalg.svd(M3); kerD = V1 @ vt3[-1]
        corrD = abs(np.dot(kerD, z)) / (np.linalg.norm(kerD) * np.linalg.norm(z))
        print(f"   kernel of O->lambda_5 aligned with P3(z): |cos| = {corr:.12f}; kernel of D->lambda_3 aligned with z: {corrD:.12f}")
        # coaxial data also annihilate lambda_3 (O = P3(z) contributes zero to lambda_3)
        print(f"   lambda_3(D=0, O=P3(z)) max = {np.max(np.abs(lam3(0*z, P3, H2, H4))):.2e}")
