"""Numerical checks of the intermediate formulas in the analytic proof of the level-four criterion (for the SM).

Q = mu1 x^2 + mu2 y^2 + mu3 z^2, sum mu = 0, s2 = sum mu^2, nu_i = mu_i^2 - s2/3, N = sum nu_i x_i^2.
 (a) H2 = (4/7) N,  H0 = (2/15) s2.
 (b) L5(O) := lambda_5 = (19/396) Pi5[O (65 Q^2 - 68 N)] = (19/99) Pi5[5 Q sum mu_i x_i d_i O - 12 O sum mu_i^2 x_i^2].
 (c) L3D(D) := lambda_3|_{O=0} = (5/21) Pi3[D (3 Q^2 - 4 N)].
 (d) L5(xyz) = -(76/33) xyz (nu1 x^2 + nu2 y^2 + nu3 z^2).
 (e) matrix of (99/19) L5 on sector Z: e1 = z^3 - 1.5 z rho^2, e2 = z (x^2 - y^2) -> f1 = P5(z) (Legendre), f2 = (3z^2-1) z (x^2-y^2),
     f3 = z (x^4 - 6 x^2 y^2 + y^4): A = [[20/7 d^2, 16/7 s d], [-15 s d, -12 s^2 + 2/3 d^2], [-15/2 d^2, -12 s d]],
     s = (mu1+mu2)/2, d = (mu1-mu2)/2.
"""
import numpy as np
from scipy.special import sph_harm_y

rng = np.random.default_rng(7)
NPTS = 5000
v = rng.normal(size=(NPTS, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
x, y, z = v.T
theta = np.arccos(z); phi = np.arctan2(y, x)
LMAX = 9
cols, labels = [], []
for l in range(LMAX + 1):
    for m in range(-l, l + 1):
        Y = sph_harm_y(l, abs(m), theta, phi)
        cols.append(np.sqrt(2) * Y.real if m > 0 else (np.sqrt(2) * Y.imag if m < 0 else Y.real)); labels.append(l)
B = np.array(cols).T; L = np.array(labels); pinv = np.linalg.pinv(B)
proj = lambda f, l: B[:, L == l] @ (pinv @ f)[L == l]
err = lambda a, b: np.max(np.abs(a - b))

worst = {k: 0.0 for k in "abcde"}
for mu1, mu2 in [(1.0, 0.3), (0.7, -1.9), (-0.4, 1.1), (2.0, 0.5)]:
    mu = np.array([mu1, mu2, -mu1 - mu2]); s2 = np.sum(mu**2); nu = mu**2 - s2 / 3
    X = np.array([x, y, z])
    Q = np.sum(mu[:, None] * X**2, axis=0); N = np.sum(nu[:, None] * X**2, axis=0)
    H2 = proj(Q**2, 2); H4 = proj(Q**2, 4); H0 = proj(Q**2, 0)
    worst["a"] = max(worst["a"], err(H2, 4 / 7 * N), err(H0, 2 / 15 * s2 * np.ones_like(x)))
    L5 = lambda O: proj(O * (-57 / 22 * H2 + 1235 / 396 * H4), 5)
    L3D = lambda D: proj(D * (-20 / 21 * H2 + 5 / 7 * H4), 3)
    # random degree-3 harmonic O given as a solid harmonic polynomial: combination of known harmonic cubics
    c = rng.normal(size=7)
    cub = [x * y * z, x * (x**2 - 3 * y**2), y * (3 * x**2 - y**2), z * (2 * z**2 - 3 * x**2 - 3 * y**2),
           x * (4 * z**2 - x**2 - y**2), y * (4 * z**2 - x**2 - y**2), z * (x**2 - y**2)]
    grads = [  # gradients of the cubic solid harmonics (dx, dy, dz)
        (y * z, x * z, x * y), (3 * x**2 - 3 * y**2, -6 * x * y, 0 * x), (6 * x * y, 3 * x**2 - 3 * y**2, 0 * x),
        (-6 * x * z, -6 * y * z, 6 * z**2 - 3 * x**2 - 3 * y**2), (4 * z**2 - 3 * x**2 - y**2, -2 * x * y, 8 * x * z),
        (-2 * x * y, 4 * z**2 - x**2 - 3 * y**2, 8 * y * z), (2 * x * z, -2 * y * z, x**2 - y**2)]
    O = sum(ci * f for ci, f in zip(c, cub))
    gO = [sum(ci * g[k] for ci, g in zip(c, grads)) for k in range(3)]
    form1 = proj(O * (65 * Q**2 - 68 * N), 5) * 19 / 396
    form2 = proj(5 * Q * sum(mu[k] * X[k] * gO[k] for k in range(3)) - 12 * O * np.sum(mu[:, None]**2 * X**2, axis=0), 5) * 19 / 99
    worst["b"] = max(worst["b"], err(L5(O), form1), err(L5(O), form2))
    D = rng.normal(size=3) @ X
    worst["c"] = max(worst["c"], err(L3D(D), 5 / 21 * proj(D * (3 * Q**2 - 4 * N), 3)))
    worst["d"] = max(worst["d"], err(L5(x * y * z), -76 / 33 * x * y * z * N))
    sg, dl = (mu1 + mu2) / 2, (mu1 - mu2) / 2
    rho2 = x**2 + y**2
    e1, e2 = z**3 - 1.5 * z * rho2, z * (x**2 - y**2)
    P5 = (63 * z**5 - 70 * z**3 + 15 * z) / 8
    F = np.array([P5, (3 * z**2 - 1) * z * (x**2 - y**2), z * (x**4 - 6 * x**2 * y**2 + y**4)]).T
    A = np.array([np.linalg.lstsq(F, 99 / 19 * L5(e), rcond=None)[0] for e in (e1, e2)]).T
    A_claim = np.array([[20 / 7 * dl**2, 16 / 7 * sg * dl], [-15 * sg * dl, -12 * sg**2 + 2 / 3 * dl**2], [-7.5 * dl**2, -12 * sg * dl]])
    worst["e"] = max(worst["e"], np.max(np.abs(A - A_claim)))
for k, val in worst.items():
    print(f"({k}) max deviation: {val:.2e}")
