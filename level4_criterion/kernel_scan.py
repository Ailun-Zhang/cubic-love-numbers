"""Evaluate Letter Eq. (1) on the real unit sphere, with the L2(dOmega) norm."""
from collections import Counter
from itertools import combinations_with_replacement

import numpy as np
from scipy.special import sph_harm_y
import sympy as sp


class Sphere:
    """Product quadrature for harmonic inner products and Eq. (1)."""

    def __init__(self):
        # Products in a matrix element have degree at most 12. Fourier sums
        # eliminate nonzero azimuthal frequencies before Gauss integration.
        z, wz = np.polynomial.legendre.leggauss(16)
        nphi = 32
        z, phi = np.broadcast_arrays(z[:, None], 2 * np.pi * np.arange(nphi) / nphi)
        z, phi = z.ravel(), phi.ravel()
        sin_theta = np.sqrt(1 - z*z)
        self.xyz = np.column_stack((sin_theta*np.cos(phi), sin_theta*np.sin(phi), z))
        weights = np.repeat(wz, nphi) * (2*np.pi/nphi)
        self.basis = {}
        self.project = {}
        for ell in range(1, 6):
            modes = [sph_harm_y(ell, 0, np.arccos(z), phi).real]
            for m in range(1, ell + 1):
                harmonic = np.sqrt(2) * sph_harm_y(ell, m, np.arccos(z), phi)
                modes.extend((harmonic.real, harmonic.imag))
            basis = np.column_stack(modes)  # m=0 first in each real multiplet
            self.basis[ell] = basis
            self.project[ell] = basis.T * weights
            np.testing.assert_allclose(self.project[ell] @ basis, np.eye(2*ell+1), atol=1e-13)

    def matrix(self, tensor):
        q = np.einsum("ni,ij,nj->n", self.xyz, tensor, self.xyz)
        h2, h4 = (self.basis[l] @ (self.project[l] @ (q*q)) for l in (2, 4))
        dipole = (-20*h2/21 + 5*h4/7)[:, None] * self.basis[1]
        oct3 = (15*h2/28 - 55*h4/126)[:, None] * self.basis[3]
        oct5 = (-57*h2/22 + 1235*h4/396)[:, None] * self.basis[3]
        return np.block([[self.project[3] @ dipole, self.project[3] @ oct3],
                         [np.zeros((11, 3)), self.project[5] @ oct5]])


def multiplicities(power):
    # Every weight multiset is one monomial of the symmetric power.
    counts = Counter(map(sum, combinations_with_replacement(range(-2, 3), power)))
    return {j: counts[j]-counts[j+1] for j in range(2*power+1) if counts[j] != counts[j+1]}


def closed_examples():
    # At fixed m, remove (1-z^2)^(m/2) cos(m phi) from both the input and
    # the output. The remaining Legendre derivatives have polynomial moments.
    z = sp.symbols("z", real=True)

    def projection(f, ell, m):
        p = sp.diff(sp.legendre(ell, z), z, m)
        weight = (1-z*z)**m
        integral = lambda a: sp.integrate(sp.expand(a), (z, -1, 1))
        return sp.factor(p * integral(p*f*weight)/integral(p*p*weight))

    q = sp.legendre(2, z)
    h2, h4 = (projection(q*q, ell, 0) for ell in (2, 4))
    tri3 = projection(15*h2/28 - 55*h4/126, 3, 3)
    tri5 = projection(-57*h2/22 + 1235*h4/396, 5, 3)
    tilt3 = projection(-20*h2/21 + 5*h4/7, 3, 1)
    norm = sp.pi * sp.integrate((1-z*z)*tilt3**2, (z, -1, 1))
    assert tri3 == -sp.Rational(1, 14)
    assert sp.expand(tri5 - 19*(1-9*z*z)/sp.Integer(44)) == 0
    assert sp.expand(tilt3 + (5*z*z-1)/7) == 0 and norm == 32*sp.pi/1029
    print(f"Triangle, O = sin(theta)^3 cos(3 phi): lambda_3/O = {tri3}, lambda_5/O = {tri5}")
    print(f"Tilted dipole, D = sin(beta) x: lambda_3/D = {tilt3}, lambda_5 = 0")
    print(f"Integral of lambda_3^2 = ({norm}) sin(beta)^2")


def main():
    sphere = Sphere()
    seed = 42
    sample = np.random.default_rng(seed).normal(size=(3, 3))
    sample = (sample + sample.T)/2
    sample -= np.eye(3) * np.trace(sample)/3
    cases = [("P2(z)", np.diag([-0.5, -0.5, 1]), 8),
             ("(x^2-y^2)/2", np.diag([0.5, -0.5, 0]), 10),
             (f"Random traceless symmetric Q (seed {seed})", sample, 10)]
    tolerance = 1e-10
    print("Real orthonormal harmonics, 18 rows x 10 columns; relative rank threshold 1e-10")
    for name, tensor, expected_rank in cases:
        matrix = sphere.matrix(tensor)
        _, singular, vt = np.linalg.svd(matrix, full_matrices=False)
        relative = singular/singular[0]
        rank = np.count_nonzero(relative > tolerance)
        assert rank == expected_rank
        print(f"{name}: " + ", ".join(f"{v:.3f}" for v in relative) + f"; rank {rank}")
        if rank == 8:
            # Compare subspaces, allowing arbitrary SVD rotations inside the kernel.
            target = np.eye(10)[[0, 3]]
            np.testing.assert_allclose(vt[rank:].T @ vt[rank:], target.T @ target, atol=1e-12)
            print("  kernel = span{(D=z, O=0), (D=0, O=P3(z))}")
    grid = np.arange(-120, 81)/40
    exceptions = []
    for t in grid:
        sv = np.linalg.svd(sphere.matrix(np.diag([1, t, -1-t])), compute_uv=False)
        rank = np.count_nonzero(sv > tolerance*sv[0])
        assert rank in (8, 10)
        if rank == 8:
            exceptions.append(float(t))
    assert exceptions == [-2, -0.5, 1]
    print(f"diag(1,t,-1-t): {len(grid)} points, -3 <= t <= 2, step 1/40; rank 8 at {exceptions}, rank 10 elsewhere")
    for power in (2, 3, 5):
        print(f"Sym^{power}(V2): {multiplicities(power)}")
    assert multiplicities(5)[4] == multiplicities(5)[6] == 2
    closed_examples()


if __name__ == "__main__":
    main()
