"""Independent numerical throat check from the unreduced 4D action.

Use coordinates (t, log rho, cos theta, phi). Form Christoffel symbols of
the first kind and contract the full coordinate Riemann tensor. Radial waves
with weights c and -1-c pair to a constant density in log rho, so boundary
terms from a variation integrate out. The scalar harmonic is axisymmetric
without loss of generality on the round sphere. No reduced-action matrices
or analytic roots beyond the points under test are imported.

Run with Python and NumPy. Numbers are finite-difference checks.
"""

from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss


def mixed_hessian(ell, c, a, d, step=0.0002, points=24):
    mu, weights = leggauss(points)
    weights = weights * (2 * ell + 1) / 2
    sphere = 1 - mu**2
    harmonic = Legendre.basis(ell)
    value = harmonic(mu)
    first = harmonic.deriv()(mu)
    second = harmonic.deriv(2)(mu)
    dual = -1-c
    v1, v2 = 1+2*(a+d), 1-2*a
    fields = [0, 1, 3] if ell == 1 else [0, 1, 2, 3]
    rows, columns = np.meshgrid(fields, fields, indexing="ij")
    # Broadcast all Hessian entries and both signs of the real step together.
    left = (columns.ravel()[:, None] == np.arange(4)).astype(float)
    right = (rows.ravel()[:, None] == np.arange(4)).astype(float)
    left = np.repeat(left, 2, axis=0) * (1j * step)
    right = np.repeat(right, 2, axis=0) * np.tile([step,-step],len(rows.ravel()))[:,None]

    def wave(radial_order, angular):
        return (c**radial_order*left + dual**radial_order*right)[:, :, None] * angular

    field = wave(0, value)
    fx, fy = wave(1, value), wave(0, first)
    fxx, fxy, fyy = wave(2, value), wave(1, first), wave(0, second)
    shape = np.stack([-v1+0*mu, v1+0*mu, v2/sphere, v2*sphere], axis=0)
    # Log metric derivatives. The two sphere components have the same tide w.
    ids = [0, 1, 2, 2]
    metric = np.exp(2*field[:, ids]) * shape
    lx, ly = 2*fx[:, ids], 2*fy[:, ids]
    lxx, lxy, lyy = 2*fxx[:, ids], 2*fxy[:, ids], 2*fyy[:, ids]
    lx[:,0] += 2
    ly[:,2] += 2*mu/sphere
    ly[:,3] -= 2*mu/sphere
    lyy[:,2] += 2*(1+mu**2)/sphere**2
    lyy[:,3] -= 2*(1+mu**2)/sphere**2
    derivatives = {1: metric*lx, 2: metric*ly}
    second_derivatives = {(1,1):metric*(lxx+lx*lx), (1,2):metric*(lxy+lx*ly),
                          (2,1):metric*(lxy+lx*ly), (2,2):metric*(lyy+ly*ly)}

    def dg(i, j):
        return derivatives[j][:,i] if j in derivatives else 0

    def d2g(i, j, k):
        derivative = second_derivatives.get((j,k))
        return derivative[:,i] if derivative is not None else 0

    def christoffel(m, i, j):
        return ((dg(i,j) if m == i else 0) + (dg(j,i) if m == j else 0)
                - (dg(i,m) if i == j else 0)) / 2

    def riemann(i,j,k,l):
        differential = ((d2g(i,j,k) if i == l else 0) + (d2g(j,i,l) if j == k else 0)
                        - (d2g(i,j,l) if i == k else 0) - (d2g(j,i,k) if j == l else 0))/2
        quadratic = sum((christoffel(m,i,l)*christoffel(m,j,k)
                         -christoffel(m,i,k)*christoffel(m,j,l))/metric[:,m] for m in range(4))
        return differential + quadratic

    scalar = sum(2*riemann(i,j,i,j)/(metric[:,i]*metric[:,j])
                 for i,j in combinations(range(4), 2))
    electric = {1:1+field[:,3]+fx[:,3], 2:fy[:,3]}
    up = {i: electric[i]/(metric[:,0]*metric[:,i]) for i in electric}
    fsquared = 2*sum(up[i]*electric[i] for i in electric)
    nonminimal = 4*sum(riemann(0,i,0,j)*up[i]*up[j] for i in up for j in up)
    density = np.sqrt(-np.prod(metric,axis=1))*(scalar - fsquared + a*fsquared**2 + d*nonminimal)
    integral = np.sum(density*weights,axis=1).reshape(len(fields),len(fields),2)
    return (integral[:,:,0].imag-integral[:,:,1].imag)/(2*step**2)


def matrix(ell, c, a, d):
    # Cancel leading finite-amplitude truncation of the bilinear derivative.
    return (4*mixed_hessian(ell,c,a,d,0.0001)-mixed_hessian(ell,c,a,d,0.0002))/3


def odd_derivative(fun, step):
    coarse = (fun(step)-fun(-step))/(2*step)
    fine = (fun(step/2)-fun(-step/2))/step
    return (4*fine-coarse)/3


def shifts(ell, c):
    m0 = matrix(ell,c,0,0)
    u, singular, vh = np.linalg.svd(m0)
    left, right = u[:,-1], vh[-1]
    dc = odd_derivative(lambda t:matrix(ell,c+t,0,0),0.004)
    da = odd_derivative(lambda t:matrix(ell,c,t,0),0.002)
    dd = odd_derivative(lambda t:matrix(ell,c,0,t),0.002)
    denominator = left @ dc @ right
    return singular[-1]/singular[0], -(left@da@right)/denominator, -(left@dd@right)/denominator


if __name__ == "__main__":
    lines = ["4D coordinate Riemann-action check, 24-point Gauss-Legendre quadrature.",
             "Finite differences in real/imaginary mode amplitudes and Wilson coefficients; radius q=1.",
             "ell c    GR relative smallest singular value     dc/da               dc/dd"]
    for l,c in [(2,1),(1,2),(3,2),(3,4),(5,4)]:
        relative, da, dd = shifts(l,c)
        assert relative < 2e-9 and max(abs(da),abs(dd)) < 2e-6, (l,c,relative,da,dd)
        lines.append(f" {l}  {c}       {relative:14.6e}                 {da:+.6e}       {dd:+.6e}")
    output = "\n".join(lines)+"\n"
    print(output,end="")
    Path(__file__).with_name("polar_tensor_numeric_output.txt").write_text(output,encoding="utf-8")
