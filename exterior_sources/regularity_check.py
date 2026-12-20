"""Exact checks of the full-sphere witness and its level-four tensor coefficients.

Run from any directory with Python and SymPy, e.g. python -B regularity_check.py.
The only input used is the stored independent 4-D solver export, read at the end.
"""
from pathlib import Path
import json

import sympy as s


x, y, z = axes = s.symbols("x y z", real=True)
squared_radius = x**2 + y**2 + z**2
R = s.Rational


def project(polynomial, degree, ell):
    """Spectral projector of the round Laplacian on homogeneous polynomials."""
    result = s.expand(polynomial)
    for j in range(degree % 2, degree + 1, 2):
        if j == ell:
            continue
        angular_laplacian = (
            squared_radius * sum(s.diff(result, a, 2) for a in axes)
            - degree * (degree + 1) * result
        )
        result = s.expand(
            (angular_laplacian + j * (j + 1) * result)
            / (j * (j + 1) - ell * (ell + 1))
        )
    return result


def solid_zonal(ell):
    """Homogeneous solid harmonic with value P_ell(z) on the sphere."""
    return sum(
        c * z**p * squared_radius**((ell - p)//2)
        for ((p,), c) in s.Poly(s.legendre(ell, z), z).terms()
    )


def witness():
    q = (x**2 - y**2)/2
    h2 = project(q**2, 4, 2)
    h4 = project(q**2, 4, 4)
    octupole = solid_zonal(3)
    p3 = project(octupole * (R(15, 28)*h2 - R(55, 126)*h4), 7, 3)
    p5 = project(octupole * (-R(57, 22)*h2 + R(1235, 396)*h4), 7, 5)
    p3 = s.cancel(p3 / squared_radius**2)
    p5 = s.cancel(p5 / squared_radius)
    tesseral = z*(x**4 - 6*x**2*y**2 + y**4)
    assert s.expand(p3 + solid_zonal(3)/63) == 0
    assert s.expand(p5 - R(95, 693)*solid_zonal(5) + R(95, 264)*tesseral) == 0
    assert all(s.expand(sum(s.diff(p, a, 2) for a in axes)) == 0 for p in (p3, p5))
    north = {x: 0, y: 0, z: 1}
    assert -20 * (p3 + p5).subs(north) == -R(80, 33)
    print("lambda3 = -P3(z)/63")
    print("lambda5 = 95 P5(z)/693 - (95/264) z Re[(x+i y)^4]")
    print("F^2 log coefficient at the north pole =", -20*(p3+p5).subs(north))
    return p3, p5


def exported_tensor_check(p3, p5):
    """Recover all nine GNC coefficients and compare as rational functions."""
    u, w = s.symbols("u w")
    den = 1 + u*w
    chart = {x: (u+w)/den, y: (u-w)/(s.I*den), z: (1-u*w)/den}
    lam3, lam5 = [s.cancel(p.subs(chart)) for p in (p3, p5)]
    alpha = -lam3/3 + lam5/6
    h = 2*alpha
    b = 5*lam3/12 + lam5/6
    result = {"F": -2*lam3 + lam5, "a": lam3 + lam5, "gzw": s.Integer(0)}
    for name, coordinate, other in (("z", u, w), ("w", w, u)):
        result["g"+2*name] = s.diff(alpha, coordinate, 2) + (
            2*other/den*s.diff(alpha, coordinate)
        )
        result["H"+name] = s.diff(h, coordinate)
        result["B"+name] = s.diff(b, coordinate)
    path = Path(__file__).resolve().parents[1] / "non_axisymmetric" / "implementation_b" / "solution_examplenum.json"
    logs = json.loads(path.read_text(encoding="utf-8"))["log"]
    for name, value in result.items():
        row = logs[name]
        saved = s.sympify(row["p"], locals={"z": u, "w": w}) / den**row["K"]
        assert s.cancel(value - saved) == 0, name
    print("All 9 rational functions match the independent 4-D tensor solver export.")
    # An explicit generic point witnessing the sharp field and curvature classes.
    point = {u: R(1, 3), w: R(1, 3)}
    force = s.factor((4*result["Bz"]).subs(point))
    tide = s.factor((-6*result["gzz"]).subs(point))
    assert force and tide
    print("At u=w=1/3, [r^3 log r] F_ru =", force)
    print("At u=w=1/3, [r^2 log r] R_ruru =", tide)


def full_throat_equations(ell):
    """Direct linearisation of all four-dimensional field equations.

    On AdS2 x S2 use (v,r,mu=cos(theta),phi), so sqrt(-det g)=1.
    Rotations span each irreducible harmonic multiplet from the zonal check.
    The coefficient of the *highest log* obeys precisely this homogeneous system.
    """
    v, r, mu, phi = coordinates = s.symbols("v r mu phi", real=True)
    n = 4
    shape = s.legendre(ell, mu)
    factor = 1 - mu**2
    angular = s.diag(1/factor, factor)
    g = s.diag(0, 0, 1/factor, factor)
    g[0, 0], g[0, 1], g[1, 0] = -r**2, 1, 1
    inverse = g.inv()
    (f, h, b, shear) = {
        3: (-2, -R(2, 3), R(5, 12), -R(1, 3)),
        5: (1, R(1, 3), R(1, 6), R(1, 6)),
    }[ell]
    # In polar coordinates the trace-free Hessian satisfies T_mumu=P''/2.
    tf_hessian = s.diag(s.diff(shape, mu, 2)/2, -factor**2*s.diff(shape, mu, 2)/2)
    assert s.factor(s.trace(angular.inv()*tf_hessian)) == 0
    metric = s.zeros(4)
    metric[0, 0] = f * r**(n+2) * shape
    metric[0, 2] = metric[2, 0] = h * r**(n+1) * s.diff(shape, mu)
    metric[2:4, 2:4] = shear * r**n * tf_hessian
    # d(Phi dv + B) uses F_rv positive.
    background_em = s.zeros(4)
    background_em[1, 0], background_em[0, 1] = 1, -1
    A = [r**(n+1)*shape, 0, b*r**n*s.diff(shape, mu), 0]
    field = s.Matrix(4, 4, lambda i,j: s.diff(A[j], coordinates[i])
                     - s.diff(A[i], coordinates[j]))
    assert s.factor(s.trace(inverse*metric)) == 0
    inv_var = -inverse*metric*inverse
    dimension = range(4)

    def gamma(inv, cov, a, i, j):
        return sum(inv[a,k]*(s.diff(cov[k,j], coordinates[i]) +
                            s.diff(cov[k,i], coordinates[j]) -
                            s.diff(cov[i,j], coordinates[k]))
                   for k in dimension if inv[a,k] != 0)/2

    tuples = [(a, i, j) for a in dimension for i in dimension for j in dimension]
    christoffel = {(a,i,j): s.factor(gamma(inverse,g,a,i,j)) for a,i,j in tuples}
    connection = {(a,i,j): s.factor(gamma(inv_var,g,a,i,j) + gamma(inverse,metric,a,i,j))
                  for a,i,j in tuples}
    f_up = inverse*background_em*inverse
    f_up_var = inverse*field*inverse + inv_var*background_em*inverse + inverse*background_em*inv_var
    em_sq = sum(background_em[i,j]*f_up[i,j] for i in dimension for j in dimension)
    em_var = s.factor(sum(background_em[i,j]*f_up_var[i,j] + field[i,j]*f_up[i,j]
                          for i in dimension for j in dimension))
    assert s.expand(em_var + 20*r**4*shape) == 0
    assert all(s.factor(sum(s.diff(f_up_var[i,j], coordinates[i])
                            for i in dimension)) == 0 for j in dimension)
    stress = 2*(field*inverse*background_em.T + background_em*inverse*field.T +
                background_em*inv_var*background_em.T - metric*em_sq/4 - g*em_var/4)
    for i in dimension:
        for j in range(i, 4):
            ricci = sum(s.diff(connection[k,i,j], coordinates[k])
                        - s.diff(connection[k,i,k], coordinates[j]) for k in dimension)
            ricci += sum(connection[k,k,m]*christoffel[m,i,j]
                         + christoffel[k,k,m]*connection[m,i,j]
                         - connection[k,j,m]*christoffel[m,i,k]
                         - christoffel[k,j,m]*connection[m,i,k]
                         for k in dimension for m in dimension)
            assert s.factor(ricci-stress[i,j]) == 0, (ell,i,j)
    # Direct linear R^v_{mu r mu} = R_{r mu r mu}, checked independently
    # of the exact radial Gauss identity, and valid for any 0<r and |mu|<1.
    r_x_rx = (s.diff(connection[0,2,2], r)-s.diff(connection[0,1,2], mu)
              + sum(connection[0,1,m]*christoffel[m,2,2]
                    + christoffel[0,1,m]*connection[m,2,2]
                    - connection[0,2,m]*christoffel[m,1,2]
                    - christoffel[0,2,m]*connection[m,1,2] for m in dimension))
    assert s.factor(r_x_rx + 6*shear*r**2*tf_hessian[0,0]) == 0
    assert s.factor(field[1,2] - 4*b*r**3*s.diff(shape,mu)) == 0
    print(f"ell={ell}: all 10 Einstein + 4 Maxwell residuals identically zero;",
          "R_r mu r mu, F_r mu and F^2 agree.")


if __name__ == "__main__":
    amplitudes = witness()
    exported_tensor_check(*amplitudes)
    for ell in (3, 5):
        full_throat_equations(ell)
    print("PASS")
