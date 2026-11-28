"""Exact STF decomposition and a Newtonian source illustration on the unit sphere."""
import sympy as sp

x, y, z = xyz = sp.symbols("x y z")
radius2 = x*x + y*y + z*z


def laplacian(poly):
    return sum(sp.diff(poly, coord, 2) for coord in xyz)


def harmonic_top(poly, degree):
    """Harmonic part of a degree-d homogeneous Cartesian polynomial."""
    projected = poly
    for order in range(1, degree // 2 + 1):
        poly = laplacian(poly)
        denom = 2**order * sp.factorial(order) * sp.prod(
            2*degree - 2*j + 1 for j in range(1, order + 1)
        )
        projected += (-radius2)**order * poly / denom
    projected = sp.expand(projected)
    assert sp.expand(laplacian(projected)) == 0
    return projected


def project(poly, degree, target):
    """Coefficient multiplying r^(degree-target) in the solid-harmonic expansion."""
    order, parity = divmod(degree-target, 2)
    assert parity == 0 and order >= 0
    for step in range(order):
        poly = laplacian(poly)
    denom = 2**order * sp.factorial(order) * sp.prod(
        2*target + 2*j + 3 for j in range(order)
    )
    return sp.factor(harmonic_top(poly, target) / denom)


q = (x*x - y*y)/2
o = x*y*z
h2 = project(q*q, 4, 2)
h4 = project(q*q, 4, 4)
lam3 = sp.factor(15*project(o*h2, 5, 3)/28 - 55*project(o*h4, 7, 3)/126)
lam5 = sp.factor(-57*project(o*h2, 5, 5)/22 + 1235*project(o*h4, 7, 5)/396)
assert project(q*o, 5, 1) == 0
assert sp.expand(lam3 - o/63) == 0
assert sp.expand(lam5 + 19*o*(x*x+y*y-2*z*z)/99) == 0
print("D2 force witness")
print("H2 =", h2, "H4 =", h4)
print("lambda3 =", lam3, "lambda5 =", lam5)
print("F^2 log at (1,1,1)/sqrt(3) =",
      sp.simplify((-20*(lam3+lam5)).subs(dict.fromkeys(xyz, 1/sp.sqrt(3)))))

# Legendre addition theorem for neutral Newtonian bodies on a sphere of radius L.
# Table contains -L^(ell+1) times the radial-power-stripped Newtonian moment.
m, d, t = sp.symbols("m d t")
axis = [(coord, mass) for coord, mass in zip(xyz, (m+d, m-d, m))]
tetra = [(x+y+z)/sp.sqrt(3), (x-y-z)/sp.sqrt(3),
         (-x+y-z)/sp.sqrt(3), (-x-y+z)/sp.sqrt(3)]
expected = [0, 3*d*(x*x-y*y), 20*t*x*y*z/sp.sqrt(3)]
for ell in (1, 2, 3):
    axis_pair = sum(mass*(sp.legendre(ell, a)+sp.legendre(ell, -a))
                    for a, mass in axis)
    tetrahed = sum(t*sp.legendre(ell, a) for a in tetra)
    moment = sp.expand(axis_pair + tetrahed)
    sphere_residual = sp.rem(moment-expected[ell-1], radius2-1, x)
    assert sp.simplify(sphere_residual) == 0
    print(f"ell {ell}, scaled Newtonian moment =", expected[ell-1])
print("All independent polynomial checks passed.")
