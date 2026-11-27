"""Exact near-horizon Frobenius calculation. Run with python -B weyl_series.py.

H=e^U/R, V=A_t/R, x=cos(theta), tau=log(R). The indicial matrix acts
on (H,V). In the formulas below d means R d/dR, including d(tau)=1.
All polynomials live over QQ. Only R weights 0 through 3 are retained.
The second script imports the solution coefficients, not these equations.
"""

from functools import lru_cache
from pathlib import Path

import sympy as sp
from sympy.polys.ring_series import rs_mul
from sympy.polys.rings import ring
from sympy.printing.mathematica import mathematica_code


OUT = Path(__file__).resolve().parent
ORDER = 3
K, R, x, tau, a, b, s, g3, g4 = ring("R,x,tau,a,b,s,g3,g4", sp.QQ)
one, zero = K.one, K.zero
q = 1 - x**2

REDUCTION = """Field equations and Weyl reduction
Varying A and psi gives div(f F)=0 and 4 Box(psi)=f' F^2.
Trace reversal of the metric variation gives
  Ric_ij=2 psi_i psi_j+2 f (F_ik F_j^k-g_ij F^2/4).
Use A_t=Phi=R V, U=log(N)=log(R H), cylindrical rho=R sin(theta),
z=R cos(theta) and ds^2=-N^2dt^2+N^-2[e^(2k)(drho^2+dz^2)+rho^2dphi^2]. On the Weyl plane,
sqrt(-g) g^ab=rho delta^ab and Ric_tt=N^4 exp(-2k) Delta U.
The flat axisymmetric Laplacian Delta and gradient therefore give
  Delta U = f |grad Phi|^2/N^2,
  div(f grad Phi/N^2) = 0,
  Delta psi = -f' |grad Phi|^2/(2 N^2).
The remaining Einstein equations give k_rho=rho(S_rhorho-S_zz) and
k_z=2 rho S_rhoz, S_ij=U_i U_j+psi_i psi_j-f Phi_i Phi_j/N^2.
The integration constant is fixed by elementary flatness on the axis.

Linear indicial calculation
Write D=R d/dR, L=d/dx[(1-x^2)d/dx], A0=D(D+1)+L=R^2 Delta.
The electric throat has H=V=1, k=psi=0, F^2=-2. With f''(0)=-2 beta,
A0 psi=beta psi, so c=(-1 +/- sqrt((2 ell+1)^2+4 beta))/2, ell>=0.
The spherical choice c=1 gives beta=2. At c=2,3 the scalar would
require ell(ell+1)=4,10 respectively, both impossible.
Linearize the first two Weyl equations in h=H-1 and v=V-1:
  (A0+2)h-2(D+1)v=0,   A0 v-2D h=0.
For R^c P_ell, define d=c(c+1)-ell(ell+1). Then
  M_ell(c)={{d+2,-2(c+1)},{-2c,d}},
  det M=(c-ell-1)(c-ell+1)(c+ell)(c+ell+2).
At c=ell+1 the vector is (1,1), the Majumdar-Papapetrou branch:
adding R^ell P_ell to the harmonic N^{-1} gives this relative weight.
It includes the RN embedding monopole. At c=ell-1 the vector is
(1,-c/(c+1)) for ell>=2. At ell=0 the c=-1 potential is a constant
gauge shift, and c=0 changes the charge/scale. At ell=1 the formal
c=0 non-MP mode h=A x gives k_x=2A, incompatible with two regular
axes unless A=0. Singular branches are excluded at the fixed horizon.
Staticity sets the linear Poynting flux to zero: any magnetic perturbation
must be parallel to the background electric field. The source-free magnetic
equations then permit just a monopole charge, fixed to zero here.
For ell>=2 the four linear powers also follow from K=R^2 H on the throat
in Porfyriadis's notation,
Eqs. (23)-(27). [Linear electrovac solution](https://arxiv.org/html/1805.12409)

Cubic Frobenius calculation
Second-order products are even in x, whereas the weight-two electric
resonances have ell=1,3. The second-order series is therefore analytic.
At weight three write (H,V)_ell=R^3(u+lambda v log R), M v=0, with
constant vector u. If w M=0 and S is minus the residual of
the lower weights, M u+lambda M' v=S. Thus lambda=w.S/(w.M'.v).
Both simple resonances are tested below. At each resonance the free
nonlogarithmic H coefficient is set to zero. All coefficients are in
series.wl, including the nonresonant scalar and the angular metric.
"""

AFFINE_ARGUMENT = """Why the Weyl coefficient survives the affine pullback
The first-order constraint gives k1=-3a(1-x^2). In exact Weyl fields,
  F^2=-2 exp(-2k) [(V+DV)^2+(1-x^2) V_x^2].
The only log eigenvector has H_log=V_log, so it drops out of the
linearized k constraint. Its weight-three contribution to F^2 is
-4(3+1)V_log P2. The absolute potential Phi starts its log at R^4.
For an ingoing null coordinate v_null=t+T, put Y=R^2 T_R. The eikonal
is Y^2+R^2(1-x^2) T_x^2=exp(2k)/H^4. Its first optical coefficient
k1-2H1 is constant, so the logarithm in T at order R^0 has zero angular
gradient. On a round cut T_x=O(R), with its first possible log at R^2.
The unit-energy null normal grad(v_null) gives
  dx/dR=(1-x^2) T_x/Y,   dr/dR=exp(2k)/(H^2 Y).
Thus r=R+r2 R^2+r3 R^3+..., x=X+x2 R^2+O(R^3 |log R|), with
log-free r2,r3,x2. F^2 at R=0 is constant and psi starts at sR.
The affine P2 cubic log is consequently the Weyl coefficient itself.
Under r_new=lambda r, the cubic log coefficient and the product of
the linear tide with psi_1^2 both scale by lambda^(-3).

Scope and reproduction
The calculation is a local exterior expansion at fixed horizon charge.
A smooth coupling is assumed. The arbitrary Taylor terms g3,g4 change
analytic coefficients. A merely big-O remainder can also contain an
explicit nonsmooth term such as psi^4 log|psi|, which can force a
nonresonant scalar log. No asymptotic boundary condition is used.
Run python -B weyl_series.py, then wolframscript -file verify_4d.wl
in this directory. The second script builds the four-dimensional
Christoffel symbols from the metric, checks every independent field
equation and carries F^2 to an affine chart on a round horizon cut."""


def mul(*factors):
    result = one
    for factor in factors:
        result = rs_mul(result, factor, R, ORDER + 1)
    return result


def d(field):
    return R * field.diff(R) + field.diff(tau)


def lap(field):
    """R^2 times the flat axisymmetric Laplacian."""
    return d(d(field) + field) + (q * field.diff(x)).diff(x)


def coupling(psi):
    square = mul(psi, psi)
    cube = mul(square, psi)
    return 1 - 2*square + g3*cube, -4*psi + 3*g3*square + 4*g4*cube


def electric_energy(V):
    w = V + d(V)
    return mul(w, w) + q * mul(V.diff(x), V.diff(x))


def equations(H, V, psi):
    """Einstein tt, Maxwell t and scalar equations, cleared of H and f."""
    f, fp = coupling(psi)
    energy = electric_energy(V)
    w = V + d(V)

    def along_electric(field):
        return mul(d(field), w) + q * mul(field.diff(x), V.diff(x))

    einstein = (mul(H, H) + mul(H, lap(H)) - mul(d(H), d(H))
                - q*mul(H.diff(x), H.diff(x)) - mul(f, energy))
    maxwell = (mul(H, f, lap(V)) - 2*mul(f, along_electric(H))
               + mul(H, fp, along_electric(psi)))
    scalar = mul(H, H, lap(psi)) + mul(fp, energy)/2
    return einstein, maxwell, scalar


@lru_cache(None)
def legendre(ell):
    return K.from_expr(sp.legendre(ell, x.as_expr()))


def multipoles(poly):
    """Exact expansion in P_ell, by triangular elimination in x."""
    out = {}
    while poly:
        ell = int(poly.degree(x))
        basis = legendre(ell)
        coefficient = poly.coeff_wrt(x, ell) / basis.coeff_wrt(x, ell)
        out[ell] = coefficient
        poly = poly - coefficient*basis
    return out


def matrix(n, ell):
    delta = n*(n+1) - ell*(ell+1)
    return sp.Matrix([[delta+2, -2*(n+1)], [-2*n, delta]])


def solve_em(n, ell, source, diagnostics):
    M = matrix(n, ell)
    if M.det():
        return M.inv()*source, sp.zeros(2, 1)

    right = M.nullspace()[0]
    right = right / right[0]  # unit log amplitude in H
    left = M.T.nullspace()[0]
    left = left * sp.ilcm(*(sp.denom(v) for v in left))
    left = left * sp.sign(left[0])
    derivative = sp.Matrix([[2*n+1, -2], [-2, 2*n+1]])
    projection = sp.factor(left.dot(source))
    normalization = left.dot(derivative*right)
    log = right * projection/normalization
    remainder = source - derivative*log
    # Set the free analytic H coefficient to zero in the resonant channel.
    regular = sp.Matrix([0, sp.expand(remainder[0]/M[0, 1])])
    assert (M*regular + derivative*log - source).applyfunc(sp.expand).is_zero_matrix
    diagnostics.append((n, ell, left, right, source, projection, normalization))
    return regular, log


def solve_fields():
    P2 = legendre(2)
    H = 1 + R*(b + a*P2)
    V = 1 + R*(b - a*P2/2)
    psi = R*s
    diagnostics = []
    for n in (2, 3):
        sources = [multipoles(-eq.coeff_wrt(R, n)) for eq in equations(H, V, psi)]
        for ell in range(0, 2*n + 1, 2):
            rhs = [terms.get(ell, zero).as_expr() for terms in sources]
            regular, log = solve_em(n, ell, sp.Matrix(rhs[:2]), diagnostics)
            scalar_indicial = n*(n+1) - ell*(ell+1) - 2
            assert scalar_indicial != 0
            mode = R**n * legendre(ell)
            H += mode * (K.from_expr(regular[0]) + tau*K.from_expr(log[0]))
            V += mode * (K.from_expr(regular[1]) + tau*K.from_expr(log[1]))
            psi += mode * K.from_expr(rhs[2]/scalar_indicial)
    assert equations(H, V, psi) == (zero, zero, zero)
    return H, V, psi, diagnostics


def quadrature(H, V, psi):
    """Integrate the Weyl radial constraint. Check its angular partner."""
    f, _ = coupling(psi)
    h = H-1
    inv_h2 = 1 - 2*h + 3*mul(h, h) - 4*mul(h, h, h)

    def stress(form):
        gravity = form(H + d(H), H.diff(x))
        electric = form(V + d(V), V.diff(x))
        scalar = form(d(psi), psi.diff(x))
        return mul(inv_h2, gravity - mul(f, electric)) + scalar

    radial = q*stress(lambda z, w: mul(z, z) - q*mul(w, w) - 2*x*mul(z, w))
    angular = stress(lambda z, w: x*(mul(z, z) - q*mul(w, w)) + 2*q*mul(z, w))
    k = zero
    for n in range(1, ORDER+1):
        term = radial.coeff_wrt(R, n)/n
        while term:
            k += R**n*term
            term = -term.diff(tau)/n
    assert d(k) == radial and k.diff(x) == angular
    assert not k.subs(x, 1) and not k.subs(x, -1)
    return k


def harmonic_rows(field):
    for n in range(ORDER+1):
        for ell, coefficient in sorted(multipoles(field.coeff_wrt(R, n)).items()):
            analytic = coefficient.coeff_wrt(tau, 0)
            log = coefficient.coeff_wrt(tau, 1)
            assert analytic + tau*log == coefficient
            yield n, ell, sp.factor(analytic.as_expr()), sp.factor(log.as_expr())


def export_wolfram(fields):
    data = []
    for name, field in fields.items():
        rows = ["{" + ", ".join(map(mathematica_code, row)) + "}"
                for row in harmonic_rows(field)]
        data.append('  "' + name + '" -> {\n    ' + ",\n    ".join(rows) + "\n  }")
    header = "(* Produced by weyl_series.py. Rows: {n, ell, analytic, log}. *)\n"
    (OUT/"series.wl").write_text(header + "<|\n" + ",\n".join(data) + "\n|>\n",
                                 encoding="utf-8")


def main():
    H, V, psi, diagnostics = solve_fields()
    k = quadrature(H, V, psi)
    exp_minus_2k = 1 - 2*k + 2*mul(k, k) - 4*mul(k, k, k)/3
    F2 = -2*mul(exp_minus_2k, electric_energy(V))
    fields = {"H": H, "V": V, "psi": psi, "k": k}
    export_wolfram(fields)
    lines = [
        "Exact Weyl recursion (R>0, tau=log(R), P_l(1)=1, Q=M=1).",
        "f=1-2 psi^2+g3 psi^3+g4 psi^4+... . All symbols are formal reals.",
        "H=e^U/R, V=A_t/R. H1=b+a P2, V1=b-a P2/2, psi1=s.",
        "b=-1-a holds the RN monopole fixed. b is independent during the solve.",
        "",
        REDUCTION,
        "Sources below are minus the nonlinear residual; right null vectors have H=1.",
    ]
    for n, ell, left, right, source, proj, norm in diagnostics:
        lines.extend([
            f"n={n}, l={ell}: left={list(left)}, right={list(right)}",
            f"  source = {tuple(map(sp.factor, source))}",
            f"  left.source = {proj}; left.M'.right = {norm}; H_log = {proj/norm}",
        ])
    for name, field in fields.items():
        lines.append(f"{name} at weight 2, (ell, analytic): "
                     + str([(l, coeff) for n,l,coeff,_ in harmonic_rows(field) if n == 2]))
        lines.append(f"{name} logs at all weights, (n, ell, coefficient): "
                     + str([(n,l,log) for n,l,_,log in harmonic_rows(field) if log]))
    first = multipoles(F2.coeff_wrt(R, 1))
    cubic_log = multipoles(F2.coeff_wrt(R, 3).coeff_wrt(tau, 1))
    optical_first = k.coeff_wrt(R, 1) - 2*H.coeff_wrt(R, 1)
    assert not optical_first.diff(x)
    assert not F2.coeff_wrt(R, 1).diff(tau) and not F2.coeff_wrt(R, 2).diff(tau)
    lines.extend([
        f"k1-2 H1 = {optical_first.as_expr()}",
        f"F^2 at weight 1 = {[(l,sp.factor(v.as_expr())) for l,v in sorted(first.items())]}",
        f"F^2 at weight 3, log = {[(l,v.as_expr()) for l,v in sorted(cubic_log.items())]}",
    ])
    for ell in (2, 4):
        result = cubic_log.get(ell, zero).as_expr() / (first[2]*s**2).as_expr()
        lines.append(f"ratio l={ell}, using first-order P2 tide = {sp.cancel(result)}")
    lines.append("All three reduced equations, both k constraints, both axes: exact zero through weight 3.")
    lines.extend(["", AFFINE_ARGUMENT])
    report = "\n".join(lines) + "\n"
    (OUT/"weyl_output.txt").write_text(report, encoding="utf-8")
    print(report, end="")


if __name__ == "__main__":
    main()
