"""
Gauge-invariant ratio for the f(psi) F^2 control (f = 1 - 2 psi^2, action R - f F^2 - 2 (d psi)^2):
    kappa_F = [F^2]_{r^3 log r, P_2} / ( [F^2]_{r^1, P_2} * psi_1^2 ),
F^2 = F_{mu nu} F^{mu nu} in the GNC of gnc_series.py, psi = psi_1 r + O(r^2).

The fields contain  lambda * r^3 log r * k3  with k3 the level-3 MP-type l=2 kernel vector and
lambda = -(8/5) a psi_1^2 (out_control_fF2_N3.txt), and  a * r * k1  with k1 the level-1 non-MP l=2
kernel vector.  F^2 is a scalar, so to the orders needed
    [F^2]_{r^3 log r} = lambda * dF2[k3],      [F^2]_{r^1, tide} = a * dF2[k1],
where dF2[k] is the linearisation of F^2 about AdS2 x S2 on r^n k.  Hence
    kappa_F = -(8/5) * dF2[k3]_{P_2} / dF2[k1]_{P_2}.
The run below recomputes lambda and the kernel vectors, so nothing is typed in by hand.
"""
import sympy as sp
from sympy import QQ, ring
import gnc_series as G

# make field_equations remember F^2
src = open(G.__file__).read()
assert "field_equations.F2 = F2" in src, "gnc_series.py must stash F2 (see patch4)"

G.SCALAR = True
G.FUN = G.FUN + ["S"]
G.NPAR = 3
G.FQUAD = QQ(-2)

out = open("out_kappaF.txt", "w")


def log(s):
    print(s, flush=True); out.write(s+"\n")


fs, lam, (R, xg, Jg) = G.run(3, verbose=False, tag="f F^2 control, for kappa_F")
gens = {str(g): g for g in R.gens}
lam3 = lam[3][0].as_expr()
log(f"lambda (coefficient of r^3 log r on kernel vector q3_1) = {lam3}")

X = sp.Symbol("x")


def kernel_vector(n, which):
    """coefficient functions of the level-n solution multiplying the free parameter q{n}_{which}"""
    p = gens[f"q{n}_{which}"]
    pi = R.gens.index(p)
    vec = {}
    for f in ["F", "H", "P", "Q", "a", "B", "S"]:
        e = fs[f][n]
        d = {}
        for m, c in e.terms():
            if m[pi] == 1 and sum(m[2:]) == 1:
                mm = list(m); mm[pi] = 0
                d[tuple(mm)] = c
        vec[f] = R.from_dict(d).as_expr() if d else sp.Integer(0)
    return vec


def dF2(n, vec):
    """linearised F^2 on r^n * vec, as a function of x"""
    R2, x, J, e = ring(["x", "J", "e"], QQ)
    k = G.Ctx(R2, x, J, n+3)
    k.lin = True

    def mk(c0, expr):
        s = G.Ser(k)
        s.c = [R2(c0)] + [R2.zero]*k.N
        s.c[n] = s.c[n] + e*R2(sp.Poly(expr, X).as_expr().subs(X, sp.Symbol("x")))
        return s
    F = mk(-1, vec["F"]); H = mk(0, vec["H"]); P = mk(1, vec["P"]); Q = mk(1, vec["Q"])
    a = mk(1, vec["a"]); B = mk(0, vec["B"]); S = mk(0, vec["S"])
    G.field_equations(k, F, H, P, Q, a, B, S)
    F2 = G.field_equations.F2
    assert F2.c[0] == -2, F2.c[0]
    for j in range(1, k.N+1):
        if j != n:
            assert all(sum(m[2:]) != 1 for m in F2.c[j].keys()), "linear term at unexpected power"
    ex = F2.c[n].as_expr().subs({sp.Symbol("J"): 1/(1-X**2), sp.Symbol("x"): X})
    ex = sp.cancel(sp.diff(ex, sp.Symbol("e")))
    return sp.Poly(ex, X)


def legendre_coeffs(poly):
    cs = {}
    for l in range(poly.degree()+1):
        c = sp.Rational(2*l+1, 2)*sp.integrate(poly.as_expr()*sp.legendre(l, X), (X, -1, 1))
        if c != 0:
            cs[l] = c
    return cs


k1 = kernel_vector(1, 2)
k3 = kernel_vector(3, 1)
log(f"k1 (level 1, non-MP l=2) = {k1}")
log(f"k3 (level 3, MP-type l=2) = {k3}")
d1 = dF2(1, k1); d3 = dF2(3, k3)
c1 = legendre_coeffs(d1); c3 = legendre_coeffs(d3)
log(f"dF2[k1] = {d1.as_expr()}   Legendre coefficients {c1}")
log(f"dF2[k3] = {d3.as_expr()}   Legendre coefficients {c3}")
a_, ps = sp.Symbol("q1_2"), sp.Symbol("q1_3")
ratio = sp.simplify(lam3*c3[2]/(a_*c1[2]*ps**2))
log(f"[F^2]_(r^3 log r, P_2) = {sp.simplify(lam3*c3[2])}")
log(f"[F^2]_(r^1, P_2)       = {a_*c1[2]}")
log(f"kappa_F = {ratio}")
out.close()
