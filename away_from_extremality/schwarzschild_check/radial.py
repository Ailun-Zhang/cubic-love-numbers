"""Exact radial algebra. w denotes log(x+1); differentiation includes w'."""

from functools import cache

import sympy as sp
from sympy.polys.fields import field


F, x, w = field("x,w", sp.QQ)
X, W = sp.symbols("x w")
s = x*x - 1
h = x/s


def dx(t):
    return t.diff(x) + t.diff(w)/(x+1)


def operator(l, t):
    return dx(s*dx(t)) - (l*(l+1)+4/s)*t


@cache
def tide(l):
    p = sp.Poly(sp.diff(sp.legendre(l, X), X, 2), X).monic()
    return s * F.from_expr(p.as_expr())


@cache
def resonant(l):
    # D_l G_l = (2l+1) T_l. The ansatz enforces horizon regularity and
    # excludes the freely addable non-logarithmic growing tide.
    t = tide(l).as_expr()
    coeff = sp.symbols(f"c:{l}")
    r = (X-1)/(X+1)*sum(c*X**k for k, c in enumerate(coeff))
    rad = X**2-1
    eq = (sp.diff(rad*sp.diff(r, X), X) - (l*(l+1)+4/rad)*r
          + 2*(X-1)*sp.diff(t, X) - 2*l*t)
    pol = sp.Poly(sp.cancel(eq).as_numer_denom()[0], X)
    sol, = sp.linsolve(pol.all_coeffs(), coeff)
    result = tide(l)*w + F.from_expr(sp.cancel(r.subs(dict(zip(coeff, sol)))))
    assert operator(l, result) == (2*l+1)*tide(l)
    return result


def spectral_coefficients(force):
    """Expand the forcing in T_j using exact leading-coefficient subtraction."""
    poly = sp.Poly((force/s).as_expr(), X, domain=sp.QQ)
    result = {}
    while not poly.is_zero:
        j = poly.degree()+2
        top = poly.LC()
        result[j] = F.from_expr(top)
        poly -= top*sp.Poly((tide(j)/s).as_expr(), X)
    return result


def invert(l, force):
    u = log_coefficient = F.zero
    for j, c in spectral_coefficients(force).items():
        if j == l:
            log_coefficient = c/(2*l+1)
            u += log_coefficient*resonant(l)
        else:
            u += c*tide(j)/(j*(j+1)-l*(l+1))
    assert operator(l, u) == force
    return u, log_coefficient


def polynomial_integral(t):
    poly = sp.Poly(t.as_expr(), X, domain=sp.QQ)
    return F.from_expr(poly.integrate().as_expr())


def monopole_b(rhs):
    # (2x d/dx - 2)b = rhs. Set the free coefficient on x to zero.
    answer = F.zero
    for (n,), c in sp.Poly(rhs.as_expr(), X, domain=sp.QQ).terms():
        if n == 1:
            assert c == 0
        else:
            answer += F.from_expr(c)*x**n/(2*n-2)
    return answer


def decay_ratio(l):
    t = sp.Symbol("t", positive=True)
    g = resonant(l).as_expr()
    # log(x+1)=log(x)+log(1+1/x); discard the explicit growing log(x).
    expr = g.subs({X: 1/t, W: sp.log(1+t)}, simultaneous=True)
    ratio = sp.series(expr, t, 0, l+2).removeO().expand().coeff(t, l+1)
    expected = (sp.Rational((l+1)*(l+2), l*(l-1)) * 2**(2*l)
                * sp.factorial(l)**4 / (sp.factorial(2*l)*sp.factorial(2*l+1)))
    assert ratio == expected
    return ratio
