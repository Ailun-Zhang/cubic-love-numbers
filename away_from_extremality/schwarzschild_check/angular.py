"""Exact angular Galerkin coefficients on the unit two-sphere."""

from fractions import Fraction as Q
from functools import cache
from math import comb, factorial

import sympy as sp


z = sp.Symbol("z")


@cache
def polar_polynomial(l, m):
    """H_lm = exp(i m phi) (1-z^2)^(|m|/2) times this monic polynomial."""
    p = sp.Poly(sp.diff(sp.legendre(l, z), z, abs(m)), z).monic()
    return tuple(Q(c) for c in p.all_coeffs())


def angular_norm(l, m):
    m = abs(m)
    leading = Q(comb(2*l, l), 2**l) * Q(factorial(l), factorial(l-m))
    return Q(2*factorial(l+m), (2*l+1)*factorial(l-m)) / leading**2


def quadrature():
    # Integrate the Lagrange interpolant on open rational nodes. Reflection
    # halves the cost for the parity-allowed contractions, which are even.
    nodes = [Q(k, 10) for k in range(-9, 10)]
    rule = []
    for t in nodes[9:]:
        coefficients = [Q(1)]
        for u in nodes:
            if u == t:
                continue
            out = [Q(0)] * (len(coefficients) + 1)
            for k, c in enumerate(coefficients):
                out[k] -= u*c/(t-u)
                out[k+1] += c/(t-u)
            coefficients = out
        weight = sum(2*c/(k+1) for k, c in enumerate(coefficients) if k % 2 == 0)
        rule.append((t, weight * (2 if t else 1)))
    for k in range(0, 19, 2):
        assert sum(w*t**k for t, w in rule) == Q(2, k+1)
    return rule


RULE = quadrature()


@cache
def components(l, m, t):
    # Strip off exp(i m phi) d^(|m|/2) from every component, d=1-z^2.
    # Gradient covector = (hz, i*p); tracefree Hessian (zz,zphi)=(e,i*k).
    h = h1 = h2 = Q(0)
    for c in polar_polynomial(l, m):
        h2, h1, h = h2*t + 2*h1, h1*t + h, h*t + c
    d = 1-t*t
    n = abs(m)
    w = -n*t/d
    hz = h1 + w*h
    hzz = h2 + 2*w*h1 + (w*w - n*(1+t*t)/d**2)*h
    e = hzz - t*hz/d + l*(l+1)*h/(2*d)
    return h, hz, m*h, e, m*(hz + t*h/d)


# Axial potentials multiply i epsilon^AB D_B H and its symmetrized
# derivative. This phase keeps every radial amplitude rational.
ODD = {"adv", "sgrad_o", "sheargrad_e", "gradpair_o", "scalarshear_e"}
VECTOR = {"sgrad_e", "sgrad_o", "sheargrad_e", "sheargrad_o"}
TENSOR = {"gradpair_e", "gradpair_o", "scalarshear_e", "scalarshear_o"}


def contraction(op, d, first, second, test):
    h, a, p, e, k = first
    g, b, q, f, j = second
    ht, c, r, et, kt = test     # test uses -m, i.e. the conjugate scalar H
    if op == "prod":
        return ht*h*g
    if op == "dot":
        return ht*(d*a*b-p*q/d)
    if op == "adv":
        return -ht*(p*b-a*q)
    if op == "sgrad_e":
        return h*(d*c*b-r*q/d)
    if op == "sgrad_o":
        return h*(r*b-c*q)
    if op.startswith("sheargrad"):
        # O_AB(first) D^B(second), before multiplying by the axial phase.
        az, ap = k*b-e*q, -d*d*e*b+k*q
        if op == "sheargrad_e":
            return -(d*c*az+r*ap/d)
        return -r*az-c*ap
    if op.startswith("gradpair"):
        diag, cross = d*d*a*b+p*q, a*q+p*b
        if op == "gradpair_e":
            return et*diag-kt*cross
        return kt*diag/d-d*et*cross
    if op == "scalarshear_e":
        return -2*h*d*(et*j-kt*f)
    if op == "scalarshear_o":
        return 2*h*(d*d*et*f-kt*j)
    raise ValueError(op)


@cache
def coupling(op, li, mi, lj, mj, l):
    m = mi + mj
    if (li+lj+l+(op in ODD)) % 2 or abs(m) > l:
        return Q(0)
    lam = l*(l+1)
    norm = angular_norm(l, m)
    if op in VECTOR:
        if l < 1:
            return Q(0)
        norm *= lam
    if op in TENSOR:
        if l < 2:
            return Q(0)
        norm *= lam*(lam-2)//2
    # The phi-integrated scalar contraction has m=0 and degree <= li+lj+l
    # by rotational covariance. All integrals used here are thus exact.
    assert li+lj+l <= 18, (li, lj, l)
    power = (abs(mi)+abs(mj)+abs(m))//2
    result = Q(0)
    for t, w in RULE:
        d = 1-t*t
        val = contraction(op, d, components(li, mi, t), components(lj, mj, t),
                          components(l, -m, t))
        result += w*d**power*val
    return result / norm
