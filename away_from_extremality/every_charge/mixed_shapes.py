"""Channel l=5 (and l=3) for two quadrupoles of different kinds and different shapes: is the vertex symmetric
under exchange of the two shapes?  If it is, the polarized form of lambda_5 covers general data.

Run from this folder:  python -B mixed_shapes.py
"""
import os
import sys
import random

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "route_a"))
import sympy as sp
import response as R

x, y, z, r2 = R.x, R.y, R.z, R.r2
rng = random.Random(2026113003)
quad_basis = [x*x - z*z, y*y - z*z, x*y, x*z, y*z]
oct_basis = [R.project(f, 3, 3) for f in (x**3, y**3, z**3, x*x*y, x*x*z, y*y*z, x*y*z)]
five_basis = [R.project(f, 5, 5) for f in (x**5, y**5, z**5, x**4*y, x**3*y*z, x*y*z**3, x*x*y*y*z, z**4*x,
                                           y**3*z*z, x*x*z**3, y**4*z)]


def rand_comb(basis):
    while True:
        c = [rng.randint(-3, 3) for _ in basis]
        f = sum((ci*b for ci, b in zip(c, basis)), R.A.zero)
        if f:
            return f


lam5 = (sp.Rational(-57, 22), sp.Rational(1235, 396))
for l, basis in ((5, five_basis), (3, oct_basis)):
    print(f"channel l={l}")
    for target, kinds in (("G", ("G", "E", "E")), ("E", ("G", "E", "G"))):
        worst_anti, worst_form = 0, 0
        for _ in range(4):
            q1, q2, oc, h = rand_comb(quad_basis), rand_comb(quad_basis), rand_comb(oct_basis), rand_comb(basis)
            a = sp.Rational(R.seed_kernel((l, target, h), ((2, kinds[0], q1), (2, kinds[1], q2), (3, kinds[2], oc))))
            b = sp.Rational(R.seed_kernel((l, target, h), ((2, kinds[0], q2), (2, kinds[1], q1), (3, kinds[2], oc))))
            worst_anti = max(worst_anti, abs(a - b))
            if l == 5:
                # compare the symmetric part with the polarized lambda_5: Pi_5[o sum_j lam_j Pi_j(q1 q2)]
                pol = sum(c*R.average(h*oc*R.project(q1*q2, 4, j)) for c, j in zip(lam5, (2, 4)))/R.average(h*h)
                same = sp.Rational(R.seed_kernel((l, target, h), ((2, kinds[0], q1), (2, kinds[1], q1), (3, kinds[2], oc))))
                pol1 = sum(c*R.average(h*oc*R.project(q1*q1, 4, j)) for c, j in zip(lam5, (2, 4)))/R.average(h*h)
                if pol1 != 0 and pol != 0:
                    worst_form = max(worst_form, abs((a + b)/2/pol - same/pol1))
        print(f"   kinds {kinds} -> {target}: largest antisymmetric part {worst_anti}"
              + (f"; symmetric part differs from the polarized lambda_5 form by {worst_form}" if l == 5 else ""))
