# Tilt and shape of the applied tide

Equations (10)–(15) and Sec. S1 use two distinct variations of the external gravitational tide. The charge ratio is $z=Q/M$ and $k=\sqrt{1-z^2}$. Angles in the tables are in degrees. Slopes are taken per radian.

## A rotation in a fixed frame

[Figure 5](../../figures/figRN5_tilt.pdf) compares a projection along the applied octupole with the degree-five coefficient in the fixed real harmonic $X_5=n_1P'_5(n_3)$. Reversing the tilt changes the sign of the latter and leaves the former unchanged. A zero of one component does not imply that all components vanish.

- [tilt_test.py](tilt_test.py) uses six gravitational and electric seed assignments for each of two output degrees. It also projects the [horizon polynomials](../../non_axisymmetric/implementation_a/exact_logs.json) without assuming the exterior result. See the [12 exact projections](tilt_seeds.csv) and [check output](tilt_test_output.txt).
- [oriented_tilt.wl](oriented_tilt.wl) gives the oriented harmonic in Eqs. (S13)–(S14). The exterior slope at zero charge is $-1024/3185325$. The corresponding horizon slope is $-304/231$.
- [signed_direct.py](signed_direct.py) uses the radial equations for six signed finite orientations, the triangle and the charge-one extrapolation. [signed_checks.wl](signed_checks.wl) supplies exact sphere-average and operator checks.

## Deforming both shapes

With $b=5/4$ in Eq. (S15), the leading projected response at zero charge is proportional to $\epsilon^4$. At a fixed nonzero subextremal charge it begins at $\epsilon^2$. The power of the shape deformation is distinct from the order in the applied tide.

[shape_test.py](shape_test.py) solves the polarized equations for 11 shapes and two real harmonics, using six assignments per harmonic. Four shapes determine the cubic interpolation. The other seven check it. The six positive marker positions give 18 plotted values at the three charges of [Fig. S1(b)](../../figures/figS1b_shape.pdf).

[132 seed projections](shape_seeds.csv) · [Radial markers](../../figures/data/shape_samples.csv) · [Sphere integrals](shape_order.wl) · [Exact coefficients](shape_test_output.txt)

## Commands

From the repository root, `python -B reproduce.py --mode checks` runs all three Python programs in scratch space. The [data dictionary](../../figures/data/README.md) specifies each table. The root `verify.wl` runs the corresponding symbolic tests.
