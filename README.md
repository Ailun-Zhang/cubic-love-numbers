# Horizon Resonances Give Black Holes Cubic Love Numbers

**Alan Zhang** · McMaster University and Perimeter Institute for Theoretical Physics

[Paper](https://arxiv.org/abs/2612.01349) · [Calculations by equation](REPRODUCING.md) · [Figures](figures/README.md) · [Data](figures/data/README.md) · [Citation](CITATION.cff)

A static tide can induce a multipole outside a Schwarzschild black hole and spoil the smoothness of an extremal charged horizon. One cubic resonance governs both effects. For the same applied gravitational quadrupole and octupole, Eq. (4) relates the exterior moment of degree five to the coefficient of a logarithm in the electromagnetic invariant at the horizon. With a nonzero horizon quadrupole, the fields are smooth up to the extremal horizon precisely when all free moments share an axis.

[![The first horizon logarithm for equal sources arranged on a regular polygon](figures/figRN2_polygons_300dpi.png)](figures/figRN2_polygons.pdf)

*Figure 2.* A triangle gives a logarithm at radial order four, a square at order five and a pentagon at order six. For $N$ equal sources on a regular polygon, the first logarithm occurs at order $N+1$ when the quadrupole and the slow mode of degree $N$ are both excited ($N\ge3$). The colors show the signed coefficient in the Maxwell invariant, scaled to unit peak magnitude. [Angular maps and normalization](figures/data/README.md)

## Check the prediction

Run this from the repository root with Python 3.12. It uses only the standard library.

```sh
python -B away_from_extremality/schwarzschild_check/triangle.py
```

For the triangle, the Schwarzschild coefficient $1792/1061775$ predicts the horizon coefficient $76/11$. Reversing a small tilt gives a second test, with horizon slope $-304/231$ per radian in a fixed angular frame. [Calculation](away_from_extremality/schwarzschild_check/triangle.py) · [Exact output](away_from_extremality/schwarzschild_check/triangle_output.txt)

## Reproduce the calculations and figures

```sh
python -m pip install -r requirements.txt
python -I make_manifest.py --check
python -B reproduce.py
```

The Python driver evaluates the radial projections, repeats the high-precision fits, regenerates the figures and compares 14 datasets with the stored values. It leaves the checkout unchanged. Use `--mode figures` for the plots alone, or `--out ../rn-results` to keep the outputs in a new directory.

For the symbolic calculations, run `Get["verify.wl"]` in a fresh Wolfram Language kernel from the repository root. The [reproduction guide](REPRODUCING.md) lists the individual tests, expected results and assumptions.

## Find a calculation

| Topic | Code and data | Paper |
|---|---|---|
| Response at finite charge and the extremal limit | [Radial equations, variational calculation and matching](away_from_extremality/) | Eqs. (4), (8)–(11), Secs. S2–S5 |
| Tidal shapes and the sign of the response | [Tilt and angular projections](away_from_extremality/angular/) | Eqs. (12)–(15), Figs. 5 and S1 |
| Schwarzschild couplings and the horizon prediction | [Worldline tensors and the vacuum check](away_from_extremality/schwarzschild_check/) | End Matter, Eqs. (16)–(22) |
| Onset of the horizon logarithm | [Angular solvers](non_axisymmetric/), [level four](level4_criterion/), [level five](level5_quadrupole/), [higher levels](higher_levels/) and [polygons](regular_polygons/) | Eqs. (5)–(7), Secs. S6–S7 |
| Smoothness for a common axis | [Series](near_horizon_series/), [Weyl equations](weyl_recursion/), [factorization](factorization/) and [convergence](convergence/) | Sec. S8 |
| Applied tides and horizon regularity | [Exterior sources](exterior_sources/) | Sec. S9 |
| Interactions that change the logarithms | [Four-derivative theory](four_derivative_eft/) and [scalar example](scalar_control/) | Sec. S10 |

The [companion paper](https://arxiv.org/abs/2611.39093) on near-extremal thermodynamics has a [separate repository](https://github.com/Ailun-Zhang/horizon-resonances). This code and its data are available under the [MIT License](LICENSE).
