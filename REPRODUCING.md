# Reproducing the results

The equation numbers refer to [Horizon Resonances Give Black Holes Cubic Love Numbers](https://arxiv.org/abs/2612.01349). Equations (1)–(15) belong to the Letter, (16)–(22) to the End Matter, and (S1)–(S149) to the Supplemental Material (SM). Figures and tables with an S are in the SM. Method notes inside a calculation directory may also number their own derivations.

## Run from a clean checkout

Use Python 3.12 and the [pinned packages](requirements.txt). On Windows use `.venv\Scripts\python.exe` in place of `.venv/bin/python`.

```sh
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -I make_manifest.py --check
.venv/bin/python -B reproduce.py --out ../rn-results
```

The [driver](reproduce.py) runs the exact projection tests, repeats the 100-digit radial fits and renders all five main figures and both panels of Fig. S1. Omit `--out` to discard the scratch directory after the comparisons. With `--out`, use a new directory outside the checkout. Inspect `figures/` for PDFs and previews, `data/` for numerical arrays and `results/` for individual test outputs.

| Mode | Work performed | Comparison |
|---|---|---|
| `--mode all` (default) | Field equations, high-precision extrapolations and all panels | 14 datasets |
| `--mode figures` | Rebuild the plots using the stored radial markers | 10 figure datasets including those markers |
| `--mode checks` | Exact projections and source tests | 2 seed tables and the marker table |

See the [data dictionary](figures/data/README.md) for normalization and tolerances. PDF metadata and font metrics can vary between machines. The driver checks the numerical inputs and the presence of all seven PDFs. The [test record](SMOKE_TESTS.md) describes additional comparisons. Run individual programs that regenerate data in a scratch copy, since some write files beside the script.

## From equations to calculations

| Result | What to run or inspect | Check |
|---|---|---|
| Eqs. (1)–(4), (9), SM S2–S5 | [Direct exterior equations](away_from_extremality/route_a/), [charge map](away_from_extremality/every_charge/angular_response.wl), [independent throat calculation](away_from_extremality/route_b/throat_modes.wl) | The leading ratio $D_5/(k^9\mathcal H_5)$ tends to $4/11025$ for a nonzero projection. The throat calculation checks this limit. The finite-charge polynomial follows from the exterior equations. |
| Eqs. (5)–(7), SM S6 | [Full angular projection](non_axisymmetric/project_logs.py), [polygons](regular_polygons/) | In the applied triangle normalization the degree-five coefficient is $76/11$. The unit horizon amplitudes in Fig. 2 give the sum in Eq. (S86). |
| Eq. (8) and Fig. 3 | [Radial profiles](figures/figRN3_regularity.py), [indicial checks](away_from_extremality/variational/radial_checks.wl) | The logarithm and the decaying branch have opposite simple poles. The regular combination has tail $8/105$. |
| Eqs. (10)–(12), Table S1 | [Independent action](away_from_extremality/variational/), [polarized examples](away_from_extremality/variational/strong_rows.py) | The degree-two square has zero weight at zero charge. The degree-four projection tests alignment for a nonzero real pair. |
| Eqs. (13)–(15), S1, Figs. 5 and S1 | [Tilt and shape tests](away_from_extremality/angular/) | The signed degree-five slope is $-1024/3185325$ per radian at zero charge. For the correlated shapes $\mathcal P=64\epsilon^4/40095$ there. |
| Eqs. (16)–(22), (S47)–(S54) | [Exact triangle](away_from_extremality/schwarzschild_check/triangle.py), [tensor calculation](away_from_extremality/schwarzschild_check/worldline.wl) | The mixed octupole and degree-five moment test different worldline operators. The [output](away_from_extremality/schwarzschild_check/triangle_output.txt) gives both the triangle prediction and the tilt derivative. |
| (S81)–(S104) | [Level four](level4_criterion/), [level five](level5_quadrupole/), [higher levels](higher_levels/), [regular polygons](regular_polygons/) | The level-five discriminant has prefactor $25600/18711$. The higher-level map detects the first nonaxisymmetric input. |
| (S105)–(S120) | [Gaussian null series](near_horizon_series/), [Weyl recurrence](weyl_recursion/), [factorization](factorization/) and [convergence](convergence/) | Series and matrix checks complement the common-axis argument in Sec. S8. The analytic extension uses the stated conditions on the axis data. |
| (S121)–(S134) | [Applied fields, shell and horizon regularity](exterior_sources/) | Verify the transfer from applied amplitudes, the balanced dipole and the leading singular derivatives. |
| (S135)–(S147) | [Four-derivative terms](four_derivative_eft/), [scalar control](scalar_control/) | A logarithm can occur even when the linear exponents keep their Einstein–Maxwell values through first order. |
| (S148)–(S149), Table S2 | [Radial samples](away_from_extremality/route_a/radial_samples.py), [input comparison](away_from_extremality/angular/signed_direct_output.txt) | The triangle fit and Fig. 4 use different inputs. The ratio of the two leading lapse coefficients is $-5/4$ in the positive extremal limit. |

## Wolfram Language

Use a fresh Wolfram Language 15 kernel with the repository root as the working directory.

```wl
report = Get["verify.wl"];
report["AllPassed"]
report["Status"]
report["Details"]["worldline contractions"]
```

The [driver](verify.wl) runs the charge, angular and horizon checks, including the variational calculation. It returns each status and the underlying expressions. See [the expected output](verify_output.txt). The projection uses real tides in four-dimensional static Einstein–Maxwell theory. The exterior is on the real branch $t>1$, with $M>0$ and $|Q|<M$. Endpoint comparisons remove the stated powers of the gap before taking the limit. The complex cone and spectral parameters are algebraic devices.

## Conventions

The Letter uses $z=Q/M$ and $k=\sqrt{1-z^2}$. In the SM, $K=Mk=\sqrt{M^2-Q^2}$ and $\rho=M\varrho$. Some exterior scripts use `k` for the dimensional $K$ and `rho` for $\rho$. Set $M=1$ to compare those moment formulas directly with the Letter. Checks of the small-gap expansion instead hold $Q=1$ and vary $M$.

The freely specified applied tide in Fig. 4 is purely gravitational. The choice $E_\ell=-G_\ell$ in Eqs. (S61)–(S62) selects a different combination of electric and gravitational fields. For positive extremality the two prescriptions give different coefficients in Eq. (S149). See [exterior normalizations](away_from_extremality/README.md).

In the Gaussian null computations $M=Q=1$ and "level $n$" is the coefficient of $r^n$. The Weyl computations use $s$, $x=\cos\theta$, the potentials $u=A_t+N$, $w=A_t-N$ (or $h=1/u$, $q=w$) and the throat $u=s$, $w=0$ of the Letter, except where a file states the Reissner–Nordström normalization. The coupling $b$ of the scalar control is called `beta` in `scalar_control/` and enters as `FQUAD` $=-b$ in `near_horizon_series/`.

## Individual solvers

Run the commands below in the indicated directories of a scratch copy. The method notes include expected outputs and representative run times. The proofs for arbitrary order are in Secs. S6–S9.

| Calculation | Test |
|---|---|
| [Near-horizon series in Gaussian null coordinates](near_horizon_series/README.md) | Expand the metric and gauge field in powers and logarithms of the affine radius. Check the field equations and scalar examples. |
| [Weyl recursions](weyl_recursion/README.md) | Compare two recursions for the axisymmetric modes and the nonlinear sources through fifth order. |
| [Matrix factorization](factorization/README.md) | Test the matrix construction on both hemispheres and check the field equations and regularity at each axis. |
| [Convergence](convergence/README.md) | Compare the series at finite radius with the result of factorization for two sets of analytic axis data. |
| [Non-axisymmetric tides](non_axisymmetric/README.md) | Project the resonant sources at levels four and five. Compare two angular solvers at level four. |
| [Scalar control in Weyl coordinates](scalar_control/README.md) | Compute the scalar-induced logarithm of the Maxwell invariant and substitute the fields into the four-dimensional equations. |

## Level-four criterion (`level4_criterion/`)

The 18-by-10 map at fixed quadrupole tests the analytic criterion in Secs. S1 and S6. Two least-squares calculations check the individual maps and parity sectors. The scan includes the exact symmetric-power counts and the triangle and tilted-dipole projections. [Methods, numerical conventions and commands](level4_criterion/README.md)

## Level-five quadrupole (`level5_quadrupole/`)

A triaxial pure quadrupole produces both degree-four and degree-six logarithms. Two independent recursions, Cartesian projection and direct sphere integrals give their coefficients. The stored data distinguish a zero free monopole from the full RN monopole $U=-1$. [Coefficients and reproduction commands](level5_quadrupole/README.md)

## Exterior sources (`exterior_sources/`)

The linear Weyl and polar solutions give the transfer map from applied fields. The cubic exterior recurrence evaluates the half-turn example. The same record gives the shell pressure calculation and the sharp regularity of the Maxwell field, scalar and curvature. [Derivations and checks](exterior_sources/README.md)

## Four-derivative EFT (`four_derivative_eft/`)

At first order the static exponents retain their Einstein–Maxwell values. A second-tower tide sources the first-tower solution two radial powers later. The two routes give the operator conventions and the quadrupole and octupole conversions. [Route A](four_derivative_eft/route_a/README.md) · [Route B](four_derivative_eft/route_b/README.md)

## Higher levels and regular polygons

[Higher-level maps](higher_levels/README.md) and their [derivation](higher_levels/derivation/REPORT.md) give the obstruction at the first level where a new direction enters the tidal data. In `higher_levels/` use `python -B compare_A_B.py` and `python -B check_closed_form_c9.py` to test the shared range and the additional level. The [level-five discriminant](level5_quadrupole/rank_check_output.txt) is also checked by the root driver.

In `regular_polygons/` run `python -B ngon_logs_A.py` and `python -B fit_closed_forms.py`. The first logarithm occurs at order $N+1$ for the inputs of Fig. 2. Independent runs through $N=10$ are documented with the [polygon calculations](regular_polygons/README.md).

## Exterior response, worldline couplings and throat matching

[Exterior calculation guide](away_from_extremality/README.md) · [Unit triangle test](away_from_extremality/schwarzschild_check/triangle.py) · [Output](away_from_extremality/schwarzschild_check/triangle_output.txt)

For a quick test, use `python -B away_from_extremality/schwarzschild_check/triangle.py` at the root. It needs only the Python standard library. Two quadrupoles and one octupole are the applied modes. The test tensor of degree five and the octupole variation probe distinct couplings in the action.

| Fixed angular basis | $J_1$ | $J_2$ | $\langle Y^2\rangle$ | $D_5$ at zero charge | $\mathcal H_5$ at extremality |
|---|---:|---:|---:|---:|---:|
| Triangle, component along $o_5$ | 6912 | −6912 | 128/385 | 1792/1061775 | 76/11 |
| Tilt at zero angle, derivative along $X_5$ per radian | −48600 | −29160 | 15/11 | −1024/3185325 | −304/231 |

For the $(2,2,3,5)$ comparison, use the vacuum coefficients in Table I and Appendix D of [Parra-Martinez and Podo](https://arxiv.org/abs/2612.04246). At $k=1$, Eq. (4) gives the conversion $\mathcal H_5=(1833975/448)D_5$. The independent calculation at the charged horizon uses $L_q B_4=-9o+9o_5$ in Eq. (6). The $(2,2,3,3)$ operators of Eq. (17) give $D_3=(448/2475)o$ for the same triangle. The [tensor checks](away_from_extremality/schwarzschild_check/worldline.wl) include both bases and the identity in Eq. (S51).

## Figures and source arrays

The [figure guide](figures/README.md) shows the plots and links each to the corresponding script. Figures 1–4 use the mode lattice, polygon maps, radial solutions and charge polynomials. Figure 5 resolves the sign change in the degree-five projection. Figure S1 compares a rotation of one tide with a correlated change to both shapes. See the [data dictionary](figures/data/README.md) for the convention of every curve and the 18 independent marker values in Fig. S1(b).

## Shared inputs

The [level-five calculation](level5_quadrupole/C5/README.md) reads the same [exact coefficients](non_axisymmetric/implementation_a/exact_logs.json) and [jet](non_axisymmetric/implementation_a/exact_jet.json.gz) as the angular recursions. The [exterior tests](exterior_sources/README.md) use the [stereographic solution](non_axisymmetric/implementation_b/solution_examplenum.json). These shared data allow comparisons of different projections or coordinate gauges. They do not constitute independent solves of the same initial data.
