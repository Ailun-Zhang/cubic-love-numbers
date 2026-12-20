# Reproducing the results

For the revised Letter see the [v2 instructions](v2/README.md), [figure data](v2/data/README.md) and [End Matter test](v2/checks/triangle.py). The table and script names below preserve the first preprint’s numbering.

This page maps every computed result of the Letter and its Supplemental Material (SM) to the record that holds it, the command that checks it and the expected output. The first table is ordered as the Letter; the sections after it list the commands of each folder. Equation, section and table numbers refer to [arXiv v1](https://arxiv.org/abs/2612.01349v1).

Run each command from the folder named in its row. Python 3.12.13 was used, with `-B` so that no bytecode is written next to the records; the symbolic checks also use Wolfram Language 15.0.0. The package pins are in [requirements.txt](requirements.txt), the measured times and output comparisons in [SMOKE_TESTS.md](SMOKE_TESTS.md) and the edits made to the original records in [PATCHES.md](PATCHES.md). From the root, `python -I make_manifest.py --check` verifies `MANIFEST.sha256`; it leaves out the local files that `.gitignore` lists, such as a virtual environment in the folder.

## Letter and Supplemental Material → record → command → expected output

| Letter and Supplemental Material | Record | Command | Expected output |
|---|---|---|---|
| Level-three cancellation, SM S1 and Table S1 | `non_axisymmetric/implementation_b` | `python -B level3_general.py` | All 14 level-three log coefficients vanish for symbolic free data. |
| Level-four forms, Eq. (1), SM S2 and Table S1 | `non_axisymmetric/implementation_b` | `python -B check_formula.py` | All 18 components of $\lambda_3,\lambda_5$ agree exactly with an independent field-equation solve. |
| Triangle invariant, Eq. (2), SM S2 and Fig. 2 | [figures](figures/README.md) | `python -B check_examples.py` | $\lambda_3=-\mathcal O/14$, $\lambda_5=(19/44)(1-9\cos^2\theta)\mathcal O$ for the unit triangle. The plotted coefficient is $-20(\lambda_3+\lambda_5)$. |
| Level-four criterion, SM S3 and Table S1 | [level4_criterion](level4_criterion/README.md) | `python -B kernel_scan.py` | Rank 8 at the three repeated-eigenvalue shapes and 10 at the other 198 grid points. For an axial quadrupole the kernel is the coaxial dipole and octupole. |
| Pure quadrupole at level five, SM S2 and Table S1 | [level5_quadrupole](level5_quadrupole/README.md) | `python -B quadrupole_covariants.py` | `cartesian_quadrupole.json` gives both quintic covariants and zeros at $t=-2,-1/2,1$. |
| Level five with level-three data, SM S2 and Table S1 | [higher_levels](higher_levels/README.md) | `python -B level5_level3_data.py` | Cancellation only where $(t-1)^2(t+2)^2(2t+1)^2=0$, the axisymmetric shapes. |
| Lowest non-coaxial multipole at every level, SM S3 and Table S1 | [higher_levels](higher_levels/README.md) | `python -B extract_maps_A.py`, `python -B compare_A_B.py`, `python -B check_closed_form_c9.py`; derivation in `higher_levels/derivation/` | Injective maps for $c\le6$ (A) and $c\le8$ (B), A and B agree, the closed form holds at $c=9$ and $c=10$, and the radial coefficients follow for every $c$. |
| Regular polygons, SM S3 and Fig. 2 | [regular_polygons](regular_polygons/README.md) | `python -B ngon_logs_A.py`, `python -B fit_closed_forms.py` | First logarithm at level $N+1$ for $N=3,\ldots,10$ and the closed forms of $\alpha_N$, $\alpha_{N+2}$. |
| Common-axis theorem, Eq. (4), SM S4 and Table S1 | `near_horizon_series`, `weyl_recursion`, `factorization`, `convergence` | `python -B gnc_series.py 9`, `python -B rn_tides.py --catalog channels.txt --mode B2 B2 B2`, `python -B check_factorization.py --order 6 --ell-max 5`, `python -B check_series.py --order 64`, respectively | All logs vanish through level 9. The Weyl recursion lists 9,747 candidate channels. The factorization checks 8,007 monomials and the second convergence series reaches weight 64. |
| Sources and transfer map, Eq. (3), SM S5 and Table S1 | [exterior_sources](exterior_sources/README.md) | `wolframscript -file linear_weyl_check.wl`, `python -B exterior_cubic_check.py`, `python -B balance_check.py` | Transfer determinant $-(\ell+1)/(2\ell-1)$ for $\ell\ge2$, $E_1=G_1$, half-turn invariant $-20/(189\sqrt3)$ on the diagonal ray, and the shell pressure check. |
| Horizon regularity, SM S6 | [exterior_sources](exterior_sources/README.md) | `python -B regularity_check.py` | Nine angular coefficients match the independent solution. The curvature contains $-6T_{AB}r^2\log r$ and the scalar contains $-20(\lambda_3+\lambda_5)r^4\log r$. |
| Four-derivative terms, Eq. (5), SM S7 and Table S1 | [route A](four_derivative_eft/route_a/README.md), [route B](four_derivative_eft/route_b/README.md) | `wolframscript -file verify_eft.wl`, `wolframscript -file eft_linear_log_action.wl` | Zero first-order exponent shifts. $\kappa_2=-24(20c_1+31c_2)/35$ gives $192(20c_1+31c_2)\mathcal Q/35$ in the Maxwell invariant. |
| Scalar control, SM S7 | `near_horizon_series`, `scalar_control` | `python -B kappaF.py`, `python -B weyl_series.py` | Independent radial expansions give the invariant ratio $-24/5$. |
| Cubic Love numbers, Eqs. (6) and (7), SM S8 and Table S1 | [every charge](away_from_extremality/every_charge/README.md), [route A](away_from_extremality/route_a/README.md), [route B](away_from_extremality/route_b/README.md), [independent check](away_from_extremality/schwarzschild_check/README.md) | `python -B verify_text_numbers.py`, `python -B verify_charge_response_and_couplings.py`, `python -B verify_coefficients.py`, `python -B fit_k2.py`, `python -B compute.py --shift-check` | 37 numbers of the Letter and SM S8 recomputed, including Eq. (6) at every charge and the coefficient $448/1287$ of arXiv:2611.25059; 19 further numbers, including the worldline couplings of Eq. (7), the two octupolar couplings of arXiv:2611.25059 and the polynomials of Eq. (S33); 87 exact projections; the two gauge-corrected forms of the $k^7$ coefficients; for Schwarzschild, the coefficients $392/165$, $392/715$, $896/1485$ and $-1568/6435$ of Eq. (S29) from the independent calculation. |
| Fig. 1, towers and resonant channels (“Static tides”) | [figures](figures/README.md) | `python -B figRN1_towers.py` | `figRN1_towers.pdf`, 300- and 600-dpi PNGs and the layout check. |
| Fig. 2, regular polygons from one companion to the uniform ring | [figures](figures/README.md) | `python -B figRN2_polygons.py` | `figRN2_polygons.pdf`, PNGs and the layout check; the closed forms are checked against the exact values. |
| Fig. 3, the regular third-order solution, the logarithm without tail and the tail, SM S8 | [figures](figures/README.md) | `python -B figRN3_regularity.py` | `figRN3_regularity.pdf`, PNGs and the layout check; the tail $R_{32}=8/105$, the growth $t^3\log t$ and the cancelling poles at the horizon are asserted. |
| Fig. 4, cubic response from Schwarzschild to extremality, Eq. (S33) | [figures](figures/README.md) | `python -B love_charge_data.py`, `python -B figRN4_love.py` | `love_charge.json` with the four exact polynomials; `figRN4_love.pdf`, PNGs and the layout check. |

## Notation

In the Gaussian null computations $M=Q=1$ and "level $n$" is the coefficient of $r^n$. The Weyl computations use $s$, $x=\cos\theta$, the potentials $u=A_t+N$, $w=A_t-N$ (or $h=1/u$, $q=w$) and the throat $u=s$, $w=0$ of the Letter, except where a file states the Reissner–Nordström normalization. The coupling $b$ of the scalar control is called `beta` in `scalar_control/` and enters as `FQUAD` $=-b$ in `near_horizon_series/`.

## Layout

```text
cubic-love-numbers/
├── near_horizon_series/   Gaussian-null series for tides with a common axis and scalar controls
├── weyl_recursion/        two exact Weyl-coordinate recursions
├── factorization/         two matrix factorization checks
├── convergence/           convergence checks with two sets of axis data
├── non_axisymmetric/      independent full-angular solvers in implementation_a/ and implementation_b/
├── scalar_control/        scalar coupling in Weyl coordinates
├── level4_criterion/      projected level-four map, singular values and kernel
├── level5_quadrupole/     pure-quadrupole obstruction and Cartesian checks
│   ├── A5/               spin-weighted solution and lower-order sources
│   ├── B5/               stereographic solution and residuals
│   └── C5/               cubic couplings and Gaunt integrals
├── higher_levels/        lowest non-coaxial multipole: maps from both solvers and the derivation for every level
├── regular_polygons/     equal masses on a regular polygon: the first logarithm at level N+1
├── exterior_sources/      applied moments, force balance, shell and regularity
├── four_derivative_eft/
│   ├── route_a/          Frobenius, Green pairing and independent tensor checks
│   └── route_b/          throat action, nonlinear electrodynamics and operator basis
├── away_from_extremality/
│   ├── route_a/              non-extremal solution at cubic tidal order, exact in k
│   ├── route_b/              matched expansion in the inner radial variable
│   ├── every_charge/         response for any mass and charge, Schwarzschild values, worldline couplings
│   └── schwarzschild_check/  independent third-order solution of the vacuum equations
└── figures/              Letter Figs. 1–4, plotting modules and data
```

## Near-horizon series in Gaussian null coordinates (`near_horizon_series/`)

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B gnc_series.py N` | Solves the static, axisymmetric, purely electric Einstein–Maxwell equations level by level in exact rational arithmetic with all free data symbolic, allowing $r^n\log r$ in every resonant channel. `out_gnc_series_N9.txt`: every logarithmic coefficient vanishes identically in the free data through level 9 (`N3`, `N7`: shorter runs). | Level 3: 3 s; level 9: about 7 min. |
| `python -B verify_residual.py 4` | Separate implementation: builds the Ricci tensor and Maxwell equations of the truncated solution with random rational data and checks that each residual scales as $r^{N+1+W}$. Ends with `ALL RESIDUALS SCALE AS EXPECTED`. | 7 s. |
| `python -B check_structure.py 5` | Staticity (vanishing twist), the Majumdar–Papapetrou relation $F+a^2=0$ when the other tower is switched off, the parity $`f_n[-q](x)=(-1)^nf_n[q](-x)`$ behind the odd obstructions, and the level-one kernel with and without the gauge condition. | 14 s. |
| `python -B control_cubic.py 2` | Positive control: a scalar with a cubic potential forces $r^2\log r$, coefficient $\lambda=3q_{1,3}^2/10$. | 2 s. |
| `python -B control_scalar.py 5` | A minimally coupled massless scalar: no logarithm through level 5. | 22 s. |
| `python -B control_fF2.py 3` | The coupling $f(\psi)F^2$ with $f=1-2\psi^2$: $r^3\log r$ with $\lambda=-8q_{1,2}q_{1,3}^2/5$ on the $c=3$ quadrupole of the Majumdar–Papapetrou tower. | 4 s. |
| `python -B kappaF.py` | The invariant ratio of $`[F_{\mu\nu}F^{\mu\nu}]_{r^3\log r,P_2}`$ to $`[F_{\mu\nu}F^{\mu\nu}]_{r,P_2}\psi_1^2`$: $\kappa_F=-24/5$, the coefficient in SM S7. | 4 s. |

## Weyl recursions (`weyl_recursion/`)

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B rn_tides.py --catalog channels.txt --mode B2 B2 B2 > rn_tides.log` | Exact multivariate recursion in Weyl coordinates with seeds of both towers ($c=\ell+1$, $\ell\le6$; $c=\ell-1$, $2\le\ell\le6$) through fifth order in the amplitudes, with the full Reissner–Nordström background: 9,747 nonlinear candidate channels, every logarithmic coefficient of $(U,\Phi,\kappa)$ zero; both quadratures for $\kappa$ and elementary flatness at both poles. `channels.txt` lists every channel; `--mode B2 B2 B2` also prints the explicit cubic quadrupole solution. | 7 s. |
| `python -B -u rn_full_check.py > rn_full_check.log` | Independent recursion in $T=N^{-1}$ and $Y=\Phi-N$ with the Legendre basis: 9,764 targets, 9,722 nonzero sources before projection, no failed projection. | 8 s. |
| `Get["rn_identities.wl"]` | Wolfram: the reduction of the four-dimensional equations, the quadrature identities, the linear modes and their exponents, and spectral checks of the factorization. Transcript in `rn_identities.log`. | Seconds. |

## Matrix factorization (`factorization/`)

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B wh_factorization_check.py` | Order-by-order rational factorization through third order on both hemispheres, the field equations of the extracted matrix, the sign-flipped branch obtained by exchanging the roots, and the first-order fields with the angle-independent residue of the time transformation. Ends with `ALL CHECKS PASSED`. | About 7 min. |
| `python -B check_factorization.py --order 6 --ell-max 5` | Independent factorization with the throat factors removed, in $\mathbb Z[y,z]$: 8,007 amplitude monomials of both towers through sixth order, each checked against the full matrix equation, unit determinant, the coset symmetry, both axes and both quadratures for $\kappa$, with a negative control. Prints a SHA-256 digest of all coefficients and ends with `PASS`. | About 4 min. |
| `Get["local_identities.wl"]` | Wolfram: 17 identities, including the stripped factor products, the linearized operators for arbitrary weight, the Weyl closure identity, both polar quadratures and the ingoing determinant. Transcript in `out_local_identities.txt`. | Seconds. |

## Convergence (`convergence/`)

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B convergence_check.py` | Non-polynomial axis data of order one: exact recursion to weight 12 with every Legendre problem solvable by a polynomial; numerical Wiener–Hopf factorization against the summed series, $10^{-15}$ on the northern cap and $10^{-12}$ at $x=-0.98$; Wiener norm of $\mathcal E$ proportional to $s$. | 5 s. |
| `python -B kappa_polar.py` | Polar form of the quadrature for $\kappa$. | 1 s. |
| `python -B check_series.py --order 64` | Second data set, $\alpha=2/(3-\zeta)$, $\beta=6(\zeta+2)/[5(\zeta+4)]$: the series through weight 64 (degrees $n+1$, exact south-axis values) against a rational factorization at finite $s$ (`rational_jump.py`) at ten points including both axes, agreeing to $7.2\times10^{-21}$ at $s=0.3$, $x=-0.999999$. | 16 s. |
| `Get["verify_identities.wl"]` | Wolfram: 16 identities, including the cancellation of all inverse powers of $\omega$ in $\mathcal E$ for every $x$, the norm constants, the degree bound, both quadratures and the south-axis extraction. Transcript in `out_identities.txt`. | Seconds. |

## Non-axisymmetric tides (`non_axisymmetric/`)

Both implementations solve the static Einstein–Maxwell equations in Gaussian null coordinates with full angular dependence, $M=Q=1$, a round horizon section and vanishing horizon potential, and allow $r^n\log r$ in every resonant channel. $\mathcal Q$, $\mathcal D$, $\mathcal O$ of the Letter's level-four formula are the $\ell=2$ part of the $r^1$ coefficient and the $\ell=1$, $\ell=3$ parts of the $r^2$ coefficient of $a=\Phi/r$ (`A_{1,2}`, `A_{2,1}`, `A_{2,3}` in the files).

Implementation A (`implementation_a/`, spin-weighted spherical harmonics):

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B solve.py 8` | Exact solution through level 8 with all free data symbolic: kernel spins $\ell=n\mp1$ at level $n$, no logarithm through level 3, and every resonant polynomial from level 4 on. Writes `exact_summary.json` (channel counts per level), `exact_logs.json` (all logarithmic coefficients), `exact_jet.json.gz` (the full jet) and `exact_run.json`. | 53 s. |
| `python -B chart_check.py` | Independent substitution of the jet into all ten Einstein and four Maxwell equations in a stereographic chart, as polynomials through level 8 (`exact_coordinate_check.json`). | 36 s. |
| `python -B projection_check.py` | Recovers every resonant component by scalar elimination from the lower-order sources (`exact_projection_check.json`) and writes the example source `witness_source.json`. | 22 s. |
| `python -B audit.py` | Axis data log-free through level 8, exact Reissner–Nordström substitution, no magnetic components (`exact_audit.json`). | 1 s. |
| `wolframscript -file check_witness.wl` | Wolfram integration of the example: north-pole values $\lambda_3=-1/63$, $\lambda_5=95/693$ and $[r^4\log r]F_{\mu\nu}F^{\mu\nu}=-80/33$ (`wolfram_witness.json`). | Under 1 s. |

Implementation B (`implementation_b/`, complex stereographic coordinates; staticity imposed through $k\wedge dk=0$ and $k\wedge F=0$):

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B test_rn.py` | Monopole data reproduce Reissner–Nordström level by level (`out_test_rn.txt`). | 32 s. |
| `python -B level3_general.py` | All level-1 and level-2 data symbolic: the 14 level-3 logarithmic coefficients vanish identically (`out_level3_general.txt`). | About 1.5 min. |
| `python -B main_run.py CASE` | Level 4 for `example` ($\mathcal Q=t_U(n_1^2-n_2^2)/2$, $\mathcal O=t_O P_3(n_3)$, symbolic amplitudes): logarithms $\propto t_U^2t_O$ with north-pole values $-1/63$, $95/693$ and $-80/33$ for $F_{\mu\nu}F^{\mu\nu}$ (`out_main_example.txt`). Controls: `axisZ` and `axisX` (common axis) give zero; `crossed` ($`P_2(n_1)`$, $`P_3(n_3)`$) does not; `examplenum` and `exampleX` export numerical solutions. | 1–2 min per case. |
| `python -B verify_residual.py examplenum` | Does not import the solver: substitutes the exported solution into the full equations at three rational points for $r=2^{-5}\dots2^{-8}$; with the logarithms every residual falls as $r^{5+W}$, without them it does not; the $F_{\mu\nu}F^{\mu\nu}$ coefficient extrapolates to $-80/33$ (`out_verify_residual_examplenum.txt`). | 10 s. |
| `python -B check_formula.py` | The level-four formula for $\lambda_3$ and $\lambda_5$ against this solver for random data of all $m$, including random level-3 data: all 18 components agree exactly (`out_check_formula.txt`). | About 3 min. |

## Scalar control in Weyl coordinates (`scalar_control/`)

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B weyl_series.py` | Exact Frobenius calculation for $R-f(\psi)F_{\mu\nu}F^{\mu\nu}-2(\partial\psi)^2$ through $R^3$, with general $f'''(0)$ and $f''''(0)$. Writes `series.wl` and `weyl_output.txt`, which gives the $r^3\log r$ term of the Maxwell invariant. | 1 s. |
| `wolframscript -file verify_4d.wl` | Rebuilds the four-dimensional metric from `series.wl` and checks every Einstein, Maxwell and scalar equation through $R^3$, including all powers of the logarithm. Output `four_dimensional_check.txt` (all residuals zero). | Seconds. |

## Level-four criterion (`level4_criterion/`)

The 18-by-10 map at fixed quadrupole tests the analytic criterion proved in SM S3. Two least-squares calculations check the individual maps and parity sectors. The scan includes the exact symmetric-power counts and the triangle and tilted-dipole projections. [Methods, numerical conventions and commands](level4_criterion/README.md)

## Level-five quadrupole (`level5_quadrupole/`)

A triaxial pure quadrupole produces both degree-four and degree-six logarithms. Two independent recursions, Cartesian projection and direct sphere integrals give their coefficients. The stored data distinguish a zero free monopole from the full RN monopole $U=-1$. [Coefficients and reproduction commands](level5_quadrupole/README.md)

## Exterior sources (`exterior_sources/`)

The linear Weyl and polar solutions give the transfer map from applied fields. The cubic exterior recurrence evaluates the half-turn example. The same record gives the shell pressure calculation and the sharp regularity of the Maxwell field, scalar and curvature. [Derivations and checks](exterior_sources/README.md)

## Four-derivative EFT (`four_derivative_eft/`)

At first order the static exponents retain their Einstein–Maxwell values. A second-tower tide sources the first-tower solution two radial powers later. The two routes give the operator conventions and the quadrupole and octupole conversions. [Route A](four_derivative_eft/route_a/README.md) · [Route B](four_derivative_eft/route_b/README.md)

## Away from extremality (`away_from_extremality/`)

The cubic response is exact in $k=\sqrt{M^2-Q^2}$ and holds at every charge. A Möbius transformation of the potentials $\Phi\pm N$ charges a Schwarzschild solution of mass $k$ and keeps the quotient three-metric, so one set of rational couplings gives the response of Reissner–Nordström for any $M$ and $Q$. At $Q=0$ the couplings reproduce the octupole coefficient of arXiv:2611.25059 and give the response to two quadrupoles and an octupole, which an independent third-order solution of the vacuum equations confirms. Matching to the worldline effective theory turns this response into the three couplings of Eq. (7), and the same matching reproduces the two octupolar couplings of arXiv:2611.25059. Near extremality the odd part of the response starts at $k^7$ in degrees one and three; in degree five it starts at $k^9$ and measures $\lambda_5$. Direct perturbation theory and inner-region matching give the same coefficients there. [Every charge](away_from_extremality/every_charge/README.md) · [Route A](away_from_extremality/route_a/README.md) · [Route B](away_from_extremality/route_b/README.md) · [Independent check](away_from_extremality/schwarzschild_check/README.md)

## Figures (`figures/`)

Figs. 1–3 are drawn from closed forms that the scripts check against the exact values. Fig. 4 uses the exact polynomials of `love_charge.json`, which `love_charge_data.py` computes from the couplings of route A. The cache `level4_map.npz`, used by `check_examples.py`, contains two functions on the sphere: the unit equilateral triangle ($N=3$ of Fig. 2) and the non-symmetric example from SM S2. [Figures, closed forms and reproduction commands](figures/README.md)
