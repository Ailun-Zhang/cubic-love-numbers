# Non-axisymmetric tides

[Reproduction guide](../REPRODUCING.md) · [Checks](../SMOKE_TESTS.md)

The [projection test](project_logs.py) integrates the source on the sphere and checks all 40 components of the level-four and level-five formulas in Secs. S6–S7. Run `python -B project_logs.py` in this directory. It reads [the exact logarithms](implementation_a/exact_logs.json). All residuals should vanish, as in the [test output](project_logs_output.txt). The [Cartesian harmonic calculation](harmonic_checks.wl) in the Wolfram driver works directly with polynomials on the sphere.

## Independent angular recursions

Run each set of commands in its own subdirectory of a scratch copy.

Both implementations solve the static Einstein–Maxwell equations in Gaussian null coordinates with full angular dependence, $M=Q=1$, a round horizon section and vanishing horizon potential, and allow $r^n\log r$ in every resonant channel. $\mathcal Q$, $\mathcal D$, $\mathcal O$ of the Letter's level-four formula are the $\ell=2$ part of the $r^1$ coefficient and the $\ell=1$, $\ell=3$ parts of the $r^2$ coefficient of $a=\Phi/r$ (`A_{1,2}`, `A_{2,1}`, `A_{2,3}` in the files).

### [Implementation A](implementation_a/) with spin-weighted spherical harmonics

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B solve.py 8` | Exact solution through level 8 with all free data symbolic: kernel spins $\ell=n\mp1$ at level $n$, no logarithm through level 3, and every resonant polynomial from level 4 on. Writes `exact_summary.json` (channel counts per level), `exact_logs.json` (all logarithmic coefficients), `exact_jet.json.gz` (the full jet) and `exact_run.json`. | 53 s. |
| `python -B chart_check.py` | Independent substitution of the jet into all ten Einstein and four Maxwell equations in a stereographic chart, as polynomials through level 8 (`exact_coordinate_check.json`). | 36 s. |
| `python -B projection_check.py` | Recovers every resonant component by scalar elimination from the lower-order sources (`exact_projection_check.json`) and writes the example source `witness_source.json`. | 22 s. |
| `python -B audit.py` | Axis data log-free through level 8, exact Reissner–Nordström substitution, no magnetic components (`exact_audit.json`). | 1 s. |
| `wolframscript -file check_witness.wl` | Wolfram integration of the example: north-pole values $\lambda_3=-1/63$, $\lambda_5=95/693$ and $[r^4\log r]F_{\mu\nu}F^{\mu\nu}=-80/33$ (`wolfram_witness.json`). | Under 1 s. |

### [Implementation B](implementation_b/) in complex stereographic coordinates

Staticity is imposed through $k\wedge dk=0$ and $k\wedge F=0$.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B test_rn.py` | Monopole data reproduce Reissner–Nordström level by level (`out_test_rn.txt`). | 32 s. |
| `python -B level3_general.py` | All level-1 and level-2 data symbolic: the 14 level-3 logarithmic coefficients vanish identically (`out_level3_general.txt`). | About 1.5 min. |
| `python -B main_run.py CASE` | Level 4 for `example` ($\mathcal Q=t_U(n_1^2-n_2^2)/2$, $\mathcal O=t_O P_3(n_3)$, symbolic amplitudes): logarithms $\propto t_U^2t_O$ with north-pole values $-1/63$, $95/693$ and $-80/33$ for $F_{\mu\nu}F^{\mu\nu}$ (`out_main_example.txt`). Controls: `axisZ` and `axisX` (common axis) give zero; `crossed` ($`P_2(n_1)`$, $`P_3(n_3)`$) does not; `examplenum` and `exampleX` export numerical solutions. | 1–2 min per case. |
| `python -B verify_residual.py examplenum` | Does not import the solver: substitutes the exported solution into the full equations at three rational points for $r=2^{-5}\dots2^{-8}$; with the logarithms every residual falls as $r^{5+W}$, without them it does not; the $F_{\mu\nu}F^{\mu\nu}$ coefficient extrapolates to $-80/33$ (`out_verify_residual_examplenum.txt`). | 10 s. |
| `python -B check_formula.py` | The level-four formula for $\lambda_3$ and $\lambda_5$ against this solver for random data of all $m$, including random level-3 data: all 18 components agree exactly (`out_check_formula.txt`). | About 3 min. |
