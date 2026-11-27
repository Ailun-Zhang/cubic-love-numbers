# Nonlinear tidal obstructions to smooth extremal Reissner–Nordström horizons: code and data

Reproducibility package for the Letter

> **Nonlinear tidal obstructions to smooth extremal Reissner–Nordström horizons**
> Alan Zhang (Department of Physics and Astronomy, McMaster University, and Perimeter Institute for Theoretical Physics) and Ye Zhou (Institute of Systems and Physical Biology, Shenzhen Bay Laboratory)
> arXiv: *number to be assigned* · archived release: *Zenodo DOI to be assigned*

The repository contains the scripts, stored outputs and run logs for the computed results of the Letter: the theorem on axisymmetric tides, the level-four logarithms of non-axisymmetric tides and the scalar control. The routes are independent: a Gaussian-null-coordinate series, two Weyl-coordinate recursions, two implementations of the matrix factorization, two convergence checks with different data, and a separate non-axisymmetric solver. The companion paper *Horizon resonances, near-extremal thermodynamics and singular non-BPS black holes in Calabi–Yau compactifications* has its own repository, https://github.com/Ailun-Zhang/horizon-resonances.

Run each Python command from its folder with `python -B` and the packages of [requirements.txt](requirements.txt). Several scripts import a module from their own folder, which `python -I` would hide. The stored outputs were produced with Python 3.12, SymPy 1.14.0 and mpmath 1.4.1; the Wolfram files ran in Wolfram Language 15.0. [SMOKE_TESTS.md](SMOKE_TESTS.md) lists the reruns of every Python entry point and their comparison with the stored outputs, [PATCHES.md](PATCHES.md) the edits made to the original records, and `MANIFEST.sha256` the SHA-256 of every file (check with `python -I make_manifest.py --check`).

Notation. In the Gaussian null computations $M=Q=1$ and "level $n$" is the coefficient of $r^n$. The Weyl computations use $s$, $x=\cos\theta$, the potentials $u=A_t+N$, $w=A_t-N$ (or $h=1/u$, $q=w$) and the throat $u=s$, $w=0$ of the Letter, except where a file states the Reissner–Nordström normalization. The coupling $b$ of the scalar control is called `beta` in `scalar_control/` and enters as `FQUAD` $=-b$ in `near_horizon_series/`.

## Layout

```
extremal-rn-tides/
├── near_horizon_series/   Gaussian-null-coordinate series, residual and structure checks, controls
├── weyl_recursion/        two exact recursions in Weyl coordinates
├── factorization/         two implementations of the matrix factorization
├── convergence/           convergence checks with two data sets
├── non_axisymmetric/      level-four logarithms of non-axisymmetric tides (implementations A and B)
└── scalar_control/        the f(ψ)F² control in Weyl coordinates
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
| `python -B kappaF.py` | The invariant ratio of $`[F_{\mu\nu}F^{\mu\nu}]_{r^3\log r,P_2}`$ to $`[F_{\mu\nu}F^{\mu\nu}]_{r,P_2}\psi_1^2`$: $\kappa_F=-24/5$, the coefficient in the Letter. | 4 s. |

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

## License and citation

The code and data are released under the MIT License ([LICENSE](LICENSE)). If you use them, please cite the Letter and this repository ([CITATION.cff](CITATION.cff)).
