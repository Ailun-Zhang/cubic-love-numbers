# One tidal resonance, two measurements

For the same applied tide, a Schwarzschild multipole predicts the coefficient of a logarithm in the electromagnetic invariant on an extremal Reissner–Nordström horizon. The [revised Letter](https://arxiv.org/abs/2612.01349) gives the relation in Eq. (4). The example in the End Matter uses an equilateral triangle of sources. Here are the inputs, checks and plotting data for that prediction and for the other results of the revision.

## Check the coefficient without installing packages

From the repository root run

```sh
python -B v2/checks/triangle.py
```

The [script](checks/triangle.py) constructs Cartesian tidal tensors by differentiating homogeneous harmonics and contracts them with exact rational arithmetic. It needs only the Python standard library. The last two entries in each row below are the exterior and horizon amplitudes, respectively.

| Test in a fixed angular frame | $J_1$ | $J_2$ | $\langle Y^2\rangle$ | $D_5$ | $\mathcal H_5$ |
|---|---:|---:|---:|---:|---:|
| Triangle, coefficient of $o_5$ | 6912 | −6912 | 128/385 | 1792/1061775 | 76/11 |
| Derivative at zero tilt, coefficient of $X_5$ per radian | −48600 | −29160 | 15/11 | −1024/3185325 | −304/231 |

The independent Schwarzschild input is the $(2,2,3,5)$ row of Table I of [Parra-Martinez and Podo](https://arxiv.org/abs/2612.04246), in their Appendix D conventions. The conversion to the horizon prediction uses Eq. (4) of the Letter at $k=1$. The direct extremal calculation uses Eq. (6). For the triangle $L_q B_4=-9o+9o_5$, so its degree-five projection gives $9(76/99)=76/11$.

The $(2,2,3,3)$ couplings describe the induced octupole. The action in Eq. (7) of [v1](https://arxiv.org/abs/2612.01349v1) now appears in Eq. (17). Its triangle gives $D_3=(448/2475)o$. The two rows of couplings test different moments of the same tide.

## Reproduce the figures and numerical checks

Use Python 3.12 with the [pinned libraries](../requirements.txt). Run the commands from the root of a fresh checkout. The second command needs no network once the dependencies are installed.

```sh
python -m pip install -r requirements.txt
python -B v2/reproduce.py
```

The default run recomputes the field projections, the high-precision fits and all seven plot files, then compares 14 datasets to the stored data. It works in a temporary directory. To keep the results, supply a **new** directory outside the repository with `--out`. For example,

```sh
python -B v2/reproduce.py --out ../rn-run
python -I make_manifest.py --check
```

- `--mode figures` uses the stored marker data and rebuilds all panels.
- `--mode checks` runs the exact Python checks and radial projections, skipping the plots and the high-precision extrapolations.
- `--mode all` is the default. The regenerated data, logs and plots are in `data/`, `results/` and `figures/` under your output directory. PDF hashes can vary with fonts and plotting software.

See the [data dictionary](data/README.md) for units, normalization, grid definitions and numerical tolerances. The [stored output](results/) includes the coefficients and residuals. The original [radial solver](../away_from_extremality/route_a/) and [horizon polynomials](../non_axisymmetric/implementation_a/exact_logs.json) are used directly from this checkout. The corresponding first-preprint snapshot is [ad7c345](https://github.com/Ailun-Zhang/cubic-love-numbers/tree/ad7c345ea5f4449b46a789831ec606a89c87e690).

## Locate a result

| Paper | Calculation | Independent comparison or output |
|---|---|---|
| Eqs. (3)–(7), (9), SM S2–S6 | [Charge map](checks/AngularResponse.wl), [throat eigenmodes](checks/ThroatModes.wl) and [radial checks](checks/response/radial_checks.wl) | [Independent variational calculation](checks/response/run_all.wl) and [high-precision fits](results/radial_samples.txt) |
| Eqs. (10)–(12), SM S1 and S4 | [STF projections](checks/response/angular_stf.wl) and [quadrupoles](checks/response/quartic_quadrupoles.wl) | [Polarized field equations](checks/response/strong_rows.py) and [direct comparison](checks/response/compare_release.py) |
| Eqs. (13)–(15), Figs. 5 and S1 | [Signed tilt](checks/OrientedTilt.wl) and [correlated shapes](checks/ShapeOrder.wl) | [Twelve projections](checks/tilt_test.py), [132 projections](checks/shape_test.py) and [finite angles](checks/signed_direct.py) |
| Eqs. (16)–(22), Eq. (S51) | [General tensor identity and contractions](checks/EndMatter.wl), [external benchmark](checks/ExternalBenchmark.wl) | [Rational arithmetic](checks/triangle.py), [output](results/triangle.txt) and [checks at both signs of the angle](checks/signed_checks.wl) |
| SM S6–S9, Table S2 | [Horizon harmonics](checks/horizon/harmonic_checks.wl), [radial recursion](checks/horizon/radial_checks.wl), [Weyl equations](checks/horizon/weyl_exterior_checks.wl) | [Archived components](checks/horizon/archive_project.py) and [level-five discriminant](checks/horizon/rank_check.py) |
| SM S10–S11 | [Four-derivative calculations](../four_derivative_eft/) and [extrapolation samples](checks/radial_samples.py) | [Original records](../REPRODUCING.md) and [two choices of input](results/signed_direct.txt) |

The symbolic checks also test specific steps of the all-orders argument. Finite-order calculations alone cannot establish convergence. The proof and the regularity hypotheses are in the Letter and SM S6–S9.

## Wolfram Language

In a fresh Wolfram Language 15 kernel, with the repository root as the working directory, evaluate

```wl
report = Get["v2/verify.wl"];
report["AllPassed"]
report["Status"]
report["Details"]["EndMatter.wl"]
```

The [driver](verify.wl) reports eleven groups. See the [recorded status and exact coefficients](results/wolfram.txt). The response group runs a separate variational derivation and returns the charge, degree-three and degree-five coefficients. To inspect an individual calculation, use `Get` on its file. Run in a clean kernel to avoid definitions of the algebraic variables from other notebooks.

The calculations use four-dimensional static Einstein–Maxwell theory. Angular data are real. The complex cone and spectral parameters serve as algebraic tools. The exterior uses $M>0$, $|Q|<M$ and the real branch $t>1$. Extremal horizon examples use $Q=M>0$. Singular endpoint expressions are evaluated as limits after removing the indicated powers. All examples hold the applied gravitational amplitudes fixed unless the file explicitly specifies an electric input.
