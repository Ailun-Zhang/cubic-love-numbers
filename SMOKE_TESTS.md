# Smoke tests

Date: 2026-11-27. Python 3.12.13 (conda-forge build) on Windows 11 x86-64 with the package versions of [requirements.txt](requirements.txt); the runs set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `PYTHONUTF8=1`. Times are wall seconds.

In the earlier six-record check, the records were copied to a scratch directory and every Python entry point below was run there with `python -B` from its folder; the regenerated outputs were compared with the stored ones after removing lines that report timings or software versions. Every run exited with 0 and every compared output is identical. The stored `rn_tides.log` corresponds to the command with `--mode B2 B2 B2` given below. The runs were made on the same files while they formed the folder `symbolic/reissner_nordstrom_tides/` of the companion paper's repository; the only later changes are two docstrings ([PATCHES.md](PATCHES.md)).

| ID | Folder | Command | Time (s) | Exit | Compared outputs |
|---|---|---|---:|---:|---|
| N1 | `near_horizon_series` | `python -B gnc_series.py 3` | 2.8 | 0 | identical: `out_gnc_series_N3.txt` |
| N2 | `near_horizon_series` | `python -B gnc_series.py 9` | 402.0 | 0 | identical: `out_gnc_series_N9.txt` |
| N3 | `near_horizon_series` | `python -B verify_residual.py 4` | 7.1 | 0 | identical: `out_verify_residual_N4.txt` |
| N4 | `near_horizon_series` | `python -B check_structure.py 5` | 14.1 | 0 | identical: `out_check_structure_N5.txt` |
| N5 | `near_horizon_series` | `python -B control_cubic.py 2` | 1.7 | 0 | identical: `out_control_cubic_N2.txt` |
| N6 | `near_horizon_series` | `python -B control_scalar.py 5` | 21.9 | 0 | identical: `out_control_scalar_N5.txt` |
| N7 | `near_horizon_series` | `python -B control_fF2.py 3` | 3.6 | 0 | identical: `out_control_fF2_N3.txt` |
| N8 | `near_horizon_series` | `python -B kappaF.py` | 3.7 | 0 | identical: `out_kappaF.txt` |
| N9 | `weyl_recursion` | `python -B rn_tides.py --catalog channels.txt --mode B2 B2 B2` | 6.9 | 0 | identical: `channels.txt`, `rn_tides.log` |
| N10 | `weyl_recursion` | `python -B -u rn_full_check.py` | 7.7 | 0 | identical: `rn_full_check.log` |
| N11 | `factorization` | `python -B wh_factorization_check.py` | 395.4 | 0 | identical: `out_wh_factorization_check.txt` |
| N12 | `factorization` | `python -B check_factorization.py --order 6 --ell-max 5` | 233.3 | 0 | identical: `out_factorization.txt` |
| N13 | `convergence` | `python -B convergence_check.py` | 5.4 | 0 | identical: `out_convergence_check.txt` |
| N14 | `convergence` | `python -B kappa_polar.py` | 0.7 | 0 | identical: `out_kappa_polar.txt` |
| N15 | `convergence` | `python -B check_series.py --order 64` | 16.3 | 0 | identical: `out_series.txt` |
| N16 | `scalar_control` | `python -B weyl_series.py` | 0.4 | 0 | identical: `weyl_output.txt`, `series.wl` |
| N17 | `non_axisymmetric/implementation_a` | `python -B solve.py 8` | 53.2 | 0 | identical: `exact_summary.json` |
| N18 | `non_axisymmetric/implementation_a` | `python -B chart_check.py` | 36.2 | 0 | identical: `exact_coordinate_check.json` |
| N19 | `non_axisymmetric/implementation_a` | `python -B projection_check.py` | 21.7 | 0 | identical: `exact_projection_check.json`, `witness_source.json` |
| N20 | `non_axisymmetric/implementation_a` | `python -B audit.py` | 1.2 | 0 | identical: `exact_audit.json` |
| N21 | `non_axisymmetric/implementation_b` | `python -B test_rn.py` | 32.0 | 0 | identical: `out_test_rn.txt` |
| N22 | `non_axisymmetric/implementation_b` | `python -B level3_general.py` | 98.6 | 0 | identical: `out_level3_general.txt` |
| N23 | `non_axisymmetric/implementation_b` | `python -B main_run.py example` | 120.8 | 0 | identical: `out_main_example.txt` |
| N24 | `non_axisymmetric/implementation_b` | `python -B main_run.py examplenum` | 70.9 | 0 | identical: `out_main_examplenum.txt` |
| N25 | `non_axisymmetric/implementation_b` | `python -B verify_residual.py examplenum` | 9.6 | 0 | identical: `out_verify_residual_examplenum.txt` |
| N26 | `non_axisymmetric/implementation_b` | `python -B check_formula.py` | 189.2 | 0 | identical: `out_check_formula.txt` |

## Complete repository rerun

117 command cases ran in isolated copies on Windows, using CPython 3.12.13 and Wolfram Language 15.0.0. All exited zero within the 1200 s limit. 112 passed the indicated comparisons or checks. The three archived transcripts for the rotated or crossed examples lack an additional harmonic table. One single-threaded floating-point value differs by one unit in the last place. The raw polar-gauge diagnostic prints a failed comparison. Each is identified below. Timings include process startup and reflect concurrent runs.

The default environment was `PYTHONUTF8=1` with one OpenBLAS, OMP and MKL thread. The second EFT-number run used the default machine thread settings. Python commands used `-B`. Every Wolfram source ran with `wolframscript -file`. For return-valued files, a separate local `Get` captured the result or printed expressions for comparison with the stored transcript. For entry points without archived files the table names the value or identity that was checked. A library-only invocation checks loading; the calculation is exercised by its caller.

Byte comparisons used streaming hashes. Separate comparisons decoded text, retained non-timing fields on timing lines, compared JSON members and decompressed jets, or removed the PDF creation date as specified in each row. The stored outputs are the reference copies. The five direct Python dependencies and their versions are in [requirements.txt](requirements.txt).

### Existing six records

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| O01 | `near_horizon_series` | `python -B gnc_series.py 9` | 652.9 | 0 | `out_gnc_series_N9.txt` — timings only. | Pass |
| O02 | `near_horizon_series` | `python -B gnc_series.py 3` | 3.8 | 0 | `out_gnc_series_N3.txt` — timings only. | Pass |
| O03 | `near_horizon_series` | `python -B gnc_series.py 7` | 105.2 | 0 | `out_gnc_series_N7.txt` — timings only. | Pass |
| O04 | `near_horizon_series` | `python -B verify_residual.py 4` | 9.0 | 0 | `out_verify_residual_N4.txt` — byte-identical. | Pass |
| O05 | `near_horizon_series` | `python -B check_structure.py 5` | 19.8 | 0 | `out_check_structure_N5.txt` — byte-identical. | Pass |
| O06 | `near_horizon_series` | `python -B control_cubic.py 2` | 2.1 | 0 | `out_control_cubic_N2.txt` — timings only. | Pass |
| O07 | `near_horizon_series` | `python -B control_scalar.py 5` | 31.5 | 0 | `out_control_scalar_N5.txt` — timings only. | Pass |
| O08 | `near_horizon_series` | `python -B control_fF2.py 3` | 4.6 | 0 | `out_control_fF2_N3.txt` — timings only. | Pass |
| O09 | `near_horizon_series` | `python -B kappaF.py` | 5.0 | 0 | `out_kappaF.txt` — byte-identical. | Pass |
| O10 | `factorization` | `python -B wh_factorization_check.py` | 668.6 | 0 | `out_wh_factorization_check.txt` — byte-identical. | Pass |
| O11 | `factorization` | `python -B check_factorization.py --order 6 --ell-max 5` | 370.0 | 0 | `out_factorization.txt` — identical decoded text. | Pass |
| O12 | `factorization` | `wolframscript -file local_identities.wl` | 4.2 | 0 | `out_local_identities.txt` — identical decoded text. | Pass |
| O13 | `weyl_recursion` | `python -B rn_tides.py --catalog channels.txt --mode B2 B2 B2` | 9.9 | 0 | `channels.txt`, `rn_tides.log` — byte-identical. | Pass |
| O14 | `weyl_recursion` | `python -B rn_full_check.py` | 11.0 | 0 | `rn_full_check.log` — byte-identical. | Pass |
| O15 | `weyl_recursion` | `wolframscript -file rn_identities.wl` | 3.6 | 0 | `rn_identities.log` — same returned expression/text after removing transcript formatting. | Pass |
| O16 | `convergence` | `python -B convergence_check.py` | 8.6 | 0 | `out_convergence_check.txt` — byte-identical. | Pass |
| O17 | `convergence` | `python -B kappa_polar.py` | 0.9 | 0 | `out_kappa_polar.txt` — byte-identical. | Pass |
| O18 | `convergence` | `python -B check_series.py --order 64` | 23.3 | 0 | `out_series.txt` — byte-identical. | Pass |
| O19 | `convergence` | `wolframscript -file verify_identities.wl` | 3.6 | 0 | `out_identities.txt` — identical decoded text. | Pass |
| O20 | `convergence` | `python -B rational_jump.py` | 0.1 | 0 | import-only module; exercised by check_series.py. | Pass |
| O21 | `scalar_control` | `python -B weyl_series.py` | 0.6 | 0 | `series.wl`, `weyl_output.txt` — byte-identical. | Pass |
| O22 | `scalar_control` | `wolframscript -file verify_4d.wl` | 4.6 | 0 | `four_dimensional_check.txt` — byte-identical. | Pass |
| O23 | `scalar_control` | `wolframscript -file series.wl` | 3.3 | 0 | series loads; full series checked by verify_4d.wl. | Pass |
| O24 | `non_axisymmetric/implementation_a` | `python -B solve.py 8` | 87.4 | 0 | `exact_jet.json.gz` — identical decompressed jet. `exact_logs.json` — byte-identical. `exact_run.json` — timings only. `exact_summary.json` — timing fields and line endings only. | Pass |
| O25 | `non_axisymmetric/implementation_a` | `python -B chart_check.py` | 60.9 | 0 | `exact_coordinate_check.json` — timings only. | Pass |
| O26 | `non_axisymmetric/implementation_a` | `python -B projection_check.py` | 38.2 | 0 | `exact_projection_check.json` — timings only. `witness_source.json` — byte-identical. | Pass |
| O27 | `non_axisymmetric/implementation_a` | `python -B audit.py` | 2.0 | 0 | `exact_audit.json` — timings only. | Pass |
| O28 | `non_axisymmetric/implementation_a` | `python -B indicial.py` | 0.8 | 0 | indicial nullspaces and source projections printed. | Pass |
| O29 | `non_axisymmetric/implementation_a` | `wolframscript -file check_witness.wl` | 4.5 | 0 | `wolfram_witness.json` — timings only. | Pass |
| O30 | `non_axisymmetric/implementation_b` | `python -B test_rn.py` | 56.2 | 0 | `out_test_rn.txt` — timings only. | Pass |
| O31 | `non_axisymmetric/implementation_b` | `python -B level3_general.py` | 178.6 | 0 | `out_level3_general.txt` — timings only. | Pass |
| O32 | `non_axisymmetric/implementation_b` | `python -B main_run.py example` | 221.7 | 0 | `out_main_example.txt` — timings only. | Pass |
| O33 | `non_axisymmetric/implementation_b` | `python -B main_run.py axisZ` | 122.1 | 0 | `out_main_axisZ.txt` — timings only. | Pass |
| O34 | `non_axisymmetric/implementation_b` | `python -B main_run.py axisX` | 184.7 | 0 | `out_main_axisX.txt` — extra harmonic table; stored lines match apart from timing. `solution_axisX.json` — byte-identical. | Fail, stored-output comparison |
| O35 | `non_axisymmetric/implementation_b` | `python -B main_run.py crossed` | 106.0 | 0 | `out_main_crossed.txt` — extra harmonic table; stored lines match apart from timing. `solution_crossed.json` — byte-identical. | Fail, stored-output comparison |
| O36 | `non_axisymmetric/implementation_b` | `python -B main_run.py examplenum` | 114.2 | 0 | `out_main_examplenum.txt` — timings only. `solution_examplenum.json` — byte-identical. | Pass |
| O37 | `non_axisymmetric/implementation_b` | `python -B main_run.py exampleX` | 131.6 | 0 | `out_main_exampleX.txt` — extra harmonic table; stored lines match apart from timing. `solution_exampleX.json` — byte-identical. | Fail, stored-output comparison |
| O38 | `non_axisymmetric/implementation_b` | `python -B verify_residual.py examplenum` | 15.7 | 0 | `out_verify_residual_examplenum.txt` — byte-identical. | Pass |
| O39 | `non_axisymmetric/implementation_b` | `python -B check_formula.py` | 240.9 | 0 | `out_check_formula.txt` — timings only. | Pass |
| O40 | `non_axisymmetric/implementation_a` | `python -B channels.py` | <0.1 | 0 | import-only module; exercised by its record driver. | Pass |
| O41 | `non_axisymmetric/implementation_a` | `python -B gnc.py` | <0.1 | 0 | import-only module; exercised by its record driver. | Pass |
| O42 | `non_axisymmetric/implementation_a` | `python -B sphere.py` | <0.1 | 0 | import-only module; exercised by its record driver. | Pass |
| O43 | `non_axisymmetric/implementation_b` | `python -B gnc_nonaxis.py` | 0.3 | 0 | import-only module; exercised by its record driver. | Pass |

### New records

#### Level-four criterion

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| K01 | `level4_criterion` | `python -B check_criterion.py` | 0.7 | 0 | No archived output file. triaxial ranks 7/7 and 3/3; axial kernel aligns with P3 and z. | Pass |
| K02 | `level4_criterion` | `python -B check_criterion2.py` | 0.8 | 0 | No archived output file. five formula residuals, maximum 2.84e-14. | Pass |
| K03 | `level4_criterion` | `python -B kernel_scan.py` | 1.3 | 0 | `kernel_scan_output.txt` — byte-identical. | Pass |

#### Level-five quadrupole

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| L01 | `level5_quadrupole/B5` | `python -B run.py --t symbolic --monopole 0` | 687.1 | 0 | `jet_tsymbolic_m0.json` — byte-identical. `tsymbolic_m0.json` — identical JSON values (member order differs). `tsymbolic_m0.txt` — timings only. | Pass |
| L02 | `level5_quadrupole/B5` | `python -B run.py --cubic` | 264.8 | 0 | `jet_t0_m0_cubic.json` — byte-identical. `t0_m0_cubic.json` — identical JSON values (member order differs). `t0_m0_cubic.txt` — timings only. | Pass |
| L03 | `level5_quadrupole/B5` | `python -B run.py --cubic-do` | 111.1 | 0 | `jet_t0_m0_cubic_do.json` — byte-identical. `t0_m0_cubic_do.json` — identical JSON values (member order differs). `t0_m0_cubic_do.txt` — timings only. | Pass |
| L04 | `level5_quadrupole/B5` | `python -B run.py --t 0 --monopole -1` | 172.0 | 0 | `jet_t0_m-1.json` — byte-identical. `t0_m-1.json` — identical JSON values (member order differs). `t0_m-1.txt` — timings only. | Pass |
| L05 | `level5_quadrupole/B5` | `python -B run.py --t 0 --monopole 0` | 160.1 | 0 | `jet_t0_m0.json` — byte-identical. `t0_m0.json` — identical JSON values (member order differs). `t0_m0.txt` — timings only. | Pass |
| L06 | `level5_quadrupole/B5` | `python -B residuals.py tsymbolic_m0` | 28.6 | 0 | `residual_tsymbolic_m0.json` — timings only. | Pass |
| L07 | `level5_quadrupole/B5` | `python -B residuals.py t0_m0_cubic` | 7.0 | 0 | `residual_t0_m0_cubic.json` — timings only. | Pass |
| L08 | `level5_quadrupole/B5` | `python -B residuals.py t0_m0_cubic_do` | 6.3 | 0 | `residual_t0_m0_cubic_do.json` — timings only. | Pass |
| L09 | `level5_quadrupole/B5` | `python -B residuals.py t0_m-1` | 4.0 | 0 | `residual_t0_m-1.json` — timings only. | Pass |
| L10 | `level5_quadrupole/B5` | `python -B residuals.py t0_m0` | 3.9 | 0 | `residual_t0_m0.json` — timings only. | Pass |
| L11 | `level5_quadrupole/B5` | `python -B real_chart.py` | 4.7 | 0 | `real_chart.json` — byte-identical. | Pass |
| L12 | `level5_quadrupole/A5` | `python -B run_level5.py` | 5.2 | 0 | `coordinate_residual.json`, `diagonal.json`, `full_logs.json`, `pure_sources.json`, `recoupling.json`, `witness_source.json` — byte-identical. `full_jet.json.gz` — identical decompressed jet. `full_projection_check.json`, `full_run.json`, `full_summary.json` — timings only. | Pass |
| L13 | `level5_quadrupole/C5` | `python -B cubic.py` | 2.0 | 0 | `cubic.json` — byte-identical. | Pass |
| L14 | `level5_quadrupole/C5` | `python -B compare_b.py` | 0.7 | 0 | `b_comparison.json` — byte-identical. | Pass |
| L15 | `level5_quadrupole/C5` | `wolframscript -file verify_gaunt.wl` | 3.2 | 0 | `gaunt_check.json` — byte-identical. A5 level-five log present. | Pass |
| L16 | `level5_quadrupole` | `python -B quadrupole_covariants.py` | 1.1 | 0 | `cartesian_quadrupole.json` — byte-identical. | Pass |
| L17 | `level5_quadrupole` | `wolframscript -file verify_quadrupole.wl` | 4.3 | 0 | `wolfram_quadrupole.json` — byte-identical. | Pass |
| L18 | `level5_quadrupole/B5` | `python -B first_variation.py` | <0.1 | 0 | No archived output file. import-only module; exercised by its record driver. | Pass |
| L19 | `level5_quadrupole/C5` | `wolframscript -file verify_gaunt.wl` | 3.0 | 0 | `gaunt_check.json` — byte-identical. Archived level-eight log only (A5 output absent). | Pass |

#### Exterior sources

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| E01 | `exterior_sources` | `python -B balance_check.py` | 1.0 | 0 | `balance_python_output.txt` — identical decoded text. | Pass |
| E02 | `exterior_sources` | `wolframscript -file balance_check.wl` | 4.1 | 0 | `balance_check_output.txt` — same returned expression/text after removing transcript formatting. | Pass |
| E03 | `exterior_sources` | `python -B exterior_4d_residual.py` | 19.4 | 0 | `exterior_4d_residual.txt` — byte-identical. | Pass |
| E04 | `exterior_sources` | `python -B exterior_4d_residual.py --all-m` | 332.6 | 0 | `exterior_all_m.txt` — timings only. | Pass |
| E05 | `exterior_sources` | `python -B exterior_cubic_check.py` | 3.6 | 0 | `exterior_cubic_output.txt` — byte-identical. | Pass |
| E06 | `exterior_sources` | `wolframscript -file exterior_polar_check.wl` | 4.3 | 0 | `exterior_polar_output.txt` — identical decoded text. | Pass |
| E07 | `exterior_sources` | `wolframscript -file linear_weyl_check.wl` | 4.6 | 0 | `linear_weyl_output.txt` — identical decoded text. | Pass |
| E08 | `exterior_sources` | `python -B regularity_check.py` | 11.7 | 0 | `regularity_check_output.txt` — identical decoded text. | Pass |
| E09 | `exterior_sources` | `wolframscript -file regularity_check.wl` | 5.4 | 0 | `regularity_wolfram_output.txt` — same returned expression/text after removing transcript formatting. | Pass |

#### Four-derivative EFT

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| F01 | `four_derivative_eft/route_a` | `wolframscript -file verify_eft.wl` | 7.5 | 0 | `bg_level3_results.txt`, `bg_results.txt`, `polar_frobenius_output.txt`, `polar_indicial_output.txt`, `resonance_pairing_output.txt`, `rg_and_basis_output.txt`, `verification_summary.txt` — byte-identical. | Pass |
| F02 | `four_derivative_eft/route_a` | `wolframscript -file bg_level3.wl` | 5.8 | 0 | `bg_level3_results.txt` — byte-identical. | Pass |
| F03 | `four_derivative_eft/route_a` | `wolframscript -file bg_verify.wl` | 4.8 | 0 | `bg_results.txt` — byte-identical. | Pass |
| F04 | `four_derivative_eft/route_a` | `wolframscript -file diag_f4_linear.wl` | 4.4 | 0 | `diag_f4_linear_output.txt` — same returned expression/text after removing transcript formatting. | Pass |
| F05 | `four_derivative_eft/route_a` | `wolframscript -file diag_invariant.wl` | 5.6 | 0 | `diag_invariant_output.txt` — same returned expression/text after removing transcript formatting. | Pass |
| F06 | `four_derivative_eft/route_a` | `python -B diag_verify.py` | 0.7 | 0 | `diag_numerical_output.txt` — identical decoded text. | Pass |
| F07 | `four_derivative_eft/route_a` | `python -B eft_numbers.py` | 3.8 | 0 | `eft_crossover.png` — byte-identical. `eft_numbers_output.txt` — one ULP in north-pole lambda3; default BLAS rerun matches bytes. single-thread BLAS. | Fail, stored-output comparison |
| F08 | `four_derivative_eft/route_a` | `wolframscript -file polar_frobenius.wl` | 5.6 | 0 | `polar_frobenius_output.txt` — byte-identical. | Pass |
| F09 | `four_derivative_eft/route_a` | `wolframscript -file polar_indicial.wl` | 4.2 | 0 | `polar_indicial_output.txt` — byte-identical. | Pass |
| F10 | `four_derivative_eft/route_a` | `python -B polar_tensor_numeric.py` | 0.6 | 0 | `polar_tensor_numeric_output.txt` — byte-identical. | Pass |
| F11 | `four_derivative_eft/route_a` | `wolframscript -file resonance_pairing.wl` | 4.2 | 0 | `resonance_pairing_output.txt` — byte-identical. | Pass |
| F12 | `four_derivative_eft/route_a` | `wolframscript -file rg_and_basis.wl` | 4.3 | 0 | `rg_and_basis_output.txt` — byte-identical. | Pass |
| F13 | `four_derivative_eft/route_b` | `wolframscript -file eft_linear_log_action.wl` | 26.7 | 0 | No archived output file. quadrupole action ratio -24(20 A1 + 11 A3)/35. | Pass |
| F14 | `four_derivative_eft/route_b` | `wolframscript -file eft_linear_log_nled_eom.wl` | 14.3 | 0 | No archived output file. NLED ratios for degrees 2–5, including -4872 A1/143. | Pass |
| F15 | `four_derivative_eft/route_b` | `wolframscript -file eft_nled_exact_polynomial.wl` | 4.9 | 0 | No archived output file. five zero equation residuals and the exact indicial polynomial. | Pass |
| F16 | `four_derivative_eft/route_b` | `wolframscript -file eft_riemFF_check.wl` | 17.6 | 0 | No archived output file. direct Riemann coupling gives -744 d/35. | Pass |
| F17 | `four_derivative_eft/route_b` | `wolframscript -file eft_throat_first_order.wl` | 46.7 | 0 | No archived output file. first-order shifts, cosmological and sextic checks. | Pass |
| F18 | `four_derivative_eft/route_a` | `python -B eft_numbers.py` | 1.1 | 0 | `eft_crossover.png`, `eft_numbers_output.txt` — byte-identical. default BLAS thread settings. | Pass |

#### Away from extremality: routes A and B

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| T01 | `away_from_extremality/route_a` | `python -B coefficients.py` | 1.4 | 0 | `angular_coefficients.json` — byte-identical. printed angular table also stored as JSON. | Pass |
| T02 | `away_from_extremality/route_a` | `python -B direct_fields.py` | 1.1 | 0 | No archived output file. triangle strong equations at k=9/40, degrees 3 and 5. | Pass |
| T03 | `away_from_extremality/route_a` | `python -B extremal_axis.py` | 5.5 | 0 | `extremal_axis_output.txt` — byte-identical. | Pass |
| T04 | `away_from_extremality/route_a` | `wolframscript -file geometry_check.wl` | 4.5 | 0 | `wolfram_output.txt` — same returned expression/text after removing transcript formatting. | Pass |
| T05 | `away_from_extremality/route_a` | `python -B numerical_check.py` | 5.3 | 0 | `numerical_output.txt` — byte-identical. | Pass |
| T06 | `away_from_extremality/route_a` | `python -B radial_kernel.py` | 0.7 | 0 | `quadratic_output.txt` — byte-identical. | Pass |
| T07 | `away_from_extremality/route_a` | `python -B reconstruct.py` | 12.3 | 0 | `solution_examples.json`, `reconstruction_output.txt` — byte-identical. | Pass |
| T08 | `away_from_extremality/route_a` | `python -B response.py` | 2.1 | 0 | `example_output.txt` — byte-identical. | Pass |
| T09 | `away_from_extremality/route_a` | `python -B verify_coefficients.py` | 7.3 | 0 | `direct_coefficients_output.txt` — byte-identical. | Pass |
| T10 | `away_from_extremality/route_a` | `wolframscript -file wolfram_checks.wl` | 8.1 | 0 | `wolfram_output.txt` — same returned expression/text after removing transcript formatting. | Pass |
| T11 | `away_from_extremality/route_b` | `python -B lin_inner.py` | 103.1 | 0 | `lin_inner.pkl` — generated locally, no archived copy. linear inner equations; lin_inner.pkl consumed by lin_solve.py. | Pass |
| T12 | `away_from_extremality/route_b` | `python -B check_legendre.py` | 1.1 | 0 | No archived output file. R′(2)=4/45 and R′(4)=64/11025; tails 2/15 and 8/315. | Pass |
| T13 | `away_from_extremality/route_b` | `python -B eval_forms.py` | 18.5 | 0 | No archived output file. angular examples and common-axis zeros. | Pass |
| T14 | `away_from_extremality/route_b` | `python -B ext_k2.py` | 1.6 | 0 | No archived output file. linear profiles Q, O and D. | Pass |
| T15 | `away_from_extremality/route_b` | `python -B fit_k2.py` | 211.0 | 0 | `fit_results.pkl` — generated locally, no archived copy. six gauge-subtracted data sets; both level-four forms and both Xi forms. | Pass |
| T16 | `away_from_extremality/route_b` | `python -B gauge_log.py` | 0.6 | 0 | No archived output file. library import; angular gauge subtraction exercised by fit_k2.py. | Pass |
| T17 | `away_from_extremality/route_b` | `python -B level3_check.py` | 29.4 | 0 | No archived output file. two level-three examples; gauge-subtracted logs zero. | Pass |
| T18 | `away_from_extremality/route_b` | `python -B momentum_check.py` | 68.8 | 0 | No archived output file. both momentum-constraint violation lists empty. | Pass |
| T19 | `away_from_extremality/route_b` | `python -B run_k2.py` | 28.2 | 0 | No archived output file. unsubtracted degree-five check prints False; degree seven survives in this gauge. | Fail, printed check |
| T20 | `away_from_extremality/route_b` | `python -B lin_solve.py` | 2.9 | 0 | No archived output file. regular modes for degrees 1, 2 and 3 from regenerated lin_inner.pkl. | Pass |

#### Figure 1

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| G01 | `figures` | `python -B level4_map.py` | 0.9 | 0 | `level4_map.npz` — byte-identical. Eq. (2) map residual 6.7e-13; non-symmetric pole -80/33. | Pass |
| G02 | `figures` | `python -B check_examples.py` | 0.9 | 0 | `level4_map.npz` — byte-identical. three example families agree within 3.2e-14. | Pass |
| G03 | `figures` | `python -B figRN1.py` | 3.3 | 0 | `figRN1_tides.pdf` — PDF creation date only. `figRN1_tides_300dpi.png`, `figRN1_tides_600dpi.png`, `figRN1_tides_check.txt` — byte-identical. | Pass |
| G04 | `figures` | `python -B figcheck.py` | 0.1 | 0 | No archived output file. import-only module; exercised by its record driver. | Pass |
| G05 | `figures` | `python -B pubstyle.py` | 0.2 | 0 | No archived output file. import-only module; exercised by its record driver. | Pass |

The degree-six factorization checks 8,007 monomials cumulatively over degrees one through six, including 5,005 of degree six. SM S4 calls the 8,007 monomials “sextic.” The two Weyl tabulations count 9,747 nonlinear candidates and 9,764 total targets including 17 linear ones. The separate third-order matrix factorization does not enumerate this sixth-order catalogue.

In a separate symbolic comparison, substitution of the returned expressions into the two forms of $\kappa_2$, the NLED ratios at degrees 2–5 and the NLED characteristic polynomial gave exact zero residuals. For the kernel scan, integration of the real Legendre-derivative modes on $-1\le z\le1$ gave $-1/14$, $19(1-9z^2)/44$, $(1-5z^2)/7$ and $32\pi/1029$ after removing the stated angular factors. The weight-count differences at spins 4 and 6 were both 2.

The unmodified route-B action file selects `lval=2`. The additional Weyl-coupling value quoted for degree five in its README was not rerun with a changed parameter. The NLED file checks the quartic electromagnetic coupling at degrees 2–5. SM S8 gives the cubic common-axis cancellation; higher tidal orders and an independent absolute free-energy normalization remain open.

## Records added on 2026-11-27: higher levels, regular polygons and Fig. 1(b)

Same conditions as above; every command run with `python -B` from the folder in its row.

| ID | Folder | Command | Time (s) | Exit | Compared outputs |
|---|---|---|---:|---:|---|
| H1 | `higher_levels` | `python -B extract_maps_A.py` | 0.6 | 0 | identical: stdout and `out_maps_A.txt`, `maps_A.json` |
| H2 | `higher_levels` | `python -B solver_B.py 4 2 mp` | 38.5 | 0 | `runs_B/c4_m2_mp.json` identical except the run time |
| H3 | `higher_levels` | `python -B compare_A_B.py` | 0.3 | 0 | 22 maps agree with A; 39 maps injective |
| H4 | `higher_levels` | `python -B check_closed_form_c9.py` | 0.3 | 0 | 12 entries at $c=9$ agree with the closed form |
| H5 | `higher_levels` | `python -B level5_level3_data.py` | 465.4 | 0 | common factor $(t-1)^2(t+2)^2(2t+1)^2$ for $s=0$ and $s=-1$ |
| D1 | `higher_levels/derivation` | `python -B derive_field/all_m.py` | 3.6 | 0 | identical: `derive_field/all_m.json` |
| D2 | `higher_levels/derivation` | `python -B derive_field/check_recurrence.py` | 46.9 | 0 | identical: `derive_field/residual_checks.json` |
| D3 | `higher_levels/derivation` | `python -B polar/quotient.py` | 8.6 | 0 | identical: `polar/polar_check.json` |
| D4 | `higher_levels/derivation` | `python -B polar/quotient.py --finite` | 1.8 | 0 | identical: `polar/polar_finite.json` |
| D5 | `higher_levels/derivation` | `python -B verify/symbolic_polar.py` | 6.9 | 0 | `verify/symbolic_polar.json` identical except the computation times |
| D6 | `higher_levels/derivation` | `python -B verify/polar_kernel.py` | 0.5 | 0 | identical: `verify/polar_kernel.json` |
| D7 | `higher_levels/derivation` | `python -B fit_entries/fit.py` | 0.4 | 0 | identical: `fit_entries/result.json` |
| D8 | `higher_levels/derivation` | `python -B fit_entries/fit.py --test` | 0.4 | 0 | `fit_entries/held_out_checks.json` now also checks the 12 entries at $c=9$ (144 in total, all agree) |
| D9 | `higher_levels/derivation` | `python -B verify/extract_a.py` | 0.5 | 0 | identical: `verify/a_extract.json`, `verify/a_audit.json` |
| D10 | `higher_levels/derivation` | `python -B verify/compare.py --require-complete` | 0.1 | 0 | all 72 runs of `jobs_B.txt`; 152 distinct entries for $c=2,\ldots,9$ agree with the closed form |
| D11 | `higher_levels/derivation` | `python -B check_identity.py` | 0.5 | 0 | identical: `identity_checks.json` |
| P1 | `regular_polygons` | `python -B ngon_logs_A.py` | 1.5 | 0 | identical: stdout and `out_a_ngon.txt` |
| P2 | `regular_polygons` | `python -B fit_closed_forms.py` | 0.5 | 0 | identical: stdout and `out_closed_forms.txt` |
| P3 | `regular_polygons` | `python -B ngon_B.py 4` | 8.6 | 0 | `out_b_N4.txt`, `res_b_N4.json` identical except the run times |
| F1 | `figures` | `python -B figRN1.py` | 7.8 | 0 | both PNGs identical to the Letter files; layout report without problems |

The implementation-B runs in `runs_B/` took between 1 s ($c=3$) and 1340 s ($c=9$, $m=1$) each, and those of `regular_polygons` between 3 s ($N=3$) and 369 s ($N=10$).

## Records added on 2026-12-01: every charge and the Schwarzschild check

The folder `small_temperature/` was renamed `away_from_extremality/`. The rows of routes A and B above were run before the renaming, and their scripts were not changed. The commands below were run on 2026-12-01 from this copy with the same settings. Each was run twice, and the second run reproduced the stored output.

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| L1 | `away_from_extremality/every_charge` | `python -B verify_text_numbers.py` | 3.0 | 0 | `verify_text_numbers_output.txt` — byte-identical. 37 of 37 checks passed. | Pass |
| L2 | `away_from_extremality/every_charge` | `python -B all_charge.py` | 2.1 | 0 | `all_charge_output.txt` — byte-identical. | Pass |
| L3 | `away_from_extremality/every_charge` | `python -B all_charge_extra.py` | 1.6 | 0 | `all_charge_extra_output.txt` — byte-identical. | Pass |
| L4 | `away_from_extremality/every_charge` | `python -B channels.py` | 2.8 | 0 | `channels_output.txt` — byte-identical. | Pass |
| L5 | `away_from_extremality/every_charge` | `python -B mixed_shapes.py` | 0.9 | 0 | `mixed_shapes_output.txt` — byte-identical. | Pass |
| L6 | `away_from_extremality/schwarzschild_check` | `python -B compute.py --shift-check` | 8.5 | 0 | `compute_output.txt` — byte-identical. $L=1792/1287$ for the calibration; $392/165$, $392/715$, $896/1485$, $-1568/6435$ and zero for the common axis; all eight field equations have zero residual. | Pass |

## Records added on 2026-12-01: worldline couplings and Figs. 1–4

The equations of SM S8 were renumbered when the matching to the worldline couplings was added, so `verify_text_numbers.py` now carries the new numbers in three comments and two printed labels; the other four earlier scripts of `every_charge` and their outputs are unchanged. The former Fig. 1 of the Letter became Figs. 1 and 2, drawn by `figRN1_towers.py` and `figRN2_polygons.py`, which replace `figRN1.py` of the rows G03 and F1 above; Fig. 2 also shows one and two masses. Figs. 3 and 4 are new. Each command below was run twice from this copy on 2026-12-01 with the same settings, and the second run reproduced the stored output.

| ID | Folder | Command | Time (s) | Exit | Compared outputs | Result |
|---|---|---|---:|---:|---|---|
| W1 | `away_from_extremality/every_charge` | `python -B verify_text_numbers.py` | 2.9 | 0 | `verify_text_numbers_output.txt` — byte-identical. 37 of 37 checks passed. | Pass |
| W2 | `away_from_extremality/every_charge` | `python -B all_charge.py` | 2.1 | 0 | `all_charge_output.txt` — byte-identical. | Pass |
| W3 | `away_from_extremality/every_charge` | `python -B all_charge_extra.py` | 1.6 | 0 | `all_charge_extra_output.txt` — byte-identical. | Pass |
| W4 | `away_from_extremality/every_charge` | `python -B channels.py` | 2.9 | 0 | `channels_output.txt` — byte-identical. | Pass |
| W5 | `away_from_extremality/every_charge` | `python -B mixed_shapes.py` | 0.9 | 0 | `mixed_shapes_output.txt` — byte-identical. | Pass |
| W6 | `away_from_extremality/every_charge` | `python -B eft_matching.py` | 1.1 | 0 | `eft_matching_output.txt` — byte-identical. $k_a=-16/2413125$ and $k_b=32/289575$; $(\kappa_1,\kappa_2,\kappa_3)=\frac{64}{1002375}(18,-35,-10)$; the induced quadrupole agrees exactly; zero for a common axis. | Pass |
| W7 | `away_from_extremality/every_charge` | `python -B verify_charge_response_and_couplings.py` | 1.3 | 0 | `verify_charge_response_and_couplings_output.txt` — byte-identical. 19 of 19 checks passed. | Pass |
| W8 | `figures` | `python -B love_charge_data.py` | 0.6 | 0 | `love_charge.json` — byte-identical, and identical to the file used for the Letter. | Pass |
| W9 | `figures` | `python -B figRN1_towers.py` | 0.7 | 0 | `figRN1_towers_300dpi.png`, `figRN1_towers_600dpi.png`, `figRN1_towers_check.txt` — identical to the Letter files; layout report without problems. `figRN1_towers.pdf` — creation date only. | Pass |
| W10 | `figures` | `python -B figRN2_polygons.py` | 5.4 | 0 | `figRN2_polygons_300dpi.png`, `figRN2_polygons_600dpi.png`, `figRN2_polygons_check.txt` — identical to the Letter files; layout report without problems. `figRN2_polygons.pdf` — creation date only. | Pass |
| W11 | `figures` | `python -B figRN3_regularity.py` | 1.8 | 0 | `figRN3_regularity_300dpi.png`, `figRN3_regularity_600dpi.png`, `figRN3_regularity_check.txt` — identical to the Letter files; layout report without problems. `figRN3_regularity.pdf` — creation date only. | Pass |
| W12 | `figures` | `python -B figRN4_love.py` | 0.7 | 0 | `figRN4_love_300dpi.png`, `figRN4_love_600dpi.png`, `figRN4_love_check.txt` — identical to the Letter files; layout report without problems. `figRN4_love.pdf` — creation date only. | Pass |

## Manifest check in a working folder (2026-12-01)

`make_manifest.py` leaves out the local files that `.gitignore` lists: virtual environments, caches, LaTeX build files, and files of operating systems and editors. Before this date the check reported 450 files of the `.venv/` that the Quick start creates as extra and ended with exit code 1. The states below were set up in fresh clones, each followed by `python -I make_manifest.py --check`.

| ID | State of the folder | Result | Exit code |
|---|---|---|---:|
| M1 | fresh clone | 419 listed, 0 changed, 0 missing, 0 extra | 0 |
| M2 | after `python -m venv .venv` | 419 listed, 0 changed, 0 missing, 0 extra | 0 |
| M3 | M2 plus a second environment `myenv/`, `__pycache__/`, `.DS_Store`, `.vscode/`, `.ipynb_checkpoints/` and a LaTeX `.aux` file | 419 listed, 0 changed, 0 missing, 0 extra | 0 |
| M4 | M3 plus a stray `notes.txt`, one listed file edited and one deleted | 419 listed, 1 changed, 1 missing, 1 extra | 1 |
| M5 | fresh clone after the remaining commands of the Quick start | 419 listed, 1 changed, 0 missing, 0 extra: `near_horizon_series/out_gnc_series_N3.txt`, in which only the timings differ | 1 |
