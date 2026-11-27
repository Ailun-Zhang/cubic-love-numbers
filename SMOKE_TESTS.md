# Smoke tests

Date: 2026-11-27. Python 3.12.13 (conda-forge build) on Windows 11 x86-64 with the package versions of [requirements.txt](requirements.txt); the runs set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `PYTHONUTF8=1`. Times are wall seconds.

The records were copied to a scratch directory and every Python entry point below was run there with `python -B` from its folder; the regenerated outputs were compared with the stored ones after removing lines that report timings or software versions. Every run exited with 0 and every compared output is identical. The stored `rn_tides.log` corresponds to the command with `--mode B2 B2 B2` given below. The runs were made on the same files while they formed the folder `symbolic/reissner_nordstrom_tides/` of the companion paper's repository; the only later changes are two docstrings ([PATCHES.md](PATCHES.md)).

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
