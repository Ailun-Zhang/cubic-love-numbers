# Edits made to the copied records

The folders of this repository are copies of the original computation records with the following edits. No numerical value, tolerance, precision setting or algorithm was changed.

* **Names and wording.** Docstrings, comments, printed check labels and the Wolfram context name that referred to the organization of the original work were reworded (for example the check label `south-axis poles of both test germs` in `convergence/verify_identities.wl` and its transcript, and the context ``TensorCheck` `` in `scalar_control/verify_4d.wl`); references to internal notes were replaced by the line element or the equation they meant.
* **Case names.** In `non_axisymmetric/implementation_b/` the data case with $\mathcal Q=(n_1^2-n_2^2)/2$ and $\mathcal O=P_3(n_3)$ is called `example` (with `examplenum` and `exampleX`); the scripts, the stored outputs and the file names `out_main_example*.txt`, `out_verify_residual_examplenum.txt` and `solution_example*.json` were renamed accordingly. `verify_residual.py examplenum` reads the renamed solution file.
* **References to the companion paper.** The records first supported an appendix of the companion paper. Two docstrings were changed when they moved here: `non_axisymmetric/implementation_b/check_formula.py` names the level-four formula of the Letter instead of an equation number of that paper, and `near_horizon_series/control_fF2.py` no longer refers to the scalar of that paper.
* **Not copied.** Working notes, task descriptions, review reports and run transcripts of the original records.

## Paths and dependencies in the added records

| File or files | Edit to the copied record |
|---|---|
| `level5_quadrupole/A5/run_level5.py` | Resolve the spin-weighted solver under the repository root, two directories above A5. The output directory remains the directory of the driver. |
| `level5_quadrupole/B5/run.py`, `level5_quadrupole/B5/residuals.py` | Import the bundled stereographic solver using the repository-relative implementation_b directory. |
| `level5_quadrupole/B5/real_chart.py` | Read the independent real-coordinate expressions from the same repository-relative implementation_b/verify_residual.py. |
| `level5_quadrupole/C5/cubic.py` | Resolve the shared Python modules at the repository root. Read the level-eight log and set the independent jet reader to C5 for the local archived jet. |
| `level5_quadrupole/C5/verify_gaunt.wl` | Prefer the adjacent A5/full_logs.json as before. Use the local C5/exact_logs.json archive as the fallback. |
| `exterior_sources/exterior_4d_residual.py` | Resolve the two independent Python drivers from the repository root. Stage the local solution_examplenum.json in the per-run temporary directory. |
| `exterior_sources/regularity_check.py` | Read solution_examplenum.json from the script directory. |
| `higher_levels/extract_maps_A.py`, `level5_level3_data.py`, `regular_polygons/ngon_logs_A.py` | Default path of implementation A: `../non_axisymmetric/implementation_a`. |
| `higher_levels/solver_B.py`, `regular_polygons/ngon_B.py` | Default path of implementation B: `../non_axisymmetric/implementation_b`; runs written to `runs_B/` and to the script directory. |
| `higher_levels/derivation/` | The derivation used `inputs/implementation_a`, `inputs/coaxial_maps_A.json`, `inputs/coaxial_b_runs/`, `inputs/coaxial_b_jobs.txt` and `inputs/out_closed_forms.txt`; these now resolve to `../non_axisymmetric/implementation_a`, `maps_A.json`, `runs_B/`, `jobs_B.txt` and `../regular_polygons/out_closed_forms.txt`. Command lines in docstrings and in `REPORT.md` refer to `derivation/` instead of the original working folder. `jobs_B.txt` also lists the six runs at $c=9$. |
| `away_from_extremality/route_a/coefficients.py`, `verify_coefficients.py`, `extremal_axis.py` | Anchor writes and reads of angular_coefficients.json to each script’s resolved parent. |
| `away_from_extremality/route_a/reconstruct.py` | Anchor solution_examples.json to the script directory. |
| `away_from_extremality/route_b/lin_inner.py`, `lin_solve.py`, `fit_k2.py` | Anchor the intermediate lin_inner.pkl and the generated fit_results.pkl to the script directory. |
| `away_from_extremality/` | Renamed from `small_temperature/` on 2026-12-01, when the response was extended to every charge. The scripts of routes A and B are unchanged. |
| `away_from_extremality/every_charge/*.py` | Written for this release. They import `response.py` from the sibling folder `route_a`; `verify_fig2_and_couplings.py` also reads `../../figures/love_charge.json`. The printed run times of the working copies were removed, so the stored outputs are reproduced byte for byte. |
| `away_from_extremality/schwarzschild_check/` | Scripts copied unchanged. `README.md` is the method note of the calculation with its first-person sentences reworded; `compute_output.txt` is the output of `python -B compute.py --shift-check`. |
| `figures/figRN1.py` | Resolve the two plotting imports locally and save in the script directory. The opening description now identifies the triangle in panel (b), matching the selected array coefF2_tri. The plotted data and output filenames are unchanged; panel (a) starts the second tower at $(\ell,c)=(2,1)$ and shows $1\le c\le5$, as in the Letter; panel (b) shows $N=3,\ldots,6$ between a single companion and the uniform ring. |
| `figures/figRN2.py`, `figures/love_charge_data.py` | Written for this release. `figRN2.py` resolves the two plotting imports locally and saves in the script directory; `love_charge_data.py` imports `response.py` from `../away_from_extremality/route_a`. |
| `figures/check_examples.py` | The opening description and printed labels name the three examples (half-turn, triangle, tilted dipole). |

Three data files were copied from the original records: `exterior_sources/solution_examplenum.json`, the exterior witness, and `level5_quadrupole/C5/exact_logs.json` and `exact_jet.json.gz`, the level-eight comparison data. Each is byte-identical to the corresponding file in `non_axisymmetric/`.

The figures use `pubstyle.py` and `figcheck.py` from the companion repository’s `figures` directory, packaged verbatim. For each figure the PDF, the two PNGs and the layout report are the Letter artwork as regenerated by `figRN1.py` and `figRN2.py`. `level4_criterion/kernel_scan.py` and its output are new. The method notes of the added records became the READMEs of their folders, with command tables in place of their shell and Python paths.
