# Edits made to the copied records

The folders of this repository are copies of the original computation records with the following edits. No numerical value, tolerance, precision setting or algorithm was changed.

* **Names and wording.** Docstrings, comments, printed check labels and the Wolfram context name that referred to the organization of the original work were reworded (for example the check label `south-axis poles of both test germs` in `convergence/verify_identities.wl` and its transcript, and the context ``TensorCheck` `` in `scalar_control/verify_4d.wl`); references to internal notes were replaced by the line element or the equation they meant.
* **Case names.** In `non_axisymmetric/implementation_b/` the data case with $\mathcal Q=(n_1^2-n_2^2)/2$ and $\mathcal O=P_3(n_3)$ is called `example` (with `examplenum` and `exampleX`); the scripts, the stored outputs and the file names `out_main_example*.txt`, `out_verify_residual_examplenum.txt` and `solution_example*.json` were renamed accordingly. `verify_residual.py examplenum` reads the renamed solution file.
* **References to the companion paper.** The records first supported an appendix of the companion paper. Two docstrings were changed when they moved here: `non_axisymmetric/implementation_b/check_formula.py` names the level-four formula of the Letter instead of an equation number of that paper, and `near_horizon_series/control_fF2.py` no longer refers to the scalar of that paper.
* **Not copied.** Working notes, task descriptions, review reports and run transcripts of the original records.
