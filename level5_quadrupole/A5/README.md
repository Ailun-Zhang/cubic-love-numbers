# Spin-weighted level-five solution

The implementation A driver solves the full Gaussian-null equations through weight five, specializes to the five independent components of a pure quadrupole and exports the lower-order sources. The harmonic recoupling determines both quintic coefficients of SM S2. The full angular jet also tests the cubic extensions. A coordinate substitution checks ten Einstein, four Maxwell and ten closure components. The deletion control drops the level-five logs from the pure tide. [Coefficient definitions and normalization](../README.md)

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B run_level5.py` | full solution, source elimination and exact angular recoupling. `coordinate_residual.json`, `diagonal.json`, `full_jet.json.gz`, `full_logs.json`, `full_projection_check.json`, `full_run.json`, `full_summary.json`, `pure_sources.json`, `recoupling.json`, `witness_source.json` | 5.2 |

Times are wall seconds. The [smoke-test record](../../SMOKE_TESTS.md) gives the exit status and comparison for each command.
