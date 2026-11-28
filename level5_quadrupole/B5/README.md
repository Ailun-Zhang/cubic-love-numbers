# Stereographic level-five solution

Implementation B solves the pure tide $S=\operatorname{diag}(1,t,-1-t)$ in radial Maxwell gauge. The family with symbolic $t$ checks its shape zeros, $t=0$ tests a single triaxial tide, and the monopole $U=-1$ gives the full-RN specialization. The additional cubic cases isolate the independent level-three modes and the $QDO$ and $QO^2$ products. The stored `jet_*.json` files are inputs to the residual checks. The two real-coordinate tests evaluate 22 field and closure equations and the Maxwell invariant at rational points. SM S2 and the “Level five” row of Table S1 use the pure-quadrupole results. [Harmonic coefficients and conventions](../README.md)

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B run.py --t symbolic --monopole 0` | symbolic diagonal tide, zero free monopole. `jet_tsymbolic_m0.json`, `tsymbolic_m0.json`, `tsymbolic_m0.txt` | 687.1 |
| `python -B run.py --cubic` | level-three polarizations. `jet_t0_m0_cubic.json`, `t0_m0_cubic.json`, `t0_m0_cubic.txt` | 264.8 |
| `python -B run.py --cubic-do` | first variation in the quadrupole. `jet_t0_m0_cubic_do.json`, `t0_m0_cubic_do.json`, `t0_m0_cubic_do.txt` | 111.1 |
| `python -B run.py --t 0 --monopole -1` | full-RN monopole at t=0. `jet_t0_m-1.json`, `t0_m-1.json`, `t0_m-1.txt` | 172.0 |
| `python -B run.py --t 0 --monopole 0` | pure quadrupole at t=0. `jet_t0_m0.json`, `t0_m0.json`, `t0_m0.txt` | 160.1 |
| `python -B residuals.py tsymbolic_m0` | symbolic diagonal residuals. `residual_tsymbolic_m0.json` | 28.6 |
| `python -B residuals.py t0_m0_cubic` | level-three polarization residuals. `residual_t0_m0_cubic.json` | 7.0 |
| `python -B residuals.py t0_m0_cubic_do` | mixed dipole–octupole residuals. `residual_t0_m0_cubic_do.json` | 6.3 |
| `python -B residuals.py t0_m-1` | full-RN residuals. `residual_t0_m-1.json` | 4.0 |
| `python -B residuals.py t0_m0` | pure-quadrupole residuals. `residual_t0_m0.json` | 3.9 |
| `python -B real_chart.py` | 22 residual components at two rational points. `real_chart.json` | 4.7 |
| `python -B first_variation.py` | import-only module; exercised by its record driver. | <0.1 |

Times are wall seconds. The [smoke-test record](../../SMOKE_TESTS.md) gives the exit status and comparison for each command.
