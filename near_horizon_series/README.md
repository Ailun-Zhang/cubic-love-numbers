# Near-horizon series in Gaussian null coordinates

[Reproduction guide](../REPRODUCING.md) · [Checks](../SMOKE_TESTS.md)

Expand the metric and gauge field in powers and logarithms of the affine radius. Check the field equations and scalar examples. Run the commands in this directory in a scratch copy.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B gnc_series.py N` | Solves the static, axisymmetric, purely electric Einstein–Maxwell equations level by level in exact rational arithmetic with all free data symbolic, allowing $r^n\log r$ in every resonant channel. `out_gnc_series_N9.txt`: every logarithmic coefficient vanishes identically in the free data through level 9 (`N3`, `N7`: shorter runs). | Level 3: 3 s; level 9: about 7 min. |
| `python -B verify_residual.py 4` | Separate implementation: builds the Ricci tensor and Maxwell equations of the truncated solution with random rational data and checks that each residual scales as $r^{N+1+W}$. Ends with `ALL RESIDUALS SCALE AS EXPECTED`. | 7 s. |
| `python -B check_structure.py 5` | Staticity (vanishing twist), the Majumdar–Papapetrou relation $F+a^2=0$ when the other tower is switched off, the parity $`f_n[-q](x)=(-1)^nf_n[q](-x)`$ behind the odd obstructions, and the level-one kernel with and without the gauge condition. | 14 s. |
| `python -B control_cubic.py 2` | Positive control: a scalar with a cubic potential forces $r^2\log r$, coefficient $\lambda=3q_{1,3}^2/10$. | 2 s. |
| `python -B control_scalar.py 5` | A minimally coupled massless scalar: no logarithm through level 5. | 22 s. |
| `python -B control_fF2.py 3` | The coupling $f(\psi)F^2$ with $f=1-2\psi^2$: $r^3\log r$ with $\lambda=-8q_{1,2}q_{1,3}^2/5$ on the $c=3$ quadrupole of the Majumdar–Papapetrou tower. | 4 s. |
| `python -B kappaF.py` | The invariant ratio of $`[F_{\mu\nu}F^{\mu\nu}]_{r^3\log r,P_2}`$ to $`[F_{\mu\nu}F^{\mu\nu}]_{r,P_2}\psi_1^2`$: $\kappa_F=-24/5$, the scalar example in Eq. (S147). | 4 s. |
