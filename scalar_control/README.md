# Scalar control in Weyl coordinates

[Reproduction guide](../REPRODUCING.md) · [Checks](../SMOKE_TESTS.md)

Compute the scalar-induced logarithm of the Maxwell invariant and substitute the fields into the four-dimensional equations. Run the commands in this directory in a scratch copy.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B weyl_series.py` | Exact Frobenius calculation for $R-f(\psi)F_{\mu\nu}F^{\mu\nu}-2(\partial\psi)^2$ through $R^3$, with general $f'''(0)$ and $f''''(0)$. Writes `series.wl` and `weyl_output.txt`, which gives the $r^3\log r$ term of the Maxwell invariant. | 1 s. |
| `wolframscript -file verify_4d.wl` | Rebuilds the four-dimensional metric from `series.wl` and checks every Einstein, Maxwell and scalar equation through $R^3$, including all powers of the logarithm. Output `four_dimensional_check.txt` (all residuals zero). | Seconds. |
