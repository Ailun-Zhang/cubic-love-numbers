# Letter Fig. 1

Panel (a) shows the two towers of Eq. (1), the resonant channels of Eq. (2) and the inputs to Eq. (3); the second tower starts with the quadrupole at $(\ell,c)=(2,1)$, as in SM S1.

Panel (b) shows the coefficient of $r^4\log r$ in $F_{\mu\nu}F^{\mu\nu}$ for the unit equilateral triangle. The three white points mark the sources. For $z=\cos\theta$ and $\mathcal O=\sin^3\theta\cos3\phi$, the map is $\mathcal O[10/7-(95/11)(1-9z^2)]$, Eq. (4). Its six nodal meridians and the two circles at $z\simeq\pm0.3045$ follow from the two factors.

`level4_map.py` projects the products in Eq. (3) with complex harmonics on a $48\times96$ Gauss–Legendre and Fourier grid. It evaluates $-20(\lambda_3+\lambda_5)$ on a regular $181\times361$ latitude–longitude grid. In `level4_map.npz`, `coefF2_tri` is the triangle and `coefF2` the non-symmetric $P_3$ example of SM S2. The latter has $\lambda_3=-1/63$, $\lambda_5=95/693$ and invariant coefficient $-80/33$ at the north pole. The triangle grid reaches $\pm11.3247$. The continuous extrema of approximately $\pm11.33$ occur between grid latitudes.

Run `python -B level4_map.py` to regenerate the cache, then `python -B figRN1.py` to draw the figure. `check_examples.py` also evaluates the map when importing its projection functions. It compares the half-turn and triangle fields and the tilted dipole at $\beta=0.0,0.4,1.1$. `pubstyle.py` supplies the publication dimensions and `figcheck.py` the text-extent checks. The layout report and both PNGs reproduce the Letter files byte for byte. The PDF differs only in its creation timestamp.

![The two tidal towers and the triangle Maxwell invariant](figRN1_tides_300dpi.png)

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B level4_map.py` | Eq. (4) map residual 6.7e-13; non-symmetric pole -80/33. `level4_map.npz` | 0.9 |
| `python -B check_examples.py` | three example families agree within 3.2e-14. `level4_map.npz` | 0.9 |
| `python -B figRN1.py` | Letter artwork, bitwise PNGs and layout report. `figRN1_tides.pdf`, `figRN1_tides_300dpi.png`, `figRN1_tides_600dpi.png`, `figRN1_tides_check.txt` | 3.3 |
| `python -B figcheck.py` | import-only module; exercised by its record driver. | 0.1 |
| `python -B pubstyle.py` | import-only module; exercised by its record driver. | 0.2 |

Times are wall seconds. The [smoke-test record](../SMOKE_TESTS.md) gives the exit status and comparison for each command.
