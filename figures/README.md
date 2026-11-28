# Letter Fig. 1

Panel (a) shows the two towers $c=\ell\pm1$, the resonant channels $\ell=n\mp1$ and the inputs to Eq. (1); the second tower starts with the quadrupole at $(\ell,c)=(2,1)$, as in SM S1.

Panel (b) shows the coefficient of $r^{N+1}\log r$ in $F_{\mu\nu}F^{\mu\nu}$ for $N=3,\ldots,7$ equal masses at the vertices of a regular polygon in the equatorial plane, and the uniform ring, which has no logarithm. With $z=\cos\theta$ the coefficient is $-4(N+2)[\alpha_N+\alpha_{N+2}((2N+3)z^2-1)]\sin^N\theta\cos N\phi$ with the closed forms of [regular_polygons](../regular_polygons/README.md); `figRN1.py` asserts that they equal the exact solver values. Each map shows the northern hemisphere from above in the polar equal-area projection $\rho=\sin(\theta/2)/\sin(\pi/4)$, normalized to its maximum; the dots mark the masses and the dark curves the zeros. For $N=3$ the coefficient is $\mathcal O[10/7-(95/11)(1-9z^2)]$ with $\mathcal O=\sin^3\theta\cos3\phi$, Eq. (2).

`level4_map.py`, no longer used by the figure, projects the products in Eq. (1) with complex harmonics on a $48\times96$ Gauss–Legendre and Fourier grid. It evaluates $-20(\lambda_3+\lambda_5)$ on a regular $181\times361$ latitude–longitude grid. In `level4_map.npz`, `coefF2_tri` is the triangle and `coefF2` the non-symmetric $P_3$ example of SM S2. The latter has $\lambda_3=-1/63$, $\lambda_5=95/693$ and invariant coefficient $-80/33$ at the north pole. The triangle grid reaches $\pm11.3247$. The continuous extrema of approximately $\pm11.33$ occur between grid latitudes.

Run `python -B figRN1.py` to draw the figure, and `python -B level4_map.py` to regenerate the cache used by `check_examples.py`. `check_examples.py` also evaluates the map when importing its projection functions. It compares the half-turn and triangle fields and the tilted dipole at $\beta=0.0,0.4,1.1$. `pubstyle.py` supplies the publication dimensions and `figcheck.py` the text-extent checks. The layout report and both PNGs reproduce the Letter files byte for byte. The PDF differs only in its creation timestamp.

![The two tidal towers and the first logarithm for regular polygons](figRN1_tides_300dpi.png)

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B level4_map.py` | Eq. (2) map residual 6.7e-13; non-symmetric pole -80/33. `level4_map.npz` | 0.9 |
| `python -B check_examples.py` | three example families agree within 3.2e-14. `level4_map.npz` | 0.9 |
| `python -B figRN1.py` | Letter artwork, bitwise PNGs and layout report. `figRN1_tides.pdf`, `figRN1_tides_300dpi.png`, `figRN1_tides_600dpi.png`, `figRN1_tides_check.txt` | 7.8 |
| `python -B figcheck.py` | import-only module; exercised by its record driver. | 0.1 |
| `python -B pubstyle.py` | import-only module; exercised by its record driver. | 0.2 |

Times are wall seconds. The [smoke-test record](../SMOKE_TESTS.md) gives the exit status and comparison for each command.
