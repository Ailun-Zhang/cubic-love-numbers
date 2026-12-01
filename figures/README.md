# The figures of the Letter

`pubstyle.py` supplies the publication dimensions and `figcheck.py` the text-extent checks. For every figure the layout report and both PNGs reproduce the Letter files byte for byte; the PDFs differ only in their creation timestamps.

## Fig. 1: the two towers

`figRN1_towers.py` draws the static tidal modes of extremal Reissner–Nordström on the $(\ell,c)$ lattice: the two towers $c=\ell\pm1$, the resonant channels $\ell=n\mp1$ at level $n$, and the inputs to Eq. (1). The second tower starts with the quadrupole at $(\ell,c)=(2,1)$, as in SM S1.

![The two towers of static tidal modes and the resonant channels](figRN1_towers_300dpi.png)

## Fig. 2: from one companion to a uniform ring

`figRN2_polygons.py` shows $N$ equal masses at the vertices of a regular polygon in the equatorial plane. For $N=1$ and $N=2$ the masses are collinear with the hole, the tide has a common axis and there is no logarithm, as for the uniform ring. For $N=3,\ldots,6$ the tiles show the coefficient of $r^{N+1}\log r$ in $F_{\mu\nu}F^{\mu\nu}$. With $z=\cos\theta$ the coefficient is $-4(N+2)[\alpha_N+\alpha_{N+2}((2N+3)z^2-1)]\sin^N\theta\cos N\phi$ with the closed forms of [regular_polygons](../regular_polygons/README.md); the script asserts that they equal the exact solver values and that both vanish at $N=2$. Each map shows the northern hemisphere from above in the polar equal-area projection $\rho=\sin(\theta/2)/\sin(\pi/4)$, normalized to its maximum; the dots mark the masses, the thin grey circle is the circle on which they sit, and the dark curves are the zeros. For $N=3$ the coefficient is $\mathcal O[10/7-(95/11)(1-9z^2)]$ with $\mathcal O=\sin^3\theta\cos3\phi$, Eq. (2).

![Regular polygons from one companion to the uniform ring](figRN2_polygons_300dpi.png)

`level4_map.py` projects the products in Eq. (1) with complex harmonics on a $48\times96$ Gauss–Legendre and Fourier grid and evaluates $-20(\lambda_3+\lambda_5)$ on a regular $181\times361$ latitude–longitude grid. In `level4_map.npz`, `coefF2_tri` is the triangle and `coefF2` the non-symmetric $P_3$ example of SM S2. The latter has $\lambda_3=-1/63$, $\lambda_5=95/693$ and invariant coefficient $-80/33$ at the north pole. The triangle grid reaches $\pm11.3247$; the continuous extrema of approximately $\pm11.33$ occur between grid latitudes. `check_examples.py` uses this cache and compares the half-turn and triangle fields and the tilted dipole at $\beta=0.0,0.4,1.1$. The figures do not use it.

## Fig. 3: regularity at the horizon and the tail

Around Schwarzschild of mass $k$ the regular linear mode of $\delta\log N$ at degree $\nu$ is $T_\nu(t)=(t^2-1)P_\nu''(t)/[\nu(\nu-1)p_\nu]$, with $t=\varrho/k$ and $p_\nu=2^{-\nu}\Gamma(2\nu+1)/\Gamma(\nu+1)^2$. At third order the source resonates with $T_\ell$, and the solution regular at the horizon is $L_\ell\,W_\ell$ with $W_\ell=\partial_\nu T_\nu$ at $\nu=\ell$, which grows as $t^\ell\log t$. Its part of parity opposite to $T_\ell$ is the decaying solution $(t^2-1)Q_\ell''/[\ell(\ell-1)p_\ell]\to R_{\ell2}\,t^{-\ell-1}$, and the rest is the logarithmic solution without a tail. `figRN3_regularity.py` plots the three functions for $\ell=3$, divided by $t^3$, against $(\varrho-k)/k$. It asserts $T_3=t(t^2-1)$, the tail $R_{32}=8/105$, the growth $t^3\log t$, that $W_3$ vanishes at the horizon, and that the two parts have simple poles of residue $\pm1/15$ there.

![The regular third-order solution, the logarithmic solution without tail and the tail](figRN3_regularity_300dpi.png)

## Fig. 4: the cubic response from Schwarzschild to extremality

The figure shows the multipole moments that the quadrupole and octupole tide of three equal neutral masses on a triangle induces at third order in a black hole of mass $M$ and charge $Q$. With $k=\sqrt{M^2-Q^2}$, $\varrho$ the areal radius minus $M$, and $G_2$, $G_3$ the growing moments of the lapse,

$$
\delta N\supset G_2^2G_3\,k^{\ell+4}\,\mathcal N_\ell(M,Q)\,\frac{h_\ell}{\varrho^{\ell+1}},\qquad
\delta\Phi\supset G_2^2G_3\,k^{\ell+4}\,\mathcal P_\ell(M,Q)\,\frac{h_\ell}{\varrho^{\ell+1}},
$$

with $h_3=\sin^3\theta\cos3\phi$ and $h_5=h_3(1-9\cos^2\theta)$. `love_charge_data.py` computes the polynomials $\mathcal N_\ell$ and $\mathcal P_\ell$ of Eq. (S33) exactly from the six couplings of two quadrupoles and an octupole of [route A](../away_from_extremality/route_a/README.md), compares them with the expansion of route A at $Q=1$ through $k^9$, and writes `love_charge.json`. `figRN4_love.py` plots $k^{\ell+4}\mathcal N_\ell$ (solid) and $k^{\ell+4}\mathcal P_\ell$ (dashed) at fixed $M$ for $\ell=3$ and $5$, each divided by the lapse moment at $Q=0$. The same polynomials and the statements of the caption are checked in [`every_charge`](../away_from_extremality/every_charge/README.md) by `verify_charge_response_and_couplings.py`.

![Cubic response from Schwarzschild to extremality](figRN4_love_300dpi.png)

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B figRN1_towers.py` | Letter artwork, bitwise PNGs and layout report. `figRN1_towers.pdf`, `figRN1_towers_300dpi.png`, `figRN1_towers_600dpi.png`, `figRN1_towers_check.txt` | 0.7 |
| `python -B figRN2_polygons.py` | The closed forms equal the exact values for $N=3,\ldots,7$. `figRN2_polygons.pdf`, `figRN2_polygons_300dpi.png`, `figRN2_polygons_600dpi.png`, `figRN2_polygons_check.txt` | 5.4 |
| `python -B figRN3_regularity.py` | The five assertions above. `figRN3_regularity.pdf`, `figRN3_regularity_300dpi.png`, `figRN3_regularity_600dpi.png`, `figRN3_regularity_check.txt` | 1.8 |
| `python -B love_charge_data.py` | The four polynomials of Eq. (S33); agreement with route A at $Q=1$ through $k^9$. `love_charge.json` | 0.6 |
| `python -B figRN4_love.py` | Letter artwork, bitwise PNGs and layout report. `figRN4_love.pdf`, `figRN4_love_300dpi.png`, `figRN4_love_600dpi.png`, `figRN4_love_check.txt` | 0.7 |
| `python -B level4_map.py` | Eq. (2) map residual 6.7e-13; non-symmetric pole -80/33. `level4_map.npz` | 0.9 |
| `python -B check_examples.py` | three example families agree within 3.2e-14. `level4_map.npz` | 0.9 |
| `python -B figcheck.py` | import-only module; exercised by its record driver. | 0.1 |
| `python -B pubstyle.py` | import-only module; exercised by its record driver. | 0.2 |

Times are wall seconds. The [smoke-test record](../SMOKE_TESTS.md) gives the exit status and comparison for each command.
