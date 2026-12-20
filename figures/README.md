# Figures and source data

From the repository root, use `python -B reproduce.py --mode figures --out ../rn-plots` with a new output directory. The program regenerates all seven panels using stored marker values. Omit `--mode figures` to solve for those markers and run the radial checks as well.

Each image links to its vector PDF. See the [data dictionary](data/README.md) for the exact tables, units, sampling grids and comparison tolerances. The scripts use the same figure numbers as the paper. Here `k` in the radial and charging scripts denotes the **dimensional** gap $K$ of the SM.

## Fig. 1. The two towers

`figRN1_towers.py` draws the static tidal modes of extremal Reissner–Nordström on the $(\ell,c)$ lattice: the two towers $c=\ell\pm1$, the resonant channels $\ell=n\mp1$ at level $n$, and the inputs to Eq. (S81). The second tower starts with the quadrupole at $(\ell,c)=(2,1)$, as in Sec. S6.

[![The two towers of static tidal modes and the resonant channels](figRN1_towers_300dpi.png)](figRN1_towers.pdf)

## Fig. 2. From one companion to a uniform ring

`figRN2_polygons.py` shows $N$ equal masses at the vertices of a regular polygon in the equatorial plane. For $N=1$ and $N=2$ the masses are collinear with the hole, the tide has a common axis and there is no logarithm, as for the uniform ring. For $N=3,\ldots,6$, with a nonzero quadrupole and the slow degree-$N$ mode excited, the tiles show the coefficient of $r^{N+1}\log r$ in $F_{\mu\nu}F^{\mu\nu}$. With $z=\cos\theta$ the coefficient is $-4(N+2)[\alpha_N+\alpha_{N+2}((2N+3)z^2-1)]\sin^N\theta\cos N\phi$ with the closed forms of [regular_polygons](../regular_polygons/README.md); the script asserts that they equal the exact solver values and that both vanish at $N=2$. Each map shows the northern hemisphere from above in the polar equal-area projection $\rho=\sin(\theta/2)/\sin(\pi/4)$, normalized to its maximum; the dots mark the masses, the thin grey circle is the circle on which they sit, and the dark curves are the zeros. For $N=3$ the coefficient is $\mathcal O[10/7-(95/11)(1-9z^2)]$ with $\mathcal O=\sin^3\theta\cos3\phi$, Eq. (S86).

[![Regular polygons from one companion to the uniform ring](figRN2_polygons_300dpi.png)](figRN2_polygons.pdf)

`level4_map.py` projects the products in Eq. (S81) with complex harmonics on a $48\times96$ Gauss–Legendre and Fourier grid and evaluates $-20(\lambda_3+\lambda_5)$ on a regular $181\times361$ latitude–longitude grid. In `level4_map.npz`, `coefF2_tri` is the triangle and `coefF2` a separate nonaxisymmetric example with a zonal octupole. The latter has $\lambda_3=-1/63$, $\lambda_5=95/693$ and invariant coefficient $-80/33$ at the north pole. The triangle grid reaches $\pm11.3247$; the continuous extrema of approximately $\pm11.33$ occur between grid latitudes. `check_examples.py` uses this cache and compares the half-turn and triangle fields and the tilted dipole at $\beta=0.0,0.4,1.1$. The polygon panels use the analytic profile above. The separate map tests the angular projection.

## Fig. 3. Regularity at the horizon and the tail

For the Schwarzschild seed of mass $k$ (the dimensional gap $K$ in the SM) the regular linear mode of $\delta\log N$ at degree $\nu$ is $T_\nu(t)=(t^2-1)P_\nu''(t)/[\nu(\nu-1)p_\nu]$, with $t=\varrho/k$ and $p_\nu=2^{-\nu}\Gamma(2\nu+1)/\Gamma(\nu+1)^2$. At third order the source resonates with $T_\ell$, and the solution regular at the horizon is $L_\ell\,W_\ell$ with $W_\ell=\partial_\nu T_\nu$ at $\nu=\ell$, which grows as $t^\ell\log t$. Its part of parity opposite to $T_\ell$ is the decaying solution $(t^2-1)Q_\ell''/[\ell(\ell-1)p_\ell]\to R_{\ell2}\,t^{-\ell-1}$, and the rest is the logarithmic solution without a tail. `figRN3_regularity.py` plots the three functions for $\ell=3$, divided by $t^3$, against $(\varrho-k)/k$. It asserts $T_3=t(t^2-1)$, the tail $R_{32}=8/105$, the growth $t^3\log t$, that $W_3$ vanishes at the horizon, and that the two parts have simple poles of residue $\pm1/15$ there.

[![The regular third-order solution, the logarithmic solution without tail and the tail](figRN3_regularity_300dpi.png)](figRN3_regularity.pdf)

## Fig. 4. The cubic response from Schwarzschild to extremality

The figure shows the mixed multipole moments that the quadrupole and octupole tide of three equal neutral masses on a triangle induces at third order in a black hole of mass $M$ and charge $Q$. With $k=\sqrt{M^2-Q^2}$, $\varrho$ the areal radius minus $M$, and $G_2$, $G_3$ the growing moments of the lapse,

$$
\delta N\supset G_2^2G_3\,k^{\ell+4}\,\mathcal N_\ell(M,Q)\,\frac{h_\ell}{\varrho^{\ell+1}},\qquad
\delta\Phi\supset G_2^2G_3\,k^{\ell+4}\,\mathcal P_\ell(M,Q)\,\frac{h_\ell}{\varrho^{\ell+1}},
$$

with $h_3=\sin^3\theta\cos3\phi$ and $h_5=h_3(1-9\cos^2\theta)$. `love_charge_data.py` computes the polynomials $\mathcal N_\ell$ and $\mathcal P_\ell$ in Eqs. (S43) and (S44) exactly from the six couplings of two quadrupoles and an octupole of [route A](../away_from_extremality/route_a/README.md), compares them with the expansion of route A at $Q=1$ through $k^9$, and writes `love_charge.json`. `figRN4_love.py` plots $k^{\ell+4}\mathcal N_\ell$ (solid) and $k^{\ell+4}\mathcal P_\ell$ (dashed) at fixed $M$ for $\ell=3$ and $5$, each divided by the lapse moment at $Q=0$. The same polynomials and the statements of the caption are checked in [`every_charge`](../away_from_extremality/every_charge/README.md) by `verify_charge_response_and_couplings.py`.

[![Cubic response from Schwarzschild to extremality](figRN4_love_300dpi.png)](figRN4_love.pdf)


## Fig. 5. Reversing the tilt

[![Fixed-frame degree-five coefficient and octupolar projection](figRN5_tilt_300dpi.png)](figRN5_tilt.pdf)

The signed angle rotates the octupole relative to the quadrupole. The orange curve resolves the $m=1$ cosine harmonic in a fixed frame. Its slope per radian at zero tilt is $-1024/3185325$ before normalization. The blue curve is the projection onto the applied octupole. Each curve is divided by its value at $+90^\circ$. A zero of one component can leave other components excited.

[Plot and independent quadrature](figRN5_tilt.py) · [Unscaled coefficients](data/tilt_signed.csv) · [Plotted curves](data/tilt_ratios.csv) · [Field-equation tests](../away_from_extremality/angular/README.md)

## Fig. S1. Two departures from a common axis

| (a) Relative orientation | (b) Correlated deformation |
|---|---|
| [![Projected moment for tilted axial harmonics](figS1a_tilt_300dpi.png)](figS1a_tilt.pdf) | [![Change of leading power with charge](figS1b_shape_300dpi.png)](figS1b_shape.pdf) |
| [Script](figS1a_tilt.py) · [Curves](data/tilt.csv) | [Script](figS1b_shape.py) · [Curves](data/shape_curves.csv) · [Markers](data/shape_samples.csv) |

Panel (a) shows the quadratic onset in the angle. In panel (b), the projected moment for the correlated family starts at fourth order in the deformation at zero charge and at second order for fixed nonzero subextremal charge. The 18 markers come from [direct radial solves](../away_from_extremality/angular/shape_test.py).

## Reproducing individual panels

From a scratch copy of this directory, `python -B export_plot.py figRN5_tilt` writes the PDF, a 300 dpi PNG and the numerical tables for Fig. 5. Substitute any of the other script names without the `.py` suffix. The export step reads the arrays from the same run that draws the figure. The root driver does this outside the checkout.

| Panel | Script | Input or output data |
|---|---|---|
| Fig. 1 | [figRN1_towers.py](figRN1_towers.py) | [Mode lattice](data/towers.csv) |
| Fig. 2 | [figRN2_polygons.py](figRN2_polygons.py) | [Rational coefficients](data/polygon_coefficients.csv) · [Grids](data/polygons.npz) |
| Fig. 3 | [figRN3_regularity.py](figRN3_regularity.py) | [Three profiles](data/regularity.csv) |
| Fig. 4 | [figRN4_love.py](figRN4_love.py) | [Polynomials](love_charge.json) · [Four curves](data/charge.csv) |

[Generate the charge polynomials](love_charge_data.py) from the radial solver and [regenerate the level-four map](level4_map.py) from the harmonic products. The latter is checked by [check_examples.py](check_examples.py). [Plot style](pubstyle.py) and [layout checks](figcheck.py) are shared across the plots.
