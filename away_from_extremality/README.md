# Static tidal response outside the horizon

The induced moment $D_5$ in Eq. (4) is the coefficient of the degree-five decaying branch with the applied factor $A^2B$ removed. For a purely gravitational tide the same angular dependence appears in the extremal logarithm $\mathcal H_5$. In the mass units of the Letter,

$$
D_5=\frac{4k^9}{11025}\left(1-\frac{2119k^2+544k^4}{8151}\right)\mathcal H_5,\qquad
k=\sqrt{1-(Q/M)^2}.
$$

For the calculation at $Q=0$, run `python -B schwarzschild_check/triangle.py` from this directory. It checks the triangle coefficient and the signed derivative at zero tilt in the End Matter. The [reproduction guide](../REPRODUCING.md) connects those tests to the rest of the paper.

| Calculation | Directory | Paper |
|---|---|---|
| Regular radial solution and induced moments from the field equations | [Route A](route_a/README.md) | Eq. (8), Fig. 3, Secs. S2–S3 |
| Charge map, angular polynomials and worldline matching | [Every charge](every_charge/README.md) | Eqs. (4), (10), (11), (17), (18), Fig. 4 |
| Matched near-extremal expansion and the two throat eigenmodes | [Route B](route_b/README.md) | Eq. (9), Sec. S5 |
| Independent variational derivation from the action | [Quartic action](variational/README.md) | Table S1 and Eqs. (S42)–(S55) |
| Vacuum field equations, Cartesian contractions and angular projections | [Schwarzschild](schwarzschild_check/README.md) | Eqs. (16)–(22), (S51)–(S54) |
| Signed tilts and correlated variations of the two applied shapes | [Angular tests](angular/README.md) | Figs. 5 and S1, Sec. S1 |

## Which triangle?

In Fig. 4, $E_2=E_3=0$. Charge the Schwarzschild seed and combine the two independent angular maps as in Eqs. (S42)–(S44). The seed generally has both gravitational and electric components. The [charge table](../figures/data/charge.csv) is normalized to the lapse moment of each degree at zero charge.

For the other input, $E_\ell=-G_\ell$ for $\ell=2,3$ and no dipole. This selects a single tower for the comparison with positive extremality. In terms of the dimensional gap $K=\sqrt{M^2-Q^2}$, Eq. (S62) gives

$$
\binom{\mathcal N_5}{\mathcal E_5}
=-\frac{2K^9(M+Q)^3}{24255}
\binom{7M+4Q}{4M+7Q}\lambda_5.
$$

At $Q=1$, this gives the coefficient $-(16/2205)\lambda_5$ for both potentials at order $K^9$. The degree-one and degree-three responses start at $K^7$. The [fit inputs](route_a/gap_samples.csv) use this convention for the triangular tide. Equation (S149) explains the factor $-5/4$ between the two limiting lapse coefficients. [Numerical examples](angular/signed_direct_output.txt)
