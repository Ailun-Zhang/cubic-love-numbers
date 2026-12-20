# Cubic Love numbers at every charge

The [angular response check](angular_response.wl) tests the conversion of the two angular projections, the finite-charge polynomials and the leading extremal limit. The [tilt and shape calculations](../angular/README.md) test those formulas against the field equations.

Equations (4), (10)–(11), (16)–(18), Figs. 3–4 and SM Secs. S2–S5. Table S1 gives the polarized seed amplitudes. Table S2 lists the checks of the cubic moments.

A Möbius transformation of the two potentials $\Phi\pm N$ maps a Schwarzschild black hole of mass $k=\sqrt{M^2-Q^2}$, with gravitational and electric tides, to Reissner–Nordström with mass $M$ and charge $Q$ and keeps the quotient three-metric. The cubic couplings of the Schwarzschild problem are rational numbers that do not depend on $k$, so they give the response at every charge. The scripts take these couplings from [route A](../route_a/README.md) (`response.seed_kernel`) and assemble the response. An independent calculation of the Schwarzschild values is in [`../schwarzschild_check`](../schwarzschild_check/README.md).

## Commands

Run from this folder. Each command reproduces its stored output file (`<script>_output.txt`) byte for byte.

| Command | Check | Time |
|---|---|---|
| `python -B verify_text_numbers.py` | Reconstructs the seed map, the Schwarzschild logarithms of Eq. (S52), the sector with opposite gravitational and electric inputs in Eqs. (S61)–(S62), and the near-extremal dipole terms. All 37 checks must pass. | 3 s |
| `python -B verify_charge_response_and_couplings.py` | Checks the three operators in Eq. (17), their basis conversion in Eq. (18), the two pure-octupole couplings of Eq. (S54), and the charge polynomials behind Fig. 4. All 19 checks must pass. | 1 s |
| `python -B eft_matching.py` | Matching to the worldline effective theory, Eq. (S47): the two couplings of three octupoles, which are those of arXiv:2611.25059; the three couplings of two quadrupoles and two octupoles; the quadrupole induced by one quadrupole and two octupoles from the same three couplings; no response for a common axis. | 1 s |
| `python -B all_charge.py` | The six couplings of two quadrupoles and an octupole in the channels $\ell=3$ and $5$ for the triangle and the half-turn configuration; the exact moments of second-tower tides at any charge, compared with the expansion of route A at $Q=1$; the general angular maps, fitted on random harmonics and checked on further ones. | 2 s |
| `python -B all_charge_extra.py` | The maps of second-tower tides at any charge; no response to three quadrupoles; the two couplings of the octupole sector, fixed by the complex octupole of arXiv:2611.25059 and by the axisymmetric octupole. | 2 s |
| `python -B channels.py` | The channels that respond to inputs of degree two and three, for every assignment of gravitational and electric tides. | 3 s |
| `python -B mixed_shapes.py` | Gravitational and electric quadrupoles of different angular shapes: the couplings have a part antisymmetric in the two shapes, and the symmetric part in the channel $\ell=5$ is the polarized $\lambda_5$. | 1 s |

## Conventions

With $t=\varrho/k$ and $\varrho$ the areal radius minus $M$, the regular linear modes around Schwarzschild are $\delta\log N=g_\ell T_\ell(t)Y$ and $\delta\Phi=e_\ell(t-1)P_\ell'(t)Y/(\ell p_\ell)$, where $T_\ell=(t^2-1)P_\ell''/[\ell(\ell-1)p_\ell]$ and $p_\ell=2^{-\ell}\binom{2\ell}{\ell}$. The growing moments $G_\ell$, $E_\ell$ of the lapse and of the electric potential of Reissner–Nordström correspond to $g_\ell=k^{\ell-1}(MG_\ell-QE_\ell)$ and $e_\ell=k^{\ell-1}(ME_\ell-QG_\ell)$.

At third order the solution regular at the horizon grows as $L^G_\ell t^\ell\log t$ in $\delta\log N$ and $L^E_\ell t^\ell\log t$ in $\delta\Phi$ and contains the decaying harmonics $R_{\ell2}L^G_\ell t^{-\ell-1}$ and $R_{\ell1}L^E_\ell t^{-\ell-1}$. The outputs call the first "log" and the second "tail". Coefficients multiply the stated angular function itself, with no normalization of the harmonics. For $\delta\log N$ the regular solution is $L^G_\ell\,\partial_\nu T_\nu$ at $\nu=\ell$; Fig. 3 of the Letter shows it for $\ell=3$ together with its tail and its tail-free part ([`../../figures`](../../figures/README.md)).

In the worldline theory the tidal tensors are $E_L=-\partial_LU$ with $U=\log N$ in the weak field, a term $\int d\tau\,\mathcal L(E)$ of the action induces the moments $I_L=\ell!\,\partial\mathcal L/\partial E_L$, and their field is $U=-\frac{(2\ell-1)!!}{\ell!}I_Ln^L/\varrho^{\ell+1}$, as in arXiv:2611.25059.

## Results

For Schwarzschild and a gravitational tide $\delta\log N=g_2T_2q+g_3T_3o$:

$$
L^G_3=g_3^3\,\Pi_3\!\left[o\left(\tfrac{3136}{2145}\Pi_0(o^2)-\tfrac{588}{143}\Pi_2(o^2)\right)\right]
+g_2^2g_3\,\Pi_3\!\left[o\left(\tfrac{224}{33}H_0-\tfrac{140}{11}H_2-\tfrac{112}{27}H_4\right)\right],\qquad
L^G_5=\tfrac{1568}{1235}\,g_2^2g_3\,\lambda_5[q,o],
$$

with $H_j=\Pi_j(q^2)$ and $\lambda_5$ the level-four form of the Letter. The pure-octupole term reproduces the coefficient $448/1287$ of arXiv:2611.25059. For the triangle the two coefficients of $g_2^2g_3$ are $392/165$ and $392/715$, and for the half-turn configuration $896/1485$ and $-1568/6435$.

The mixed term in the degree-three response fixes the three worldline couplings of two quadrupoles and two octupoles, Eq. (17) of the Letter:

$$
S\supset\frac{M^{11}}{4}\int d\tau\left[\kappa_1E_{ij}E_{ij}E_{klm}E_{klm}+\kappa_2E_{ij}E_{jk}E_{ilm}E_{klm}+\kappa_3E_{ij}E_{kl}E_{ikm}E_{jlm}\right],\qquad
(\kappa_1,\kappa_2,\kappa_3)=\tfrac{64}{1002375}\,(18,-35,-10).
$$

Tides with a common axis probe only $30\kappa_1+14\kappa_2+5\kappa_3$, which vanishes.

For second-tower tides ($E_\ell=-G_\ell$) at any charge, the $2^5$-pole parts of the lapse and of the electric potential are $-\tfrac{2}{24255}(M+Q)^3(7M+4Q,\ 4M+7Q)\,\lambda_5\,k^9\varrho^{-6}$, as in Eq. (S62). For three equal neutral masses on a triangle the octupole and $2^5$-pole parts are the projections of Eqs. (S43) and (S44), the curves of Fig. 4. The purely gravitational mixed response vanishes for coaxial tides.
