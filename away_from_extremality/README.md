# Response away from extremality

Letter Eqs. (6) and (7), Figs. 3 and 4, SM S8 and the "Cubic Love numbers" row of Table S1.

The cubic static response of Reissner–Nordström is exact in $k=\sqrt{M^2-Q^2}$ and holds at every charge, down to Schwarzschild. For second-tower tides the $2^5$-pole parts of the lapse and of the electric potential are $-\tfrac{2}{24255}(M+Q)^3(7M+4Q,\ 4M+7Q)\,\lambda_5\,k^9\varrho^{-6}$, Eq. (6). For Schwarzschild the response to two quadrupoles and an octupole fixes the three worldline couplings of Eq. (7). Near extremality, at charge one, both are $-(16/2205)\lambda_5k^9\varrho^{-6}$, and the degree-one and degree-three responses already appear at $k^7$.

| Folder | Calculation | Command from the folder |
|---|---|---|
| [every_charge](every_charge/README.md) | The response for any mass and charge from the Schwarzschild couplings; the worldline couplings; every number of SM S8 | `python -B verify_text_numbers.py` and `python -B verify_charge_response_and_couplings.py` |
| [route_a](route_a/README.md) | Cubic non-extremal fields, quartic action, 87 exact projections and eight 100-digit fits | `python -B verify_coefficients.py` and `python -B numerical_check.py` |
| [route_b](route_b/README.md) | Matched expansion near extremality: regular inner modes, Legendre tails and removal of the polar-coordinate logarithm | `python -B fit_k2.py` and `python -B check_legendre.py` |
| [schwarzschild_check](schwarzschild_check/README.md) | Independent third-order solution of the vacuum equations for the Schwarzschild values | `python -B compute.py --shift-check` |

The folder pages give the conventions, the mass-centred moments, the force-balance relation, the examples, file names and measured times.
