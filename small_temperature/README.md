# Induced moments at small temperature

At charge one and fixed applied moments, both the lapse and electric potential have a degree-five cubic term $-(16/2205)\lambda_5 k^9\varrho^{-6}$, Eq. (8). The independent degree-one and degree-three responses already appear at $k^7$. SM S8 and Table S1 give the matching conventions and the comparison of methods.

| Route | Calculation | Command from the route folder |
|---|---|---|
| [A](route_a/README.md) | Cubic non-extremal fields, quartic action, 87 exact projections and eight 100-digit fits | `python -B verify_coefficients.py` and `python -B numerical_check.py` |
| [B](route_b/README.md) | Regular inner modes, Legendre tails and removal of the polar-coordinate logarithm | `python -B fit_k2.py` and `python -B check_legendre.py` |

The route pages give the mass-centred moments, force-balance relation, examples, filenames and measured times.
