# Convergence

[Reproduction guide](../REPRODUCING.md) · [Checks](../SMOKE_TESTS.md)

Compare the series at finite radius with the result of factorization for two sets of analytic axis data. Run the commands in this directory in a scratch copy.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B convergence_check.py` | Non-polynomial axis data of order one: exact recursion to weight 12 with every Legendre problem solvable by a polynomial; numerical Wiener–Hopf factorization against the summed series, $10^{-15}$ on the northern cap and $10^{-12}$ at $x=-0.98$; Wiener norm of $\mathcal E$ proportional to $s$. | 5 s. |
| `python -B kappa_polar.py` | Polar form of the quadrature for $\kappa$. | 1 s. |
| `python -B check_series.py --order 64` | Second data set, $\alpha=2/(3-\zeta)$, $\beta=6(\zeta+2)/[5(\zeta+4)]$: the series through weight 64 (degrees $n+1$, exact south-axis values) against a rational factorization at finite $s$ (`rational_jump.py`) at ten points including both axes, agreeing to $7.2\times10^{-21}$ at $s=0.3$, $x=-0.999999$. | 16 s. |
| `Get["verify_identities.wl"]` | Wolfram: 16 identities, including the cancellation of all inverse powers of $\omega$ in $\mathcal E$ for every $x$, the norm constants, the degree bound, both quadratures and the south-axis extraction. Transcript in `out_identities.txt`. | Seconds. |
