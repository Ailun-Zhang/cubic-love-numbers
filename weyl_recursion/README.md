# Weyl recursions

[Reproduction guide](../REPRODUCING.md) · [Checks](../SMOKE_TESTS.md)

Compare two recursions for the axisymmetric modes and the nonlinear sources through fifth order. Run the commands in this directory in a scratch copy.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B rn_tides.py --catalog channels.txt --mode B2 B2 B2 > rn_tides.log` | Exact multivariate recursion in Weyl coordinates with seeds of both towers ($c=\ell+1$, $\ell\le6$; $c=\ell-1$, $2\le\ell\le6$) through fifth order in the amplitudes, with the full Reissner–Nordström background: 9,747 nonlinear candidate channels, every logarithmic coefficient of $(U,\Phi,\kappa)$ zero; both quadratures for $\kappa$ and elementary flatness at both poles. `channels.txt` lists every channel; `--mode B2 B2 B2` also prints the explicit cubic quadrupole solution. | 7 s. |
| `python -B -u rn_full_check.py > rn_full_check.log` | Independent recursion in $T=N^{-1}$ and $Y=\Phi-N$ with the Legendre basis: 9,764 targets, 9,722 nonzero sources before projection, no failed projection. | 8 s. |
| `Get["rn_identities.wl"]` | Wolfram: the reduction of the four-dimensional equations, the quadrature identities, the linear modes and their exponents, and spectral checks of the factorization. Transcript in `rn_identities.log`. | Seconds. |
