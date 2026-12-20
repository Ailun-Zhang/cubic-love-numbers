# Matrix factorization

[Reproduction guide](../REPRODUCING.md) · [Checks](../SMOKE_TESTS.md)

Test the matrix construction on both hemispheres and check the field equations and regularity at each axis. Run the commands in this directory in a scratch copy.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B wh_factorization_check.py` | Order-by-order rational factorization through third order on both hemispheres, the field equations of the extracted matrix, the sign-flipped branch obtained by exchanging the roots, and the first-order fields with the angle-independent residue of the time transformation. Ends with `ALL CHECKS PASSED`. | About 7 min. |
| `python -B check_factorization.py --order 6 --ell-max 5` | Independent factorization with the throat factors removed, in $\mathbb Z[y,z]$: 8,007 amplitude monomials of both towers through sixth order, each checked against the full matrix equation, unit determinant, the coset symmetry, both axes and both quadratures for $\kappa$, with a negative control. Prints a SHA-256 digest of all coefficients and ends with `PASS`. | About 4 min. |
| `Get["local_identities.wl"]` | Wolfram: 17 identities, including the stripped factor products, the linearized operators for arbitrary weight, the Weyl closure identity, both polar quadratures and the ingoing determinant. Transcript in `out_local_identities.txt`. | Seconds. |
