# Regular polygons

Figure 2 and Eq. (S104) give the polygon sequence for a nonzero horizon quadrupole and a slow mode of degree $N$.

$N\ge3$ equal masses at the vertices of a regular polygon centered on the hole in the plane $n_3=0$ produce a tide with only the harmonics $m\equiv0\pmod N$, $\ell+m$ even, an axisymmetric quadrupole $\mathcal Q=\epsilon_{\mathcal Q}P_2(n_3)$, and no net force. The first non-axisymmetric datum is the second-tower mode $\epsilon_T\sin^N\theta\cos N\phi$ at level $N-1$, and the first logarithm is at level $N+1$:
$$[r^{N+1}\log r]\,F_{\mu\nu}F^{\mu\nu}=-4(N+2)\,\epsilon_{\mathcal Q}^2\epsilon_T\,[\alpha_N+\alpha_{N+2}((2N+3)\cos^2\theta-1)]\sin^N\theta\cos N\phi,$$
$\alpha_N=-18N(N-1)(N-2)(N+3)/[(N+1)^2(2N+1)(2N+3)^2]$ and $\alpha_{N+2}=-6N(N-2)(N+3)(2N^2+8N+15)/[(N+1)^2(2N+3)^2(2N+5)]$. These closed forms are the $m=N$ column of the matrix in [higher_levels](../higher_levels/README.md) ($c=N-1$); here they are checked against direct solutions for $N\le10$. For $N=3$ they give the two terms of Eq. (S86), in unit horizon amplitudes.

| Command | Check and expected output | Time (s) |
|---|---|---:|
| `python -B ngon_logs_A.py` | Implementation A's exact level-8 logarithmic polynomials with $\mathcal Q=P_2$ and $T=\sin^N\theta\cos N\phi$, $N=3,\ldots,7$: no logarithm below level $N+1$, the values of $\alpha_N,\alpha_{N+2}$ ($-1/14$, $-19/44$ for $N=3$), and no dependence on the $\ell=0$ datum. Output `out_a_ngon.txt`. | 1.5 |
| `python -B ngon_B.py N` | Implementation B for $N=3,\ldots,10$ with harmonics $m\equiv0\pmod N$ and Reissner–Nordström level one: $\alpha_N,\alpha_{N+2}$ and the ratio $-4(n+1)$ of the logarithms in $F_{\mu\nu}F^{\mu\nu}$ and $a$. Outputs `out_b_N*.txt`, `res_b_N*.json`; A and B agree for $N\le7$. | 8.6 ($N=4$) to 369 ($N=10$) |
| `python -B fit_closed_forms.py` | The closed forms against every exact value, $N=3,\ldots,10$; both vanish at $N=2$, the level-three channels. Output `out_closed_forms.txt`. | 0.5 |
