# Angular reduction and fit

Set \(N=c+1\), \(u=m^2\), and
\[
 H_j(u)=((j+1)^2-u)((j+2)^2-u).
\]
For \(m\geq0\) let \(\phi_{j,m}=j!\, e_{j,m}/(j+m)!\). Its A amplitude is one. The negative components acquire the same phase on input and output. The four formulas below consequently hold for both signs of \(m\).

## Exact angular reduction

After extracting the coefficient of \(q^2T\), an obstruction is an equivariant map from \(\operatorname{Sym}^2 V_2\otimes V_j\) to \(V_L\). The symmetric square comprises \(V_0,V_2,V_4\), each once. For each intermediate \(J\) satisfying the triangle conditions, coupling to \(V_L\) has multiplicity one. Multiplication followed by projection provides a nonzero intertwiner because the sum \(J+j+L\) is even in our channels. The all-zonal Gaunt coefficient is then nonzero. At \(Q=P_2(z)\), the \(J=0,2,4\) projections of \(Q^2\) are all nonzero, as one sees from
\[
 P_2^2=\tfrac15+\tfrac27 P_2+\tfrac{18}{35}P_4.
\]
Thus the possible profiles are spanned by projections of \(T,z^2T,z^4 T\), with \(z=\cos\theta\).

The associated-Legendre recurrence, in the A basis, is
\[
 z\phi_{j,m}=a_j\phi_{j+1,m}+b_j\phi_{j-1,m},\qquad
 a_j=\frac{(j+1)^2-u}{(j+1)(2j+1)},\qquad b_j=\frac{j}{2j+1}.
\]
An inadmissible harmonic represents zero at the bottom of the degree ladder. This convention gives the same polynomial expressions at \(j=|m|\) since \(a_{j-1}=0\) there. The axisymmetric theorem annihilates the value at \(u=0\) of each matrix entry, since the two input towers can be varied independently.

* At \(L=j+4\), the sole profile is \(a_ja_{j+1}a_{j+2}a_{j+3}\). Its value at zero is nonzero, so the physical coefficient vanishes identically.
* At \(L=j+2\), the paths for \(z^2\) and \(z^4\) share \(a_ja_{j+1}\). For \(z^4\), the remaining factor is \(b_j a_{j-1}+b_{j+1}a_j+b_{j+2}a_{j+1}+b_{j+3}a_{j+2}\), affine in \(u\). Vanishing at zero therefore leaves a single profile proportional to \(uH_j(u)\). This proves the dependence on \(m\) of both diagonal entries.
* At \(L=j\), each \(z^2\) path has one raising step and each \(z^4\) path has two. Their coefficients are polynomials of degree at most two in \(u\). Vanishing at zero leaves \(u(h_j+g_j u)\).

The terms \(s^2T\) and \(sQT\) vanish for every level. Here the intermediate spin is respectively 0 or 2. In each permitted channel the all-zonal matrix element is nonzero and the physical coupling has multiplicity one. The zero obstruction for independent coaxial amplitudes \(s,q,T_{j,0}\) sets that reduced coefficient to zero. The grading and odd degree exclude any level-\((c+1)\) datum from an obstruction at level \(c+2\), since it would first need to couple to a single level-one factor. The simple indicial root permits at most a single logarithm at this first forced level while the lower coefficients contain no logarithms.

## Reduced-coefficient fit

In the order of rows \(N,N+2\) and columns \(N-2,N\), write
\[
 M=\begin{pmatrix}
  a_N u H_{N-2}(u) & u(h_N+g_N u) \\
  0 & d_N u H_N(u)
 \end{pmatrix}.
\]
The training data give the candidates
\[
\begin{aligned}
 a_N&=-\frac{6(N+3)(2N^2-4N+9)}
 {N^2(N-1)(N+1)(2N-3)(2N-1)(2N+1)(2N+3)},\\
 d_N&=-\frac{6(N-2)(N+3)(2N^2+8N+15)}
 {N(N+1)^3(N+2)(2N+1)(2N+3)^2(2N+5)},\\
 g_N&=-\frac{90(N-2)(N+3)}{N(N+1)^2(2N-1)(2N+1)(2N+3)^2},\\
 h_N&=-\frac{3N(N+1)-1}{5}g_N.
\end{aligned}
\]
The scalar fits use the implementation-A tables at \(c=2,\ldots,6\). The denominator factorizations are empirical ansatzes. The supplied sectoral formulas helped select them. The script independently interpolates each numerator and freezes the resulting formulas before reading any implementation-B run. The reduced denominator degree cannot be inferred uniquely from these finite data. In particular the vanishing of the trace of the fixed-\(Q\), fixed-degree upper-right operator, equivalent to the displayed ratio \(h_N/g_N\), is an additional relation beyond the angular restrictions.

For \(N\ge3\), \(2N^2-4N+9=2(N-1)^2+7>0\), and the other displayed quadratic is positive. Thus both diagonal scalar factors are negative. At \(1\le |m|\le N-2\) both \(H\) factors are positive, so the determinant is positive for the displayed forms. At \(|m|\in\{N-1,N\}\), \(H_N(u)>0\), and the surviving black column has a strictly negative lower entry. This argument for these reduced formulas requires an all-\(N\) derivation of \(a_N,d_N\) to become an unconditional injectivity proof for the physical map.

## Reproduction

Run from the proof workspace.

```powershell
python -I work/fit_entries/explore.py
python -I work/fit_entries/fit.py
python -I work/fit_entries/fit.py --test
```

The first command prints the input reduction and prime factors for the initial fits. The second writes the symbolic functions in `result.json` and checks all 80 A entries. The last command uses those frozen results to check every B file present, saving exact counts in `held_out_checks.json`. Only the final command reads B data. The two given sectoral formulas at \(m=N\) reduce identically to the fitted last column, which the second command also checks symbolically. The sectoral input study used \(N=9\) for its higher-channel fit, so the 30 implementation-B entries with \(m<N\) are the fully independent part of the 32-entry level-eight validation with respect to prior sectoral knowledge.
