# Transfer from geodesic polar quotient coordinates to the affine horizon expansion

Write \(\bar g=d\rho^2+\rho^2 h_{AB}dx^Adx^B\), \(H=\rho h,\ B=b/\rho\), and use the static lapse \(N_{\mathrm{lapse}}=\rho(H^{-1}-B)\) and potential \(\Phi=\rho(H^{-1}+B)\). At the throat \(H=1,\ B=0,\ h_{AB}=\Omega_{AB}\). The variable \(n\) below denotes the radial weight. The unperturbed affine parameter agrees with \(\rho\).

The linear polar solution of the supplement gives \(H_1=-3B_1/(2j-1)\) at a second-tower weight \(n=j-1\). At an MP weight \(n=j+1\), \(B_1=0\) and \(H_1\) is free. Here subscripts \(1\) identify the term linear in the amplitude. Consequently, in a harmonic normalized to electric amplitude \(\lambda\), the coefficients of \(\delta\Phi=\rho^{n+1}\lambda\) and \(\delta N_{\mathrm{lapse}}=\rho^{n+1}\nu\) satisfy

\[
\begin{array}{c|c|c}
 & \lambda & \nu\\ \hline
 \mathrm{MP},\ j=n-1 &-H_1 &\lambda \\
 \mathrm{second},\ j=n+1 & 2(j+1)B_1/(2j-1)&-(n-1)\lambda/(n+2).
\end{array}
\]

In particular \(B_Q=q/2\). If a first logarithm occurs, its coefficient satisfies the homogeneous indicial equations because lower-level fields are log-free. The same table relates its barred coefficients to the electric logarithm, as the following coordinate argument confirms.

Ingoing null time \(v=t+G\) satisfies \(|dG|_{\bar g}^2=N_{\mathrm{lapse}}^{-4}\). The null normal \(X=g^{-1}dv\) is affinely geodesic because \(dv\) is null and exact. Its spatial components are \(X^i=N_{\mathrm{lapse}}^2\bar g^{ij}\partial_jG\), with \((X^\rho)^2=1-\bar g_{AB}X^AX^B\). An angle-dependent homogeneous integration constant in \(G\) describes the choice of the horizon cut. The first radial logarithm of \(G\) from integrating the smooth lapse is a monopole. The quadrupolar coefficient of the lapse at \(n=1\) vanishes by the table. Therefore \(\partial_A G\) and \(X^A\) are bounded before a tidal logarithm appears.

At first logarithmic weight \(n\ge4\), the coefficient of \(\rho^{n-1}\log\rho\) in \(G\) is \(-2\nu/(n-1)\). Products involving a positive-weight smooth perturbation have higher weight. The angular displacement of an affine ray with fixed initial angles \(\vartheta\) is

\[
[x^A-\vartheta^A]_{\rho^n\log\rho}
=-\frac{2D^A\nu}{n(n-1)}.
\]

Its radial speed first changes logarithmically by \(O(\rho^{n+1}\log\rho)\) or higher, by the norm identity and \(\bar g_{AB}=O(\rho^2)\). Thus \(r-\rho\) has no \(\rho^{n+1}\log\rho\) term. The displacement in angle has no effect on the angle-independent leading \(\Phi=\rho\). This proves that \([r^n\log r]a=[\rho^{n+1}\log\rho]\Phi\) in the same initial angular frame, and the same argument at first order in perturbation theory yields the free-data transfer. In static coordinates \(F=d\Phi\wedge dt\) gives \(F_{\mu\nu}F^{\mu\nu}=-2|d\Phi|_{\bar g}^2\), so the invariant coefficient is \(-4(n+1)\lambda\).

For \(\lambda=\lambda_-+\lambda_+\) in degrees \(n-1,n+1\), the pullback of \(N_{\mathrm{lapse}}^{-2}\bar g_{AB}\) plus the angular displacement gives, in the affine cut,

\[
[r^n\log r]g_{AB}
  =(D_AD_B)^{\rm TF}\left(-\frac{4\lambda_-}{n(n-1)}
                         +\frac{4\lambda_+}{n(n+2)}\right).
\]

The pure-trace terms cancel by direct substitution of the barred angular metric coefficient \(8B_1/(j-1)\) in the second tower and zero in the MP tower. Evaluating \(F_{rA}=\Phi_r t_A-\Phi_A t_r\) gives

\[
[r^{n-1}\log r]F_{rA}
  =D_A\left(\frac{n+1}{n-1}\lambda_-+\frac{n}{n+2}\lambda_+\right).
\]

The gradient and the tracefree Hessian are injective on both of these mutually orthogonal degree spaces when \(n\ge4\). For a solution realizing a differentiated polyhomogeneous expansion, the metric and \(F_{\mu\nu}F^{\mu\nu}\) consequently have optimal \(C^{n-1}\) regularity near a point where the respective log coefficients are nonzero. The two-form has optimal \(C^{n-2}\) regularity near a point with nonzero vector coefficient. These statements concern regularity across the horizon as a whole and allow angular zeros of each tensor coefficient.

The script `polar_kernel.py` substitutes both scalar potentials, the GNC shift, and the induced shears into all 16 rows of implementation A’s symbolic indicial pencil. The residual is identically zero in \(n\) for both towers, and the angular trace vanishes identically. The level-four coefficients reproduce the supplemental regularity section. The conventions and radial polar solutions are taken from the workspace’s `inputs/letter/supplement.tex`, especially “Reduced equations and the linear exterior” and “Regularity.”

