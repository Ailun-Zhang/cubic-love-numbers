# Four-derivative Einstein–Maxwell theory and the extremal RN tidal resonance

Route A supports Letter Eq. (7), SM S7 and the “Four-derivative terms” row of Table S1. Equations (1)–(15) below use local numbering, with $a=c_1$, $d=c_2$ and $b=c_3$. The secular equation gives both exponent shifts, and two radial calculations give the linear conversion for degrees two and three. The nonlinear pure-quartic example, radial flow and fourth-derivative crossover are additional results. The crossover plotted here concerns the fourth derivative of the invariant. SM S7 also compares the coefficients of the logarithms in the invariant itself.

In four spacetime dimensions, both electrostatic towers retain their Einstein–Maxwell exponents to first order in all parity-even four-derivative coefficients. The level-four cubic resonance survives. At fixed multipole the exponents differ by two, which permits a second resonance once the radial variation of the spherical exterior is included.

On the full exterior there is a linear quadrupolar $r^3\log r$ in $F_{\mu\nu}F^{\mu\nu}$. Its fourth transverse derivative scales as $1/r$. For comparable applied tides of size $\epsilon$, it overtakes the classical cubic logarithm where $x|\log x|$ falls below a specified Wilson coefficient times an angular factor divided by $\epsilon^2$, with $x=r/r_+$. The coefficient, the matching convention, and an example with physical units are given below. All EFT statements use the branch continuously connected to Einstein–Maxwell.

## 1. Action, charge and corrected exterior

Use signature $(-+++)$, $R^\mu{}_{\nu\rho\sigma}=\partial_\rho\Gamma^\mu_{\sigma\nu}-\partial_\sigma\Gamma^\mu_{\rho\nu}+\cdots$, $\varepsilon_{tR\theta\phi}=+\sqrt{-g}$, and $\hbar=c_{\rm light}=1$. Write $F=dA$, $X=F_{\mu\nu}F^{\mu\nu}$, $Y=F_{\mu\nu}{}^\star F^{\mu\nu}$. The Riemann-tensor basis is

$$
 S={1\over16\pi G}\int\!d^4x\,\sqrt{-g}\,
 \big[R-X+aX^2+bY^2+d R_{\mu\nu\rho\sigma}F^{\mu\nu}F^{\rho\sigma}\big]. \tag{1}
$$

Here $a,b,d$ have units of length squared. Redefinitions of $g_{\mu\nu},A_\mu$, integration by parts, the leading equations of motion and the four-dimensional Euler density eliminate the redundant terms. For conversion, ${\rm tr}(F^4)=X^2/2+Y^2/4$. In the Weyl-tensor basis the coefficients are $a_C=a+d,\ b_C=b+d,\ d_C=d$, since the Ricci terms in $R_{\mu\nu\rho\sigma}F^{\mu\nu}F^{\rho\sigma}-C_{\mu\nu\rho\sigma}F^{\mu\nu}F^{\rho\sigma}$ equal $X^2+Y^2$ on the leading equations. Metric functions and $X$ below refer to (1). The RN background and applied tides are electric. In a static chart $F=d\Phi\wedge dt$, so $Y$ vanishes throughout this sector. This electric restriction matters because generic Wilson coefficients break electric–magnetic duality. [Kats, Motl and Padi](https://arxiv.org/abs/hep-th/0606100) · [Cheung, Liu and Remmen](https://arxiv.org/html/1801.08546) · [Horowitz et al., Sec. 2.1](https://arxiv.org/html/2403.00051v2#S2.SS1)

Fix the positive geometric electric flux $q=(4\pi)^{-1}\int_{S^2}{}^\star H$, where $H^{\mu\nu}=-\frac12\partial\mathcal L_{\rm bracket}/\partial F_{\mu\nu}$. Use areal radius $R$, time of unit norm at infinity, $M=G M_{\rm ADM}$, and

$$
 ds^2=-n^2f\,dt^2+{dR^2\over f}+R^2d\Omega^2,\qquad
 A=V(R)\,dt,\qquad E={V'\over n}>0 .
$$

The solution, with $V(\infty)=0$ and terms through one Wilson insertion, is

$$
\begin{aligned}
 f={}&1-{2M\over R}+{q^2\over R^2}
 -{4d q^2\over R^4}+{7d M q^2\over R^5}
 -{(16d+2a)q^4\over5R^6},\\
 n={}&1+{3d q^2\over2R^4},\\
 V={}&-{q\over R}-{d M q\over R^4}
       +{(8a+9d)q^3\over10R^5},\\
 E={}&{q\over R^2}\left[1+{4dM\over R^3}
                         -{(4a+6d)q^2\over R^4}\right].
\end{aligned} \tag{2}
$$

The perturbation calculation adds the constant $-V(r_+)$ to set the horizon potential to zero. Solving $f(r_+)=f'(r_+)=0$ gives

$$
  M_{\rm ext}=q-{2a+d\over10q},\qquad r_+=q-{a\over q}. \tag{3}
$$

One derivation eliminates $V'$ at fixed displacement. Up to boundary terms and a common constant, the radial Routhian is

$$
 n\left[2(1-f-Rf')-{2q^2\over R^2}
       +{4a q^4\over R^6}-{4d q^2 f'\over R^3}
       +{24d q^2 f\over R^4}\right].
$$

Varying $n,f$ and fixing the asymptotic integration constants gives (2). For an independent check, varying all four functions $n,f,S,V$ in the original action before imposing the areal gauge $S(R)=R$ reproduces zero in the time, radial, angular and Maxwell equations at each retained order. The horizon voltage also equals $dM_{\rm ext}/dq$. In the Cheung–Liu–Remmen normalization $d_0=(2a+d)/4$, so their extremality shift $2d_0/(5M^2)$ agrees with $q/M_{\rm ext}-1$. [Extremality calculation, Sec. 6.3](https://arxiv.org/html/1801.08546#S6.SS3)

With dimensionless throat coordinates $\rho,\tau$, the extremal limit has

$$
 ds^2=v_1(-\rho^2d\tau^2+d\rho^2/\rho^2)+v_2d\Omega^2,\qquad
 F=e\,d\rho\wedge d\tau,\qquad
 \boxed{v_1=q^2+2(a+d),\quad v_2=r_+^2=q^2-2a,\quad e=q.} \tag{4}
$$

In (2) these follow from $v_1=2/f''(r_+)$, $v_2=r_+^2$ and $e=v_1 E(r_+)$. A second derivation substitutes the product directly into (1). With
$$
 W=v_1v_2\left[-{2\over v_1}+{2\over v_2}+{2e^2\over v_1^2}
             +{4a e^4\over v_1^4}+{4d e^2\over v_1^3}\right],
$$
the equations $W_{v_1}=W_{v_2}=0,\ W_e=4q$ give (4). In particular the two radii generally differ even though the polar exponents below stay integer.

## 2. The static polar spectrum

Set $K=\ell(\ell+1)$, $z=c(c+1)$. Write $\hat a=a/r_+^2,\ \hat b=b/r_+^2,\ \hat d=d/r_+^2$, and use $\eta=\max(|\hat a|,|\hat b|,|\hat d|)$ for power counting. Replacing $r_+$ by $q$ in a hatted Wilson coefficient changes the formula only beyond the retained order. In the scalar-derived sector with $\ell\ge2$, the physical indicial polynomial is

$$
 P_0(z,K)=z^2-2(K+1)z+K(K-2)
 =[z-\ell(\ell-1)][z-(\ell+1)(\ell+2)] .
$$

For an explicit derivation choose $y=\log\rho$ and write the static metric as $-N^2dt^2+B^2dy^2+S^2d\Omega^2$. On the throat take $N=\sqrt{v_1}\rho e^u,\ B=\sqrt{v_1}e^v,\ S=\sqrt{v_2}e^w,\ \Phi=q\rho(1+p)$. Spatial scalar gauge freedom sets the radial-angular metric and trace-free sphere metric amplitudes to zero for $\ell\ge2$. For spatial metric $h$ and $Z=h^{ij}\Phi_i\Phi_j$, the static action density reduces to

$$
 \sqrt h\left[N R[h]+{2Z\over N}+{4a Z^2\over N^3}
              +{4d\over N^2}D^i\Phi D^j\Phi D_iD_jN\right].
$$

Here $R_{titj}=N D_iD_jN$, and the Einstein term has been integrated by parts. Take its second variation pairing $(u,v,w,p)\propto\rho^cY_{\ell m}$ with a test variation $\rho^{-1-c}Y_{\ell m}^*$. The radial measure is $d\rho$, and the only angular contractions needed are $\int |Y|^2=1,\ \int |DY|^2=K$. In units $q=1$, restoring dimensionless coefficients in the answer, the resulting four-by-four determinant is

$$
 \det M=64 K(K-2)\,[1+10\hat a+8\hat d]\,P_0(z,K)+O(\eta^2). \tag{5}
$$

Both the explicit operators and their changes to the background (4) enter this result. At $\ell=1$ the trace-free sphere harmonic is absent. Fixing the remaining angular gauge by $w=0$ and varying $u,v,p$ gives $64(c-2)(c+3)[1+12\hat a+8\hat d]$ through first order. The regular electric dipole has $c=2$. A putative slow dipole is excluded by the centred, regular, balanced horizon conditions. The calculation retains regular roots on the perturbative EFT branch.

| Applied mode or response | $\ell$ | Tower | $c_{\rm EM}$ | First-order $\delta c$ |
|---|---:|---|---:|---:|
| $\mathcal Q$ | 2 | slow | 1 | 0 |
| $\mathcal D$ | 1 | fast (MP in Einstein–Maxwell) | 2 | 0 |
| $\mathcal O$ | 3 | slow | 2 | 0 |
| $\lambda_3$ channel | 3 | fast | 4 | 0 |
| $\lambda_5$ channel | 5 | slow | 4 | 0 |

The cancellation holds for arbitrary $a,b,d$ and each fixed physical multipole. Equation (5) establishes a four-derivative property of this sector. An all-orders nonrenormalization theorem, or a corrected multicentre family, would require a separate argument.

There are two cross-checks. The lower-root shift of Horowitz–Kolanowski–Remmen–Santos (HKRS), Eq. (17), contains $D-4$. Locality and the product isometries give a rational secular equation in $K,z$. After clearing denominators the first correction vanishes identically on $K=\ell(\ell+1), z=\ell(\ell-1)$, since it vanishes for infinitely many integer $\ell$. Substituting $\ell\mapsto-\ell-1$ proves the upper-root cancellation for ordinary multipoles. The exceptional dipole was checked separately. A numerical second variation using the unreduced four-dimensional curvature also verifies all five modes, including the dipole. [HKRS, RN calculation](https://arxiv.org/html/2303.07358v3#S3)

Chen–de Rham–Tolley give the flat two-derivative lower branch in Eq. (4.3). Their explicit four-derivative calculation in Appendix E.2 uses $D=5$. HKRS's Kerr–Newman $c=2$ examples approach **vector-type** RN perturbations at $Z=Q/M=1$. Their $c=1$ parallelly propagated curvature on the matched Kerr–Newman solution carries an overall $1-Z^2$ (PDF Eq. (5.26), HTML Eq. (83)). The Kerr–Newman scaling shift can have a nonzero RN limit in their calculation even as its tidal-force coefficient vanishes. The separate static polar calculation fixes the quadrupole result here. Equations (4)–(5) imply the absence of an $\epsilon\delta_Q/r$ tidal singularity here. [Chen, de Rham and Tolley](https://arxiv.org/html/2408.05549v2#A5.SS2) · [HKRS, Kerr–Newman, Sec. 5](https://arxiv.org/html/2403.00051v2#S5)

## 3. Cubic forcing and the hypothetical detuning scale

Let $r$ be the outward affine distance from the horizon on the transverse ingoing null congruence, $g_{vr}=1$, and $x=r/r_+$. The scale in $\log x$ fixes a finite homogeneous term. Use the dimensionless electric profile $p_{\rm GN}=A_v/x=r_+a_{\rm Letter}$, and let $I=r_+^2 F_{\mu\nu}F^{\mu\nu}$. The normalization agrees with the $M=q=1$ calculation at zero Wilson coefficients. Denote the Letter's projections by the trilinear maps $\mathcal V_{oi}$, with $i=D,O$ and $o=3,5$. For $H_j=\Pi_j(\mathcal Q^2)$, the nonzero classical sources are

$$
\begin{aligned}
 \lambda_{3D}&=\Pi_3[\mathcal D(-20H_2/21+5H_4/7)],\\
 \lambda_{3O}&=\Pi_3[\mathcal O(15H_2/28-55H_4/126)],\\
 \lambda_{5O}&=\Pi_5[\mathcal O(-57H_2/22+1235H_4/396)],\qquad \lambda_{5D}=0 .
\end{aligned} \tag{6}
$$

Thus $\lambda_{oi}=\mathcal V_{oi}(\mathcal Q,\mathcal Q,i)$ already includes the amplitudes. At first order in the EFT the four mismatches $2\delta_Q+\delta_i-\delta_o$ are **all zero**, including the pair whose classical coupling vanishes. A new $O(\eta)$ vertex in a classically absent channel would require its own nonlinear calculation. The nonzero coefficients in (6) receive relative corrections of order $\eta$ for generic fixed data. That ordering applies to the indicated monomial and channel. When its classical projection cancels, the first EFT contribution can be the whole signal. [Classical projection](../../non_axisymmetric/implementation_b/check_formula.py) · [Physical normalization and exterior data](../../exterior_sources/README.md)

For general shifts set $u=2\delta_Q+\delta_i,\ v=\delta_o,\ D_{oi}=u-v$, and impose zero forced amplitude at the matching point $x=1$. After projection on a simple output root and division by the derivative of its indicial operator, the radial equation is
$$
 (x\partial_x-4-v)h_{oi}=\lambda_{oi}^{\rm eff}\,x^{4+u}.
$$
All other indicial factors are regular at $c=4$ in the fixed harmonic. Their effects on the residue are included in $\lambda_{oi}^{\rm eff}=\lambda_{oi}+O(\eta)$ at fixed input amplitudes. A free homogeneous term $C_o x^{4+v}$ encodes matching. Direct integration gives

$$
 h_{oi}=\lambda_{oi}^{\rm eff} x^{4+v}
 \begin{cases}
    [\exp(D_{oi}\log x)-1]/D_{oi},&D_{oi}\ne0,\\
    \log x,&D_{oi}=0.
 \end{cases} \tag{7}
$$

For $|D_{oi}\log x|\ll1$ this is $\lambda_{oi}^{\rm eff}x^{4+v}\log x$ to relative $O(D_{oi}\log x)$. Recovering the classical power $x^4$ also requires $|v\log x|\ll1$. The expansion about the classical dimensions starts with $x^4[\log x+(u+v)\log^2x/2+\cdots]$. A genuinely split resonance resolves into two powers at
$$
   r_{\rm det}\sim r_{\rm match}\exp[-1/|D_{oi}|]. \tag{8}
$$
The order-one choice in this criterion and the matching radius affect its numerical value. The four-derivative polar calculation supplies **no finite $r_{\rm det}$**. A prediction exponentially close to the horizon would also need control of higher-order shifts and the accuracy of their exponents times $|\log x|$.

## 4. An earlier logarithm on the spherical exterior

The exact product geometry tests the leading powers. In the full spherical solution, the radial operator also has coefficients proportional to $x,x^2,\ldots$. A slow $\ell$-pole $x^{\ell-1}$ can therefore force its own fast $x^{\ell+1}$ solution. Equivalently, two powers of the spherical weight-one deformation supply the missing weight. This is linear in the **applied tide**, with the spherical background held fixed. The effect vanishes in two-derivative electrovacuum.

For a unit-normalized exterior clock, the linear contributions in the Letter's variables are

$$
 \boxed{\displaystyle
 p_{\rm GN}\supset k_Q\,\mathcal Q\,x^3\log x
                      +k_O\,\mathcal O\,x^4\log x,\qquad
 k_Q=-{12\over35}(20\hat a+31\hat d),\quad
 k_O=-{2\over7}(44\hat a+67\hat d).} \tag{9}
$$

The outputs have $\ell=2,3$, respectively. The dipole input occupies its fast branch already. The terms in (9) are proportional to the square of the spherical weight-one amplitude if that amplitude is varied independently. The full normalized RN exterior has unit spherical amplitude at leading order. In a strictly homogeneous product throat this particular source is absent.

**Frobenius derivation.** Expand the linearized operator as $M_0(x\partial_x)+x M_1(x\partial_x)+x^2M_2(x\partial_x)+\cdots$ on (2). Solve the slow root and its first Taylor coefficient. At the fast root $c_f=\ell+1$, write the regular correction as a particular coefficient plus $k_\ell v_f\log x$, with $v_f$ the fast eigenvector of unit electric amplitude. If $w$ is the left null vector of $M_0(c_f)$, the solvability condition is $k_\ell=-wS/[wM'_0(c_f)v_f]$, where $S$ includes the solved lower coefficients. In the variational normalization of the script the projections are

| Slow input | $wS$ at two derivatives | $wS$ at first EFT order | $wM'_0v_f$ |
|---|---:|---:|---:|
| $\ell=2$ | 0 | $-96(20\hat a+31\hat d)$ | $-280$ |
| $\ell=3$ | 0 | $-120(44\hat a+67\hat d)$ | $-420$ |

All four radial Euler equations vanish coefficient by coefficient after including (9). Areal radius offset and the normalized affine radius agree to leading order at zero Wilson coefficients. The fast logarithmic metric eigenvector obeys $\delta\log N+\delta\log B=0$. The induced change of the affine parameter cannot change the displayed leading scalar or potential log at order $\eta$.

**Independent derivation.** In the exterior action, pair the known classical regular slow solution with a singular test solution of the same $\ell$ and exponent $-\ell-2$, the adjoint partner of the fast root. The residue of their first-order bilinear density at $R=r_+$ measures the logarithm. To see this, write the Green identity for the uncorrected self-adjoint radial equations and insert $v_f\log x$. Its boundary concomitant contains the constant Wronskian times $\log x$. All total derivatives of meromorphic terms have zero residue, so the forced coefficient is minus the residue divided by the Wronskian. Using the exact Einstein–Maxwell profiles of the exterior solution gives Wronskians $-40,-56$ and exactly (9) after normalizing the incident electric amplitude. A separate six-equation Einstein–nonlinear-Maxwell solve checks the pure $a$ quadrupole, including the constraints. [Green pairing](resonance_pairing.wl) · [Frobenius calculation](polar_frobenius.wl) · [Einstein–nonlinear-Maxwell residuals](diag_f4_linear.wl)

**Nonlinear level three.** The classical cancellation and common-axis analyticity also rely on the two-derivative equations. For an explicit EFT check take $d=0$, measure lengths in units of $q$, and normalize the leading classical spherical and quadrupole data by $q^2F^2=-2+x[8s+\mathcal T(\Omega)]+\cdots$, with $\mathcal T=-8\mathcal Q$. The coefficient of $(a/q^2)x^3\log x$ in $q^2F^2$ is

$$
 -{96\over7}s^2\mathcal T+{12\over5}s\Pi_2(\mathcal T^2)
 -{3\over10}\Pi_2(\mathcal T^3)-{5\over54}\Pi_4(\mathcal T^3). \tag{10}
$$

The first term recovers (9). Even at $s=0$, an aligned quadrupole by itself gives a cubic EFT logarithm. To obtain (10), solve the axisymmetric polynomial recursion through weight three for $\mathcal T=-8U P_2$. The two resulting coefficients of $P_2,P_4$ are $768s^2U/7+1536sU^2/35+2304U^3/35,\ 1024U^3/77$. Direct Ricci and Maxwell residuals vanish through this order, including the off-diagonal and sphere-shear equations. The relevant degree-two and degree-four representations each occur at most once in the corresponding symmetric powers of the quadrupole, so the axisymmetric values fix the displayed equivariant maps. In particular the coefficient of $s\Pi_4(\mathcal T^2)$ is zero. The general $d$-dependent nonlinear coefficients at this weight remain open. [Nonlinear recurrence and tensor-equation checks](bg_level3.wl)

## 5. Which term dominates a common observable?

Compare the **nonanalytic part** of $\partial_x^4 I$ on the same transverse null geodesic. The physical derivative $\partial_r^4 F^2$ adds a common factor $r_+^{-6}$. Regular tidal Taylor coefficients and the smooth RN background contribute a finite part to the fourth derivative. At the first logarithmic weight the background electric field gives $\delta I=-4\partial_x(x\,\delta p_{\rm GN})$ in horizon units. This follows either by inverting the Gaussian-null metric or from $F^2=-2|D\Phi|_h^2/N^2$ in static coordinates. Angular field components have no first variation against the spherical radial field. The classical cubic log can be evaluated by this same linear contraction, since all products of lower classical fields are analytic.

Write $\mathcal Q=\epsilon Q_*,\ \mathcal D=\epsilon D_*,\ \mathcal O=\epsilon O_*$, and $\lambda_3+\lambda_5=\epsilon^3 L_*(\Omega)$. At a direction where both $Q_*$ and $L_*$ are nonzero, the two leading terms being compared are

$$
\begin{array}{c|c|c}
 & I\ \text{at its logarithmic weight} & (\partial_x^4 I)_{\rm nonanalytic}\\ \hline
 \text{exterior quadrupole} & -16 k_Q\,\epsilon Q_*\,x^3\log x
          & -96 k_Q\,\epsilon Q_*/x\\
 \text{classical level four} &-20\epsilon^3 L_*\,x^4\log x
          & -480\epsilon^3 L_*\,\log x
\end{array} \tag{11}
$$

Indeed $(x^3\log x)^{(4)}=6/x$ and $(x^4\log x)^{(4)}=24\log x+50$. Within this perturbative expansion a nonzero $x^3\log x$ makes the scalar $C^2$ with a divergent third derivative. The classical $x^4\log x$ first gives a divergent fourth derivative. A change of the matching scale shifts only a regular term at that weight. The octupole in (9) adds $-480 k_O\epsilon O_*\,\log x$ to the same diagnostic. Comparing magnitudes and using the interior root of the Lambert function gives

$$
\begin{aligned}
 S_Q&={12\over175}\,|20\hat a+31\hat d|\,
             {|Q_*|\over|L_*|},\qquad y={S_Q\over\epsilon^2},\\
 \text{classical larger than linear quadrupole}
   &\ \Longleftrightarrow\ x|\log x|>y,\qquad
 x_\times=\exp[W_{-1}(-y)]={-y\over W_{-1}(-y)} .
\end{aligned} \tag{12}
$$

For $0<y\ll1$, $x_\times\simeq y/|\log y|$ to logarithmic accuracy, and $r_\times=r_+x_\times$. The quadrupolar contribution grows larger further inward. On $0<x<x_{\max}<e^{-1}$, a classical window exists when $y<x_{\max}|\log x_{\max}|$. Since the maximum of $x|\log x|$ on $0<x<1$ is $1/e$, a classical interval requires $y<1/e$ even in that extended range. Equations (11)–(12) are estimates for the singular pieces in a near-horizon expansion. Finite terms and higher radial powers, including subleading logarithms of the linear quadrupole, matter near its outer edge. Independent signs can also give a cancellation near equality.

To dominate the linear octupole one also needs $\epsilon^2 |L_*|\gg |k_O O_*|$. With fixed generic shapes, natural comparable Wilson combinations and $s=1$, a parametrically broad classical window therefore requires $\sqrt{\eta}\ll\epsilon\ll1$, with the more precise angular and radial factors in (12). The $O(\eta\epsilon^2,\eta\epsilon^3)$ terms at level three are smaller than the $O(\eta\epsilon)$ term in this generic ordering. Tuning $20a+31d=0$ removes the linear quadrupole conversion. Tuning $44a+67d=0$ removes the linear octupole conversion. Angular nodes, vanishing classical projections, independent tidal amplitudes, or removal of the spherical matching mode change the comparison. With unequal amplitudes one may simply compare $|k_Q\mathcal Q|/5$ with $|\sum\lambda_{oi}|x|\log x|$. A projection onto $\ell=5$ eliminates both linear conversions in (9), while projection onto $\ell=3$ keeps the octupolar one. At the north pole of the Letter's first example $Q_*=0$ even though $L_*\ne0$.

A hypothetical shifted quadrupole would contribute $-8\epsilon Q_* x^{1+\delta_Q}$ to $I$. Its fourth derivative contains $(1+\delta_Q)\delta_Q(\delta_Q-1)(\delta_Q-2)x^{\delta_Q-3}$. In the perturbative log window the comparison would be $x^3|\log x|\gtrsim |Q_*\delta_Q|/(30|L_*|\epsilon^2)$. Writing the right-hand side as $y_3$, the conditional inner root is $x=\exp[W_{-1}(-3y_3)/3]$ for $0<3y_3<1/e$. This gives a cube-root power up to the logarithm and shape factors **if** a leading quadrupole shift exists. Equation (5) sets its coefficient to zero. In curvature language, the postulated $\epsilon\delta_Q x^{\delta_Q-1}$ parallelly propagated divergence is absent. The actual $x^3\log x$ fast quadrupole in the angular metric contributes $O(\eta\epsilon\,x\log x)$ to parallelly propagated curvature. At this order curvature stays finite and its first transverse derivative generically diverges. The original level-four metric log first makes the second curvature derivative diverge. [Classical regularity in the exterior calculation](../../exterior_sources/README.md) · [Scalar and metric contractions](diag_invariant.wl)

## 6. Radial RG with the angular indices retained

Choose the energy convention $\mu/\mu_0=x$, increasing outward. In standard quantization a static source for an $\mathrm{AdS}_2$ operator of dimension $h_i=c_i+1$ scales as $x^{h_i-1}$. For a dimensionless running radial amplitude $g_i$, the linear equation is $d g_i/d\log\mu=c_i g_i$. In a basis projected onto the output eigenspace and normalized as in (6),

$$
 {d g_o\over d\log\mu}=c_o g_o+
   \sum_{i=D,O}\mathcal V^{\rm eff}_{oi}(g_Q,g_Q,g_i)+\cdots . \tag{13}
$$

The ellipsis includes other sources, including spherical data when matching to RN. The map is symmetric in its two quadrupoles and carries the magnetic quantum numbers via the sphere projections. For $G_i=x^{-c_i^{(0)}}g_i$, strip off the engineering weights $c_i^{(0)}$. Since $4=1+1+2$, the projected equations become
$$
 \dot G_i=\delta_i G_i,\qquad
 \dot G_o=\delta_o G_o+\sum_i\mathcal V^{\rm eff}_{oi}(G_Q,G_Q,G_i),
 \qquad \dot G\equiv dG/d\log\mu
$$
at the specified order in tidal data (the first equation is for the source modes). With $t=\log(\mu/\mu_0)$ and $V_{oi}^0=\mathcal V^{\rm eff}_{oi}(G_Q(0),G_Q(0),G_i(0))$, the solution is
$$
 G_o(t)=e^{\delta_o t}\left[G_o(0)+\sum_i V_{oi}^0
                  {e^{D_{oi}t}-1\over D_{oi}}\right].
$$

Multiplying by $x^4$ reproduces (7). At the retained Wilson order $G_Q,G_i$ are constant in this monomial, and $\mu\,dG_{5,o}/d\mu=\sum_i\mathcal V^{\rm eff}_{oi}(G_{2,Q},G_{2,Q},G_{3,i})$, where the first subscripts now denote operator dimensions. The subtraction in $5=2+2+3-2$ converts three input dimensions and one output dimension to source weights $h_i-1$. In the $\mathcal Q^2\mathcal D$ and $\mathcal Q^2\mathcal O$ channels the Letter's $x^4\log x$ is the leading classical resonant logarithm. Expanding a genuinely detuned solution generates leading powers of anomalous dimensions times $\log x$. The four-derivative theory generates none of that tower through a first-order anomalous dimension in these channels.

A finite change $G_o\mapsto G_o+\kappa G_Q^2G_i$, with a fixed angular contraction, shifts its mixing coefficient by $\kappa D_{oi}$. At resonance the logarithmic residue survives this change. Away from resonance a diagonalizing change involves $1/D_{oi}$ and is singular in the resonant limit. These are classical radial flow coefficients in the stated normalization. Extracting a quantum OPE coefficient would require a boundary dictionary and canonically normalized operators. The earlier exterior term is another resonant monomial in this language, $G_s^2G_Q$ into dimension four, with $h_s=2$. [Bañados, Schwimmer and Theisen, on resonant AdS fields](https://arxiv.org/abs/hep-th/0604165)

## 7. Electron-loop and generic UV estimates

**Electron Euler–Heisenberg term.** In rationalized units the canonical field is $\mathscr F=F/\sqrt{4\pi G}$ and $e_{\rm el}^2=4\pi\alpha_{\rm em}$. One electron gives $\alpha_{\rm em}^2[(\mathscr F^2)^2+\frac74(\mathscr F{}^\star\mathscr F)^2]/(90m_e^4)$. Thus, for the electromagnetic Euler–Heisenberg operators by themselves,

$$
  a_{\rm EH}={\alpha_{\rm em}^2\over90\pi Gm_e^4},\qquad
  b_{\rm EH}={7\over4}a_{\rm EH},\qquad d_{\rm EH}=0,\qquad
  \delta_Q=\delta_D=\delta_O=\delta_{3+}=\delta_{5-}=0
  \quad\hbox{at four derivatives, first order}. \tag{14}
$$

In particular the scale $\hat a_{\rm EH}$ sets the size of a **mixing coefficient** even though it cancels from the exponents. The independent curvature–photon operators in curved-space QED can be included in (1) and obey the same exponent cancellation. Equation (14) and the numbers below isolate the leading electromagnetic weak-field term. [Heisenberg and Euler](https://arxiv.org/abs/physics/0605038) · [Electron-loop coefficients in Einstein–Maxwell conventions, Sec. 2.1](https://arxiv.org/html/2403.00051v2#S2.SS1)

There are two expansion conditions. The derivative expansion requires $m_e r_+\gg1$. The quartic truncation in the electric field also requires
$$
 \chi={e_{\rm el}|\mathscr E_h|\over m_e^2}
       \simeq{\sqrt{\alpha_{\rm em}}\over\sqrt G\,m_e^2 r_+}\ll1,
 \qquad
 \hat a_{\rm EH}={\alpha_{\rm em}\over90\pi}\,\chi^2 . \tag{15}
$$
The second expression follows independently by comparing the quartic and Maxwell terms evaluated on the extremal electric field. Restoring units with the reduced Compton wavelength and Planck length, $\chi=1$ at $r_+\simeq7.88\times10^8\,{\rm m}$, and $\sqrt{a_{\rm EH}}\simeq4.00\times10^6\,{\rm m}$. A large Compton hierarchy alone permits strong fields where (14) cannot be used as the leading field expansion. The estimates treat the charged background as stationary on the timescale of interest. [Electric-field and pair-production calculation](https://arxiv.org/abs/hep-th/9607124)

**Generic heavy scale.** In geometric power counting $a=\bar a/\Lambda_{\rm UV}^2,\ b=\bar b/\Lambda_{\rm UV}^2,\ d=\bar d/\Lambda_{\rm UV}^2$, with order-one barred coefficients, all five shifts are again zero at this order. The exterior conversions scale as $(\Lambda_{\rm UV} r_+)^{-2}$ for fixed multipole. Ignoring shape factors, a broad classical interval requires $(\Lambda_{\rm UV}r_+)^{-1}\ll\epsilon\ll1$. If “order one” instead multiplies the **canonical** operator $c_F(\mathscr F^2)^2/\Lambda_{\rm UV}^4$, use $a=c_F/(\pi G\Lambda_{\rm UV}^4)$. A canonical $c_R R_{\mu\nu\rho\sigma}\mathscr F^{\mu\nu}\mathscr F^{\rho\sigma}/\Lambda_{\rm UV}^2$ gives $d=4c_R/\Lambda_{\rm UV}^2$. For such power counting both the derivative and field-strength expansions must be small.

**A nonnodal example.** Take the balanced exterior data $Q_*=(n_1^2-n_2^2)/2,\ D_*=0,\ O_*=n_1n_2n_3$, and evaluate on $\boldsymbol n=(2,1,1)/\sqrt6$. Then $Q_*=1/4,\ O_*=1/(3\sqrt6),\ L_*=-37/(1386\sqrt6)$. Independent spherical quadrature of (6) gives $L_*=-0.0108984031$. For $\epsilon=10^{-2}$ and $s=1$, the leading near-horizon estimates are

| Coefficients | $\sqrt{S_Q}$ | $x_\times$ | Classical / linear quadrupole in $\partial_x^4 I$ at $x=10^{-2}$ | Linear octupole / classical level-four log |
|---|---:|---:|---:|---:|
| Electron Euler–Heisenberg, $r_+=10^{11}\,{\rm m}$ | $2.25\times10^{-4}$ | $5.10\times10^{-5}$ | 91.3 | 0.00252 |
| Geometric UV, $\Lambda_{\rm UV}r_+=10^4,\ \bar a=\bar d=1$ | $8.96\times10^{-4}$ | $1.19\times10^{-3}$ | 5.74 | 0.0396 |

For the first row, $\chi=0.00788,\ \hat a=1.60\times10^{-9}$. Including all terms of (10) changes the level-three coefficient by $0.14\%$ on this ray. The estimated inner crossover is $5.1\times10^6\,{\rm m}$ in the chosen affine normalization. The interval $10^{-3}\le x\le10^{-2}$ spans $10^8$ to $10^9\,{\rm m}$ from the horizon in this normalization. Across it the classical singular fourth derivative exceeds the linear quadrupolar one by factors of about 14 to 91. These distances are affine distances, and the ratios concern the named nonanalytic contributions. The full diagnostic also contains smooth pieces.

![Classical and linear-EFT regimes in the affine fourth derivative, for the QED example and indicated angular ray](eft_crossover.png)

The curve is $x|\log x|\epsilon^2=S_Q$ for the QED row. The dashed line selects $\epsilon=0.01$. A full six-derivative theory can shift the indicial roots. If it generates $\delta_Q^{\rm higher}$, a classical window must additionally satisfy $x^3|\log x|\gg |Q_*\delta_Q^{\rm higher}|/(30|L_*|\epsilon^2)$. Six-derivative coefficients and the true fixed-coupling limit $x\to0$ are outside the accuracy of this calculation. In particular one cannot insert an iterated four-derivative estimate for $\delta_Q^{\rm higher}$ as a prediction of (1).

## 8. Reproduction and checks

The Einstein–Maxwell cubic map and balanced exterior family are inputs. Independent quadrature evaluates the map for the example above and for the non-symmetric example of SM S2. The latter gives $\lambda_3=-1/63,\lambda_5=95/693$ and $-20(\lambda_3+\lambda_5)=-80/33$. The new calculations use real $q,r_+>0$, $0<x<1$, perturbatively small Wilson coefficients, fixed physical multipoles, and a regular exterior root. Lambert $W_{-1}$ denotes the real interior branch for $0<y<1/e$.

| Calculation | Reproducer | Saved result and independent check |
|---|---|---|
| Exterior and throat | [bg_verify.wl](bg_verify.wl) | [Radial equations, double root, first law and separate product variation](bg_results.txt) |
| All polar roots, including dipole | [polar_indicial.wl](polar_indicial.wl) | [Exact determinants](polar_indicial_output.txt) and [independent numerical tensor action](polar_tensor_numeric.py) with [numerical shifts](polar_tensor_numeric_output.txt) |
| Full-exterior linear logarithms | [polar_frobenius.wl](polar_frobenius.wl) and [resonance_pairing.wl](resonance_pairing.wl) | [Fourteen four-component residuals](polar_frobenius_output.txt) and [independent residues and Wronskians](resonance_pairing_output.txt) |
| Pure $a$ quadrupole | [diag_f4_linear.wl](diag_f4_linear.wl) | [Direct tensor Frobenius solve](diag_f4_linear_output.txt) and [independent static-quotient numerics](diag_verify.py) with [residuals](diag_numerical_output.txt) |
| Genuine nonlinear level-three terms, $d=0$ | [bg_level3.wl](bg_level3.wl) | [Projected nonlinear equations and independent tensor residuals](bg_level3_results.txt) |
| Affine invariant, general detuning and radial RG | [diag_invariant.wl](diag_invariant.wl) and [rg_and_basis.wl](rg_and_basis.wl) | [Scalar and derivative checks](diag_invariant_output.txt) and [RG, scheme and invariant-basis identities](rg_and_basis_output.txt) |
| Numbers, harmonic projections and crossover figure | [eft_numbers.py](eft_numbers.py) | [Computed scales and numerical comparisons](eft_numbers_output.txt) |

The numerical tensor action uses 24-point Gauss–Legendre integration and finite differences. Its largest inferred derivative of a polar exponent is $2.6\times10^{-8}$ in horizon units, consistent with the exact zeros. At $x=10^{-8}$ the independent pure-$a$ residual divided by its level-three power is $2.39\times10^{-5}$ with the derived log and $34.28572$ when it is omitted. Successively smaller radii give limits of zero and $240/7$, respectively, in agreement with the exact solvability test. Independent 65-digit radial integration agrees with (7) to better than $10^{-50}$ relative error for positive, negative, zero and nearly coincident detunings.

**Scope of the result.** The leading spectrum, both linear conversion coefficients, and the pure-electromagnetic quartic level-three map were computed at first order in (1). Open calculations include the general $O(\eta)$ renormalizations of the level-four trilinear vertices, their values on classically vanishing channels, the nonlinear $d$-dependent level-three coefficients, the global corrected tidal boundary-value problem, and six-derivative exponent shifts. The matched estimates use the leading tidal amplitudes from the RN exterior and fixed data with a nonzero classical obstruction.

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `wolframscript -file verify_eft.wl` | eight groups of symbolic checks. `bg_level3_results.txt`, `bg_results.txt`, `polar_frobenius_output.txt`, `polar_indicial_output.txt`, `resonance_pairing_output.txt`, `rg_and_basis_output.txt`, `verification_summary.txt` | 7.5 |
| `wolframscript -file bg_level3.wl` | nonlinear pure-quartic level-three coefficients. `bg_level3_results.txt` | 5.8 |
| `wolframscript -file bg_verify.wl` | corrected exterior and product throat. `bg_results.txt` | 4.8 |
| `wolframscript -file diag_f4_linear.wl` | pure quartic invariant coefficient 768/7. `diag_f4_linear_output.txt` | 4.4 |
| `wolframscript -file diag_invariant.wl` | affine invariants, derivatives and resonant limit. `diag_invariant_output.txt` | 5.6 |
| `python -B diag_verify.py` | five scaled radial residuals with and without the log. `diag_numerical_output.txt` | 0.7 |
| `python -B eft_numbers.py` | single-thread result differs by one last place in one projection. `eft_crossover.png`, `eft_numbers_output.txt` | 3.8 |
| `wolframscript -file polar_frobenius.wl` | quadrupole and octupole Frobenius residuals. `polar_frobenius_output.txt` | 5.6 |
| `wolframscript -file polar_indicial.wl` | zero polar shifts including the dipole. `polar_indicial_output.txt` | 4.2 |
| `python -B polar_tensor_numeric.py` | independent four-dimensional tensor variation. `polar_tensor_numeric_output.txt` | 0.6 |
| `wolframscript -file resonance_pairing.wl` | Green pairings and Wronskians −40, −56. `resonance_pairing_output.txt` | 4.2 |
| `wolframscript -file rg_and_basis.wl` | seven zero flow and basis residuals. `rg_and_basis_output.txt` | 4.3 |
| `python -B eft_numbers.py` | default BLAS settings reproduce both stored files byte for byte. `eft_crossover.png`, `eft_numbers_output.txt` | 1.1 |

Times are wall seconds. The [smoke-test record](../../SMOKE_TESTS.md) gives the exit status and comparison for each command.
