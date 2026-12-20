# The first non-coaxial static tide of an extremal Reissner–Nordström horizon

**For $q\ne0$, the map is injective for every integer $c\ge2$ and $1\le |m|\le c+1$.** Its matrix is triangular. The upper harmonic $L=c+3$ detects every nonzero second-tower input. Once that input vanishes, the lower harmonic $L=c+1$ detects every nonzero MP input. The four entries below follow from the Einstein–Maxwell equations by exact symbolic calculation in two gauges.

## The matrix

Put $u=m^2$, $H_j(u)=((j+1)^2-u)((j+2)^2-u)$ and $p_c=3c^2+9c+5$. The rows are ordered by $L=c+1,c+3$ and the columns by $j=c-1,c+1$. For the first logarithm of $a=A_v/r$ in the affine chart,
$$
\binom{\lambda_{c+1,m}}{\lambda_{c+3,m}}
=q^2 M_{c,m}\binom{x}{y},\qquad
M_{c,m}=u
\begin{pmatrix}
-a_c H_{c-1}(u)& b_c(p_c-5u)\\
0&-d_c H_{c+1}(u)
\end{pmatrix},                                                    \tag{1}
$$
where
$$
\begin{aligned}
a_c&=\frac{6(c+4)(2c^2+7)}
 {c(c+1)^2(c+2)(2c-1)(2c+1)(2c+3)(2c+5)},\\
b_c&=\frac{18(c-1)(c+4)}
 {(c+1)(c+2)^2(2c+1)(2c+3)(2c+5)^2},\\
d_c&=\frac{6(c-1)(c+4)(2c^2+12c+25)}
 {(c+1)(c+2)^3(c+3)(2c+3)(2c+5)^2(2c+7)} .
\end{aligned}                                                     \tag{2}
$$
Delete the MP column for $|m|=c,c+1$. These are implementation A’s amplitudes. The sign corresponds to $A_v=r a$, $a(0)=1$, and the logarithm is $\log r$. In implementation B, with $m\ge0$, $e_{j,m}=(X+iY)^m P_j^{(m)}(Z)$, where $P_j^{(m)}$ denotes the ordinary $m$th derivative. At $\bar\zeta=0$ the harmonic is $(2\zeta)^mP_j^{(m)}(1)$, so its A amplitude is $\kappa_j=(j+m)!/j!$. Thus $M^A_{Lj}=(\kappa_L/\kappa_j)M^B_{Lj}$. The signs from the negative-$m$ convention cancel between input and output. In particular $Q=qP_2(Z)$ has A amplitude $q$. [Basis definitions and original-data driver](../solver_B.py)

For $1\le |m|\le c-1$,
$$
\det M_{c,m}=u^2a_cd_cH_{c-1}(u)H_{c+1}(u)>0.                  \tag{3}
$$
Each shifted square in the physical degree-$j$ column exceeds $m^2$ and every factor of $a_c,d_c$ is positive. For the two edge azimuths the $L=c+3$ entry of the surviving column is strictly negative. At $(c,m)=(5,5)$ the column is exactly $(0,-4860/5831)^{\mathsf T}$. At $m=0$ the entire matrix vanishes.

## Why the first nonlinear term has this form

A free datum of level $w$ has radial weight $w$ and ordinary parity $(-1)^{w+1}$. The antipodal and radial symmetry makes each obstruction odd in the number of data factors. The new level’s linear homogeneous solutions have free ordinary coefficients and create no log on their own. Every nonlinear monomial with a non-coaxial factor therefore needs at least two other positive weights. It first contributes at $n=c+2$, with one level-$c$ factor and two level-one factors. Terms formed entirely from the lower coaxial data vanish by the common-axis theorem. These observations exclude level-$(c+1)$ data, all cross terms involving another level-$c$ mode, and dependence on axial data of weights $2,\ldots,c-1$. At $c=2$, two level-two factors have even amplitude degree and also drop out. See the common-axis argument in SM Secs. S6–S8.

The two level-one factors can initially give $s^2T,sQT,Q^2T$. For $s^2T$, rotation equivariance allows only the identity on $V_j$ when $L=j$. For $sQT$ the representation $V_2\otimes V_j$ contains at most one $V_L$. For each allowed even triangle its zonal product has nonzero projection onto $P_L$ (equivalently the $3j$ symbol with all magnetic numbers zero is nonzero). In the remaining cases the projection is forbidden by the triangle rule. Taking $s,q,T_0$ independently in the coaxial family forces the coefficient of each allowed monomial containing $s$ to vanish. This proves independence of the monopole at every $c$. It permits a throat calculation with $s=0$ even though the supplied B runs take $s=-1$.

## The angular dependence

Fix $Q=P_2$ and let $\phi_{j,m}=e_{j,m}/\kappa_j$ for $m\ge0$. The associated Legendre recurrence gives
$$
 Z\phi_{j,m}=A_j(u)\phi_{j+1,m}+B_j\phi_{j-1,m},\quad
 A_j(u)=\frac{(j+1)^2-u}{(j+1)(2j+1)},\qquad B_j=\frac{j}{2j+1}. \tag{4}
$$
A harmonic below $|m|$ is zero. The symmetric square of $V_2$ is $V_0\oplus V_2\oplus V_4$. Each branch $V_k\otimes V_j\to V_L$ occurs at most once and, for the allowed even triangles, multiplication followed by harmonic projection realizes it. Thus the angular profiles at fixed $j,L$ are spanned by $\Pi_L(Z^{2r}\phi_{j,m})$, $r=0,1,2$.

For $L=j+4$ the sole raising path is nonzero at $m=0$. The common-axis zero kills its coefficient, proving $M_{21}=0$ identically. For $L=j+2$, each path contains $A_jA_{j+1}$, and a four-step path has just one additional up-down pair. Its remaining factor is at most affine in $u$. The zonal zero leaves a multiple of $uH_j(u)$. For $L=j$, returning paths have at most two up-steps, giving a polynomial of degree at most two in $u$, with zero constant. Thus the only radial quantities needed are two diagonal multipliers and the two coefficients of $M_{12}=u(h_c+g_c u)$. The argument extends to both signs of $m$ by reflection. [Detailed path calculation](fit_entries/angular.md)

## Direct derivation in affine Gaussian null coordinates

Use the static parametrization $g_{vv}=-r^2/\beta$, $g_{vA}=rP_A/\beta$, $g_{vr}=1$, $\Phi=r a$, and
$$
dt=dv-\beta\,dr/r^2-P_A\,dx^A/r,\qquad F=d\Phi\wedge dt.
$$
Closure gives $(r\partial_r-1)P_A=D_A\beta$ and the horizon cut fixes $P_1=0$. In the round complex dyad the fields are $(\beta,a,P_+,P_-,\gamma_{+-},\gamma_{++},\gamma_{--})$ with background $(1,1,0,0,2,0,0)$. The tensor residuals are those of $R_{\mu\nu}-2F_{\mu\alpha}F_\nu{}^\alpha+\tfrac12g_{\mu\nu}F^2$ and $\nabla_\mu F^{\mu\nu}$. [Tensor contractions](../../non_axisymmetric/implementation_a/gnc.py) · [Linear pencil](../../non_axisymmetric/implementation_a/indicial.py)

At radial exponent $t>1$ and scalar angular eigenvalue $J=L(L+1)$, let $S$ be the residual using the lower jet alone. The $rr$ row gives the new angular trace $\tau=2S_{rr}/[t(t-1)]$. Define $U=t\tau/2-S_{vr}$ and $V=t\tau/2-S_{\mathrm M}$, where $S_{\mathrm M}$ is the $v$-component of the contravariant Maxwell residual in the dyad implementation. Eliminating $P_A$ gives
$$
\begin{pmatrix} A&B\\ C&D \end{pmatrix}
\binom{\beta_t}{a_t}=\binom{U}{V},\quad
A=\tfrac{t+1}{2}\Big(t+2-\tfrac{J}{t-1}\Big),\
B=2(t+1),\
C=-\tfrac{J}{t-1},\
D=J-t(t+1).
$$
Its determinant, at fixed $L$, is
$$
d(t,L)=-\frac{t+1}{2(t-1)}
 (t-L-1)(t-L+1)(t+L)(t+L+2).                                  \tag{5}
$$
At a nonresonant degree the ordinary coefficients are $(DU-BV,AV-CU)/d$. At a resonant degree the log coefficient is
$$
\lambda_{L}=\frac{\Pi_L(AV-CU)}{\partial_t d(t,L)|_{t=n}},
\qquad (A,C)\text{ evaluated at }t=n.                            \tag{6}
$$
Indeed $r^n\log r=\partial_t r^t|_n$, and the scalar determinant has a simple zero. At $n=c+2$ its slopes at $L=c+1,c+3$ are respectively $-(c+3)(2c+3)(2c+5)/(c+1)$ and $(c+3)(2c+5)(2c+7)/(c+1)$. A log-free source can produce only one power of $\log r$ here. This proves the absence of $\log^2 r$ and higher powers at the first obstruction. [Independent adjugate formulation](../../non_axisymmetric/implementation_a/projection_check.py)

The following finite calculation evaluates the source in (6). All operations act on rational functions of the free symbol $c$.

1. Keep the coefficient of $Q^2T$ by working modulo $Q^3,T^2$ in the two **amplitude degrees**. A bidegree $(i,k)$ has radial exponent $i+kc$. Insert the unit quadrupole $(\delta\beta,\delta a,\delta\gamma_{+-})=(0,Q,8Q)$ with vanishing shift and shear. For a unit tide $T$ at $c$ use $\delta a=T$, $\tau=0$ and $\delta\beta=-2T$ in the MP tower or $2(c-1)T/(c+2)$ in the second tower. Then $P_\pm=D_\pm\delta\beta/(c-1)$ and $\gamma_{\pm\pm}=2D_\pm P_\pm/c$.
2. Insert the linear fields into the tensor residuals. At bidegree $(2,0)$ the scalar degrees are $0,2,4$ and $t=2$. At $(1,1)$ they are among $j-2,j,j+2$ and $t=c+1$. Solve the preceding nonresonant system in each degree. The other components are $P_\pm=D_\pm\beta_t/(t-1)$ and $\gamma_{\pm\pm}=2D_\pm P_\pm/t+2S_{\pm\pm}/[t(t+1)]$. This reconstructs the full induced fields at the only two intermediate weights needed.
3. Reinsert these fields, select bidegree $(2,1)$, and apply (6). For a scalar supported on the finite degree set $\mathcal J$, the projector is $\prod_{k\in\mathcal J\setminus\{L\}}(\mathcal C-k(k+1))/(L(L+1)-k(k+1))$, with $\mathcal C=-D_-D_+$. At cubic order $\mathcal J$ lies in $j-4,j-2,j,j+2,j+4$. The dyad ladder acts by $D_+X_h=(j-h)X_{h+1}$, $D_-X_h=-(j+h)X_{h-1}$ and the product rule.
4. To recover any $m\ge0$, let $p_{ab}$ be the coefficients of $Q_{-a}Q_{-b}T_{a+b}$ in this projected north-pole scalar, $0\le a\le b\le2$. Only these terms can reach $Q_0^2T_m$ under $D_+^m$. Write $(z)_{\underline k}=z(z-1)\cdots(z-k+1)$ and $\delta=L-j$. The coefficient is
$$
 \frac{(L-m)_{\underline\delta}}{(L)_{\underline\delta}}
 \sum_{0\le a\le b\le2}p_{ab}
 \binom{2+a}{a}\binom{2+b}{b}
 \frac{(m)_{\underline{a+b}}}{(j)_{\underline{a+b}}}.             \tag{7}
$$
The binomial factors distribute derivatives onto the two quadrupoles. The prefactor is $(j)_{\underline m}/(L)_{\underline m}$ from normalizing the output. Factoring (7) gives (1)–(2). The full pole-coefficient table makes this last rational simplification reproducible. [Symbolic tensor calculation](derive_field/derive.py) · [Pole coefficients](derive_field/pole_coefficients.json) · [All-$m$ reduction](derive_field/all_m.py)

One can use $c\ge7$ throughout the generic calculation so every intermediate degree is nonnegative and the denominators $(j)_{\underline k}$ in (7) exist. The remaining $c=2,\ldots,6$ are covered exactly by the integer-spin calculation with the physical bottom of each representation imposed. It directly raises the projected scalar $m$ times. A second calculation restores the ordinary cubic coefficients and substitutes them and the logarithmic kernel into **all 16** Einstein, Maxwell and staticity rows. It verifies the linear inputs, both quadratic sources, the leading-log kernel and the ordinary cubic residual for both towers, with $c$ symbolic and again at every integer $c=2,\ldots,10$. This residual test also includes the arbitrary level-one monopole. [Residual test](derive_field/check_recurrence.py) · [Results](derive_field/residual_checks.json)


## Independent derivation from the static quotient

There is a shorter way to reproduce the radial calculation using scalars on the sphere. In the static metric $-N^2dt^2+N^{-2}\bar g$, define $h=2/(N+\Phi)$ and $b=(\Phi-N)/2$ as in Sec. S6. Take geodesic polar coordinates $\bar g=d\rho^2+\rho^2\gamma_{AB}dx^Adx^B$ and put
$$
D_\rho=\rho\partial_\rho,\quad H=\rho h,\quad B=b/\rho,\quad
V=(D_\rho-1)H,\quad W=(D_\rho+1)B,\quad Z_0=(1-HB)^{-1}.
$$
Thus $N=\rho(H^{-1}-B)$, $\Phi=\rho(H^{-1}+B)$, and the throat is $H=1,B=0,\gamma=\Omega$. In this section $H,B$ denote quotient fields. Define $K=\tfrac12\gamma^{-1}D_\rho\gamma$ and $k=\operatorname{tr}K$. The two reduced scalar equations and the $rr$ Ricci equation give
$$
\begin{aligned}
[(D_\rho+1)(D_\rho+2)+\Delta_\Omega]B
 &=-kW-(\Delta_\gamma-\Delta_\Omega)B
       -2HZ_0(W^2+|dB|_\gamma^2),\\
[(D_\rho-1)D_\rho+\Delta_\Omega]H
 &=-kV-(\Delta_\gamma-\Delta_\Omega)H
       -2BZ_0(V^2+|dH|_\gamma^2),\\
(D_\rho+1)k&=-\operatorname{tr}(K^2)-8Z_0^2VW .
\end{aligned}                                                     \tag{8}
$$
For example, the physical shape operator of a $\rho$-sphere in $\bar g$ is $(I+K)/\rho$. The radial Riccati identity gives $\rho^2\bar R_{\rho\rho}=-(D_\rho+1)k-\operatorname{tr}(K^2)$, which fixes the sign in (8). See Eq. (S75) and the linear polar solutions in Secs. S6 and S9.

The linear shape perturbation is pure trace. Write $\gamma=e^{2\psi}(\Omega+p+\cdots)$ with the first nonzero trace-free $p$ of amplitude degree two. Then $k=2D_\rho\psi$, $\operatorname{tr}(K^2)=k^2/2$ through cubic order, and the angular trace-free Riccati equation in three dimensions gives
$$
 D_\rho(D_\rho+1)p_{AB}
  =-8\big(D_AH_1D_BB_1+D_AB_1D_BH_1\big)^{\rm TF}.             \tag{9}
$$
Here the subscript 1 means linear in the amplitudes. Indeed $\bar R^A{}_{\rho B\rho}$ has the same trace-free part as $\bar R^A{}_B$, and the latter is fixed by the angular gradients of $h,b$ in Sec. S6. For the scalar sources through cubic order one needs
$\Delta_\gamma f=e^{-2\psi}[\Delta_\Omega f-D_A(p^{AB}D_Bf)]$ and $|df|_\gamma^2=e^{-2\psi}|df|_\Omega^2$ through the orders entering (8). These necessary equations determine the coefficients used below, and the full GNC residual check verifies compatibility with the remaining constraints. Higher-order metric terms multiply an angularly constant background or exceed the required amplitude degree.

For unit $Q=P_2$, the linear fields are $B_Q=P_2/2$, $H_Q=-P_2/2$, $k_Q=4P_2$. For a unit MP amplitude use $B_T=0,H_T=-\phi_{j,m}$. For a unit second-tower amplitude use $B_T=(2j-1)\phi_{j,m}/[2(j+1)]$, $H_T=-3B_T/(2j-1)$. In both cases $k_T=8B_T$. At each intermediate bidegree solve (8) in the order $B,k,\psi,H$, after using (9) for the quadratic shear. The eigenvalue of $\Delta_\Omega$ is $-L(L+1)$. For an explicit intermediate check,
$$
(12+\Delta_\Omega)B_{Q^2}
 =-18P_2^2-\tfrac12|dP_2|_\Omega^2,\qquad
B_{Q^2}=-\tfrac7{20}P_0-\tfrac{13}{14}P_2+\tfrac{36}{35}P_4 .    \tag{10}
$$
For a mixed MP input $B_{QT}=0$. For a mixed second-tower input the three possible coefficients come from the same inversion at $t=c+1$.

All angular products in (8)–(9) can be computed by (4). In particular
$G(f,g)=Df\cdot Dg=[\Delta(fg)-f\Delta g-g\Delta f]/2$.
For $P^{AB}=D^AfD^Bg+D^AgD^Bf-\Omega^{AB}G(f,g)$ the shear term is computed from
$$
\begin{aligned}
D_A(P^{AB}D_Bh)={}&(\Delta f)G(g,h)+(\Delta g)G(f,h)-G(f,g)\Delta h\\
 &+G(f,G(g,h))+G(g,G(f,h))-G(h,G(f,g)).
\end{aligned}
$$
At $n=c+2$ denote the right-hand sides of the first two equations in (8) by $S_B,S_H$. The upper log is $2(L+1)\Pi_L S_B/[(2L-1)(2n+3)]$ with $L=n+1$. In the lower channel $L=n-1$, first insert the ordinary particular coefficient $\Pi_L B_n=\Pi_L S_B/[(n+1)(n+2)-L(L+1)]$ into the trace equation and $S_H$. The lower electric log is $-\Pi_L S_H/(2n-1)$.

To transfer these coefficients to affine gauge, the first log satisfies the homogeneous linear equations. Its electric amplitude is $-H_{\log}$ in the MP channel and $2(L+1)B_{\log}/(2L-1)$ in the second channel. To check the radial normalization, use ingoing time $v=t+G_0$ with $|dG_0|_{\bar g}^2=N^{-4}$. The affinely parametrized rays have spatial velocity $X^i=N^2\bar g^{ij}\partial_jG_0$ and unit $\bar g$ speed. Their radial velocity is therefore unchanged at linear amplitude order. At a first log of weight $n$ their angular displacement starts at $O(\rho^n\log\rho)$ and the first possible log of $r-\rho$ is $O(\rho^{n+2}\log\rho)$. The angular displacement acts trivially on the leading $\Phi=\rho$. The $n=1$ lapse quadrupole vanishes, so the earlier logarithm of the ingoing time is angularly constant. This gives precisely the transfer used above. [Coordinate argument and tensor reconstruction](verify/polar_transfer.md)

For a short way to check the last simplification, at $m=1$ the two computed diagonal entries are
$$
-\frac{6(c-1)(c+4)(2c^2+7)}
 {(c+1)(2c-1)(2c+1)(2c+3)(2c+5)},\qquad
-\frac{6(c-1)(c+4)^2(2c^2+12c+25)}
 {(c+2)^2(2c+3)(2c+5)^2(2c+7)} .
$$
They determine $a_c,d_c$ by the angular lemma. The off-diagonal result at $m=1$ is $3c(c+3)b_c$ and at $m=2$ is $12(c^2+3c-5)b_c$. Substitution into $u(h_c+g_cu)$ gives $h_c=p_c b_c$ and $g_c=-5b_c$. A separate execution carries **both** $c$ and $m$ symbolically through (8)–(9), giving identically zero differences from all four Gaussian-null expressions in $\mathbb Q(c,m)$. At $L=|m|$ the physical lowering ladder ends. A formal excursion below that degree cannot return to a physical output because $A_{|m|-1}(m^2)=0$. The finite-spin check imposes the boundary explicitly. [Polar recurrence](polar/quotient.py) · [Bivariate computation and zero residuals](verify/symbolic_polar.json)

## Horizon regularity and the analytic statement

Let $\lambda_-,\lambda_+$ be the full spherical coefficients in degrees $n-1,n+1$. In the sign convention used above the scalar invariant obeys
$$
 [r^n\log r]F_{\mu\nu}F^{\mu\nu}=-4(n+1)(\lambda_-+\lambda_+).
$$
For instance, in the static quotient $F^2=-2|d\Phi|_{\bar g}^2$. Only the product of the background radial gradient and the first radial log contributes at this weight. Since the two degrees and their azimuthal components are linearly independent, a nonzero lowest non-coaxial datum forces a nonzero harmonic in this scalar. Smooth higher free data cannot cancel it.

The associated Gaussian-null tensor coefficients are
$$
\begin{aligned}
[r^n\log r]g_{AB}
 &= (D_AD_B)^{\rm TF}\!
       \left(-\frac{4\lambda_-}{n(n-1)}
             +\frac{4\lambda_+}{n(n+2)}\right),\\
[r^{n-1}\log r]F_{rA}
 &=D_A\left(\frac{n+1}{n-1}\lambda_-+\frac{n}{n+2}\lambda_+\right).
\end{aligned}
$$
These coefficients satisfy the full linearized indicial system and specialize to the regularity formulas in Sec. S9 at $n=4$. Both angular maps are injective on the two degree spaces for $n\ge4$. Consequently, for a solution realizing the differentiated polyhomogeneous expansion, the metric and $F^2$ are $C^{c+1}$ but fail to be $C^{c+2}$ across the horizon. The Maxwell two-form itself is $C^c$ but fails to be $C^{c+1}$. Angular nodes of the leading coefficients are compatible with this regularity of the fields on a horizon collar. [Indicial tensor check](verify/polar_kernel.py) · [Regularity coefficients](verify/polar_kernel.json)

**The formal expansion is log-free exactly when all free data share the axis of the nonzero quadrupole.** Necessity follows by taking the first non-coaxial level and applying (3) separately to each nonzero $|m|$. For sufficiency, each finite axial jet can be matched by choosing the two free axis coefficients successively at each weight and extending that finite list to holomorphic axis data. Section S8 then gives zero for every formal log coefficient. For the solution class of Sec. S8 with holomorphic axis data, real on the real axis, the coaxial expansion converges and extends real-analytically. This gives the analytic if-and-only-if criterion in that class. An arbitrary infinite formal sequence of coaxial amplitudes need not specify convergent axis data. See Sec. S8 for the analytic hypotheses.


## Exact checks and reproduction

- **Independent symbolic identities.** The four GNC expressions, four polar expressions and four fitted expressions each simplify to (1) over the rationals. All 12 comparison residuals vanish. The integer-spin GNC run separately evaluates 108 MP and 144 second-tower entries, including $m=0$, for $c=2,\ldots,10$. [Identity checks](identity_checks.json) · [Complete GNC certificate](derive_field/method.md)
- **Full A polynomials.** The audit reads the full level-eight polynomial export once. It checks 336 azimuthal log polynomials containing 77,229 nonzero monomials before restriction. For each $c=2,\ldots,6$ it keeps all zonal lower data and arbitrary data at and above $c$. Through level $c+2$ only $q^2T_m$ survives and only at log power one and level $c+2$. It checks both signs of $m$ and reproduces all 80 positive-$m$ matrix entries, including zeros. [Audit](verify/a_audit.json) · [Compact extraction](verify/a_extract.json)
- **Holdouts.** The exploratory fit used A at $c=2,\ldots,6$. The supplied regular-polygon family informed the denominator ansatz. Every B file at $c=8$ was reserved for comparison. Of its 32 scalar entries, 30 are also independent of the supplied sectoral information. As a wholly unseen level, $c=10$ was evaluated directly from the polar equations with finite harmonic spaces. All 40 physical entries agree. This last comparison used a separate solver from B. [Fit and training record](fit_entries/result.json) · [Finite polar results](polar/polar_finite.json)
- **Special cases.** At $c=2,m=1$ the two rows are $(-4/21,1/42)$ and $(0,-19/154)$, giving $\det M=38/1617$. At $m=N=c+1$ the second column reduces symbolically to $(\alpha_N,4\alpha_{N+2}/(N+2))^{\mathsf T}$ with the two functions specified in the question. All 16 supplied sectoral numbers for $3\le N\le10$ agree, and the continuation of the two second-tower entries vanishes at $N=2$. [Sectoral values](../../regular_polygons/out_closed_forms.txt) · [Symbolic reductions](identity_checks.json)
- **Wolfram verification.** Differentiating the factored scalar determinant at fixed angular degree gives the two nonzero slopes following (6). With real $N=c+1\ge3$, `Reduce` returns `False` for the existence of a nonnegative $M_{11}$ on $1\le m\le N-2$ and a nonnegative $M_{22}$ on $1\le m\le N$. The same evaluation returns $(-1/3,1/6)$ and $(5/3,2/3)$ for the metric and $F_{rA}$ coefficients at $n=4$. [Wolfram calculation](verify/check_signs.wl)

The [basis conversion](verify/compare.py) reconstructs each entry from the raw coefficients in all 72 [B runs](../jobs_B.txt). All 144 B entries and all 80 A entries agree exactly with the closed form. The methods overlap on 72 entries, leaving 152 distinct comparisons. At $c=9$ the six runs sample $m=1,4,9,10$. The B solver also checks that the lower-level logarithms vanish before writing its two leading coefficients. [Per-level counts and input checksum](verify/comparison.json)

| Level $c$ | A entries | B entries | Distinct entries |
|---:|---:|---:|---:|
| 2 | 8 | 0 | 8 |
| 3 | 12 | 12 | 12 |
| 4 | 16 | 16 | 16 |
| 5 | 20 | 20 | 20 |
| 6 | 24 | 24 | 24 |
| 7 | 0 | 28 | 28 |
| 8 | 0 | 32 | 32 |
| 9 (selected modes) | 0 | 12 | 12 |
| **Total** | **80** | **144** | **152** |


Run from the `higher_levels/` directory with Python 3.12 and SymPy. These commands use exact rational arithmetic. The order below regenerates the files needed by the later comparisons.

~~~powershell
python -I derivation/derive_field/all_m.py
python -I derivation/derive_field/check_recurrence.py
python -I derivation/polar/quotient.py
python -I derivation/polar/quotient.py --finite
python -I derivation/verify/symbolic_polar.py
python -I derivation/verify/polar_kernel.py
python -I derivation/fit_entries/fit.py
python -I derivation/fit_entries/fit.py --test
python -I derivation/verify/extract_a.py
python -I derivation/verify/compare.py --require-complete
python -I derivation/check_identity.py
~~~

The field-equation derivations need no map tables, fitted coefficients or B runs as inputs to their source calculations. The fit uses an empirical denominator choice. Equation (1) is established independently by the two source calculations. These commands write their outputs under `derivation/`.
