# Cubic electrostatic tidal response of near-extremal RN

[radial_samples.py](radial_samples.py) records the inputs evaluated by [numerical_check.py](numerical_check.py). The [radial amplitudes](radial_tails.csv) and [finite-gap samples](gap_samples.csv) permit separate fits. See the [fit results](radial_samples_output.txt) and [data dictionary](../../figures/data/README.md).

Route A supports Eqs. (4) and (9)–(11), SM Secs. S2–S5 and the “Cubic moments” row of Table S2. A charging transformation of the full non-extremal solution gives the response exactly in $k$ at cubic tidal order. The tables give its expansion through $k^9$. Route B uses inner-region matching. The force-balance relation $MG_1=QE_1$ is exact at linear tidal order. With $Q=1$ and $D=E_1$, the equality $E_1-G_1=k^2D/2$ in Sec. S5 is its expansion through $k^2$.

The mass-centred, horizon-generated response first appears at third order in the tidal amplitude. For general data the physical electric dipole and both degree-three moments start at $k^7$. At degree five both moments are
$$
 -\frac{16}{2205}\,\epsilon^3 k^9\lambda_5+O(\epsilon^3k^{11}).
$$
The degree-three $k^7$ moment depends on a different angular projection from $\lambda_3$. Write $D_7$ for the common degree-three $k^7$ coefficient and $N_9,E_9$ for the two $k^9$ coefficients, with $\epsilon^3$ removed. The combination that measures the extremal resonance is
$$
 \boxed{\ E_9-N_9+\tfrac{3}{14}D_7=-\tfrac{16}{735}\lambda_3\ } .
$$
The $\lambda_\ell$ here are evaluated on the first-order tidal data. All odd moments vanish at first and second order, and all the cubic coefficients vanish for common-axis tides. The construction is a static perturbation series on the electrovacuum tidal buffer.

## All angular coefficients through $k^9$

Write $D=\mathcal D_1=E_1$, $Q=\mathcal Q_1=E_2-G_2$, $O=\mathcal O_1=4(E_3-G_3)/5$, $A=(E_2+G_2)/2$, $B=(E_3+G_3)/2$. In this table alone $Q$ is a tidal harmonic. In the background and the target transformation $Q$ denotes the charge. Each row multiplies the following angular function by $\epsilon^3$. For the three letters $XYZ$ and intermediate degree $j$, use
$$
 {\cal H}_{\ell j}(X,Y;Z)=
 \begin{cases}
 \Pi_\ell[Z\,\Pi_j(XY)], & \ell_X+\ell_Y-j\ \text{even},\\
 \Pi_\ell\{Z,\Pi_j\{X,Y\}\}, & \ell_X+\ell_Y-j\ \text{odd},
 \end{cases}\qquad
 \{f,g\}=\boldsymbol n\cdot(\nabla f\times\nabla g).
$$
The gradients can be taken on any smooth radial extensions. The two brackets in the second line fix the sign, and the result is independent of the orientation convention for a single bracket. Each displayed coefficient acts on the harmonic *function*, without a factor of $4\pi$, a combinatorial multiplier or a normalization of its $m$-components. The omitted terms through $k^9$, including every power below $k^7$, have zero coefficient. Adding independently specified MP tides is precisely the contribution of the rows containing $A$ or $B$.

**Degree one.** The mass dipole is zero at the mass centre. The table gives $D_{\Phi,1}$ in $\Phi\supset\rho^{-2}D_{\Phi,1}$.

| $XYZ$ | $j$ | coefficient of $\epsilon^3 k^7$ | coefficient of $\epsilon^3 k^9$ |
|---|---:|---:|---:|
| QQD | 0 | $-160/63$ | $80/63$ |
| QQD | 2 | $40/9$ | $-20/9$ |
| QQO | 2 | $80/63$ | $20/63$ |
| QQO | 4 | $-20/21$ | $-5/21$ |
| OOD | 0 | 0 | $-10/9$ |
| OOD | 2 | 0 | $25/12$ |
| QAD | 0 | 0 | $32/21$ |
| QAD | 2 | 0 | $-8/3$ |
| QAO | 2 | 0 | $16/189$ |
| QAO | 3 | 0 | $10/567$ |
| QAO | 4 | 0 | $-4/63$ |
| QQB | 2 | 0 | $-32/189$ |
| QQB | 4 | 0 | $8/63$ |

**Degree three.** The entries give the coefficients of $\rho^{-4}{\cal H}_{3j}$ in $N,\Phi$, after factoring out $\epsilon^3$.

| $XYZ$ | $j$ | $k^7$, both | $k^9$, $N$ | $k^9$, $\Phi$ |
|---|---:|---:|---:|---:|
| QQD | 2 | $64/147$ | $64/441$ | $32/441$ |
| QQD | 4 | $-16/49$ | $-16/147$ | $-8/147$ |
| QQO | 0 | $-8/7$ | $-62/49$ | $-50/49$ |
| QQO | 2 | $93/49$ | $59/28$ | $331/196$ |
| QQO | 4 | $44/49$ | $187/189$ | $1067/1323$ |
| DDO | 0 | 0 | $-8/21$ | $-8/21$ |
| DDO | 2 | 0 | $5/7$ | $5/7$ |
| OOO | 0 | 0 | $-4/147$ | $-4/147$ |
| OOO | 2 | 0 | $75/196$ | $75/196$ |
| OOO | 4 | 0 | $-253/441$ | $-253/441$ |
| OOO | 6 | 0 | $429/4900$ | $429/4900$ |
| QAD | 2 | 0 | $64/2205$ | $64/2205$ |
| QAD | 3 | 0 | $-8/1323$ | $-8/1323$ |
| QAD | 4 | 0 | $-16/735$ | $-16/735$ |
| QAO | 0 | 0 | $24/35$ | $24/35$ |
| QAO | 2 | 0 | $-359/245$ | $-359/245$ |
| QAO | 4 | 0 | $-1804/6615$ | $-1804/6615$ |
| QQB | 0 | 0 | $48/245$ | $48/245$ |
| QQB | 2 | 0 | $-82/245$ | $-82/245$ |
| QQB | 4 | 0 | $-968/6615$ | $-968/6615$ |

**Degree five.** The only two entries multiply QQO, with $j=2,4$. For both $N$ and $\Phi$ they are $152/8085$ and $-988/43659$, respectively, at $\epsilon^3 k^9\rho^{-6}$. These give the multiple of $\lambda_5$ quoted above.

The machine-readable table is [angular_coefficients.json](angular_coefficients.json). A second calculation substituted the fields into the differential equations and recovered the entire table in 87 exact polarized projections, including zero couplings and configurations in excess of the rank of each angular map. [Strong-equation output](direct_coefficients_output.txt)

## Background and boundary data

The extremal convention $A_t=\Phi_0=N_0$ continues at positive charge as $\Phi_0=C-Q/(\rho+M)$. An additive constant is immaterial for nonzero harmonics. Reversing the Coulomb sign reverses all electric inputs and electric output moments and changes the balanced line to $MG_1=-QE_1^{\rm literal}$.

The moments are growing coefficients in an electrovacuum buffer. A coefficient of a scalar field at a prescribed coordinate power still requires a prescription identifying positions. The global asymptotically flat completion described in the [shell construction](../../exterior_sources/README.md#force-balance-and-a-distant-material-completion) can even be exactly spherical outside its sources. Its total asymptotic moments therefore cannot stand in for the buffer response.

The calculation below uses $Q=1$, $M=\sqrt{1+k^2}$, $\rho>k>0$, an amplitude expansion without factorials, and the time normalization of the [exterior solution](../../exterior_sources/README.md).

## Exact reduction at nonzero temperature

Use $t=\rho/k$, $d=t^2-1$. In the target null coordinates $\Phi\pm N$, apply the same Möbius map $z\mapsto(z-v)/(1-vz)$, $v=Q/(M+k)$, to the two potentials of a Schwarzschild seed of mass $k$. This is an isometry of $N^{-2}(dN^2-d\Phi^2)$ and leaves the quotient metric fixed. At infinity its inverse transforms the growing moments to $G_s=(MG-QE)/k$, $E_s=(ME-QG)/k$. In particular the balanced linear dipole has $MG_1=QE_1$. Holding $E_1$ fixed gives the even adjustment $G_1=QE_1/M$.

Use target Fermi coordinates with metric $\cos^2\chi\,d\sigma^2-d\chi^2$, where $\sigma=\tfrac12\log[(t-1)/(t+1)]+u$ and $\delta\chi=\delta\Phi_s/N_s$. In a round-conformal angular gauge write the seed quotient metric as $k^2[e^{2a}dt^2+d e^{2b}\Omega_{AB}(dx^A+V^A dt)(dx^B+V^B dt)]$, with divergence-free shift. The physical regular linear modes have $a=V=0$, $u\propto dP_\ell''$, $b\propto-2P_\ell'$ with the same constant, and $\chi\propto\sqrt d P_\ell'$. The linear radial operator on the two potentials is $L_m=(d\partial_t)' -\ell(\ell+1)-m^2/d$, with $m=2,1$, respectively. The terminating growing branches have zero independent decaying coefficient. The physical dipole has only the $m=1$ branch after the centre is fixed.

### Radial normalization and force balance

Use $\tau$ for Killing time. The exact seed fields are $N_s=e^\sigma\sec\chi,\ \Phi_s=e^\sigma\tan\chi$. Apply the fractional-linear map to $\Phi_s\pm N_s$ and recover the physical $N,\Phi$ by their half-difference and half-sum. The background then has $\Phi_0=-Q/(\rho+M)$. Adding a constant sets its horizon value to zero. Let $p_\ell=2^{-\ell}{2\ell\choose\ell}$, $C_{\ell m}=p_\ell\,\ell!/(\ell-m)!$, with $m=1,2$ the **radial order** here. The unit growing modes, with $w=\chi/\sqrt d$, are
$$
 Y^G_\ell=(u,b,a,w)=\frac{(dP_\ell'',-2P_\ell',0,0)}{C_{\ell2}},
 \qquad Y^E_\ell=\frac{(0,0,0,P_\ell')}{C_{\ell1}} .
$$
Their dimensionless multipliers are $k^{\ell-1}(MG_\ell-QE_\ell)$ and $k^{\ell-1}(ME_\ell-QG_\ell)$. The boost back to the physical potentials acts on the leading growing **and** independent decaying amplitudes by $k^{-1}\left(\begin{smallmatrix}M&Q\\Q&M\end{smallmatrix}\right)$. The output at a power $t^{-\ell-1}$ also acquires $k^{\ell+1}$ when expressed in $\rho$. The linear result agrees with the RN Love-number calculation of Rai and Santoni. [JHEP 07 (2024) 098](https://doi.org/10.1007/JHEP07(2024)098)

The smooth centred Schwarzschild seed has one independent electric dipole. The degree-one constraints fix its gravitational uniform force. In the charged variables this gives $G_1=QE_1/M$ and the dimensionless electric input $k^2 D/M$ at $Q=1$. At higher orders the calculation sets the independent extra growing harmonics to zero at a fixed matching scale. The driven degree-one metric and potential are retained. For a boundary prescription that counts the *raw* coefficient of $\rho Y_1$, let $g_p,e_p$ be its two coefficients in the driven order-$n$ solution below, stripping the log at the same scale. To impose a chosen raw electric coefficient $e_*$, the balanced gravitational coefficient is $g_p+(Q/M)(e_*-e_p)$. The required finite-radius trace follows by evaluating the same profiles at the buffer radius. At second order these driven terms include the quadrupole–octupole interaction. Both discrete-symmetry examples have identically zero vector trace. Choosing $E_1$ as the fixed dipole amplitude specifies the $k^9$ terms involving $D$.

### Solving the coupled equations

With $D_A$ the unit-sphere derivative, set $\dot f=\partial_t f-V^AD_Af$, $S_{AB}=D_{(A}V_{B)}$, $C=\cos^2\chi$, and $\operatorname{div}_\Omega V=0$. Up to an overall constant and an endpoint derivative the reduced Einstein–Maxwell action density per $dt\,d\Omega$ is
$$
 e^a(1-\Delta_\Omega b-C|Du|^2+|D\chi|^2)
 +d e^{2b-a}\left[
 (t/d+\dot b)^2-\tfrac12 S_{AB}S^{AB}
 -C(1/d+\dot u)^2+\dot\chi^2\right].
$$
It follows from the sphere curvature and the radial extrinsic-curvature combination $K^2-K^A{}_B K^B{}_A$. The axial spatial shift contributes when tides with different angular dependence interact. The spatial gauge fixes the conformal shape of the angular two-metric and the longitudinal shift. The lapse constraint, angular trace, axial momentum equation and both matter equations then suffice. The contracted Bianchi identity fixes the longitudinal momentum residual from its divergence and the angular trace-free residual from its divergence. A regular round two-sphere has no transverse trace-free two-tensor. The degree-one Killing shift fixes the rotating frame.

For a projected output of degree $\ell$ put $J=\ell(\ell+1)$. In the four scalar equations the linear part on $(u,b,a,w)$, in the normalizations of the scripts, is
$$
 \left(
 2[(du')'-Ju+2b'-a'],\
 -2(db')'-4u'+Ja+2ta',\
 (J-2)b-2tb'+2u'+2a,\
 -2d[dw''+4tw'+(2-J)w]
 \right).
$$
The direct calculation substitutes the lower-order fields into the full equations and cancels their residual by this operator. If $V=\boldsymbol n\times Dv$, the curl of the linear shift equation is $dJ(J-2)v/2$. It is inverted for every $J>2$. The $J=2$ constraint has zero source. [Strong field equations](direct_fields.py) · [Full reconstruction](reconstruct.py)

At second order, for an input pair of degrees summing to $n$, a particular solution has polynomial $u,b,a,w$ of degrees at most $n-1,n,n,n-2$. The polynomials $u,a$ have a factor $d$. The powers descend in steps of two. All 115 ordered scalar and axial angular channels for degrees 1–3 pass the exact solve. The radial parity of a quadratic scalar source is opposite to that of a resonance in its allowed angular channel. The polynomial particular solution is horizon-regular and the independent normalizable coefficient vanishes. Under the signed continuation $k\mapsto-k$ at fixed exterior $\rho$, the seed coordinates transform as $(\sigma,\chi)\mapsto(-\sigma,-\chi)$ through this order. Thus $\Phi_s\pm N_s$ invert, the charging parameter $v$ goes to $1/v$, and the charged fields are even. The same argument applies to the polynomial part of the cubic solution with its prescribed radial parity. The signed continuation defines the odd part of a function calculated for positive $k$. Each member of the family obeys regularity at its physical outer horizon. [Quadratic output](quadratic_output.txt)

At cubic order add $\partial_\nu Y^G_\nu|_\ell,\ \partial_\nu Y^E_\nu|_\ell$ to the polynomial ansatz. In these derivatives replace $P_\ell$ by $P_\nu$ and hold $C_{\ell m}$ fixed. Differentiating the linear operator with respect to degree gives the extra column
$$
 (2\ell+1)(2u,0,-b,-2d w)
$$
for the respective unit mode. This turns the driven equations into finite rational linear algebra and determines the two log amplitudes. The derivatives of $P_\nu$ are regular at $t=1$. The independent solutions of the second kind violate outer-horizon regularity. In $k\ll\rho$ the degree derivatives have a growing logarithm. The calculation fixes its matching scale $R_*=1$ in charge units. The added homogeneous coefficient is minus the ordinary $t^\ell$ coefficient of the polynomial potential minus the log amplitude times $2H_{2\ell}-H_\ell-H_{\ell-m}-\log 2+\log(R_*/k)$, where $H_j$ denotes a harmonic number in this formula. This fixes the independent higher-order growing fields after subtraction of the forced far series. Changing $R_*$ adds a regular growing mode and leaves the odd response invariant.

The reconstruction gives solutions for all angular degrees through nine. At each $k>0$, $u,a=O(d)$, $\chi=O(\sqrt d)$, and the horizon electric potential is constant. The surface gravity keeps its RN value since $e^{2u-a}=1$ there. The monopolar clock and electric gauge are fixed in the seed. One can verify the charge and mass normalization using the three conserved target Killing fluxes. The longitudinal flux is $k\langle e^{2b-a}\cos^2\chi(1+d\dot u)\rangle$. The other two are the seed electric flux $k\langle d e^{2b-a-\sigma}(\sin\chi\cos\chi\,\dot\sigma+\dot\chi)\rangle$ and its image under $(\sigma,\chi)\mapsto(-\sigma,-\chi)$, up to sign. The sphere average is normalized to one. The three fluxes keep their background values $k,0,0$ through cubic order. This was checked for the 35 polarized seed triples. A rotational scalar contraction of three given harmonics has multiplicity at most one, and its common-axis value detects it for every allowed even-parity triple. The charging isometry therefore gives fixed physical charge $+1$. The potential reference for the mass flux is $\Phi_0(\infty)=0$. [Flux and overlap checks](extremal_axis_output.txt)

### Extracting the response at infinity

Let $L_G,L_E$ be the dimensionless coefficients of the regular degree derivatives for one output harmonic, including the dimensionless input amplitudes. On the real exterior the part of $\partial_\nu P_\nu(t)|_\ell$ opposite to its growing Laurent parity is $Q_\ell(t)$, the real Legendre function of the second kind. For example at $\ell=0$ the two real logarithms differ by $2\,\operatorname{arctanh}(1/t)$. Differentiating Bonnet's recursion propagates the identity to every integer degree. Since $Q_\ell(t)\sim[(2\ell+1)p_\ell]^{-1}t^{-\ell-1}$, the seed normalizable coefficients are $d_G=R_{\ell2}L_G,\ d_E=R_{\ell1}L_E$, with
$$
 R_{\ell m}=\frac{(-1)^m(\ell+m)!(\ell-m)!}
 {(\ell!)^2(2\ell+1)p_\ell^2}.
$$
The odd physical moments at cubic order are therefore exactly $k^\ell(Md_G+Qd_E,Qd_G+Md_E)$ for $\ell\ge2$. The mass-centred dipole gives $(0,k^3d_E/M)$. These expressions hold before expanding at small $k$. All cross terms from reconstructing $N,\Phi$ with lower-order fields are even. Changing a constant in the growing logarithm leaves $R_{\ell m}$ invariant.

Counting powers explains the cutoff in the tables. A slow quadrupole contributes $k$, a slow octupole and a balanced dipole each contribute $k^2$ in the dimensionless seed. An independent MP quadrupole or octupole costs two more powers relative to its slow counterpart. For odd output degrees, QQD and QQO first give $k^4$ in the seed. Multiplication by $k^3$ at degrees one and three, or $k^5$ at degree five, gives the two threshold powers.

For an independent computation, expand the reduced action through fourth order and subtract the endpoint derivative $(t e^{2b})'$. On four labelled linear modes the quartic form consists of the direct fourth-order term plus one half of the pairing of the quadratic Euler source with the second-order solution, summed with all label assignments. Angular gradient products in degree $j$ carry the factor $(J_1+J_2-J_j)/2$. The transverse shift gives the projected Poisson-bracket contraction. Integrate the resulting polynomial over $-1<t<1$. This is a Legendre orthogonality integral obtained by analytic continuation of the radial polynomials. At cubic order only the outer endpoint is required to be regular. The form with one unit test mode, divided by $4(2\ell+1)\langle Y_{\rm test}^2\rangle$, gives $d_E$ for an electric test and $-d_G$ for a gravitational test. Repeated input labels carry their factorial divisors in the $\epsilon^3$ coefficient. The normalization follows from the radial Wronskian or from the norm of $d^{m/2}P_\ell^{(m)}$ and the ratio $R_{\ell m}$. [Radial vertex](radial_kernel.py) · [Angular contractions](response.py) · [Recoupling](coefficients.py)


## Gauge, centre and the extremal overlap

The fields $N=\sqrt{-K^\mu K_\mu}$ and $\Phi$, at fixed normalization of the static Killing field $K$, are scalars. Their coefficients at a chosen coordinate radius require a radial identification. For example a cubic radial pullback with $\xi^\rho\sim c k^7\rho^{1-\ell}Y_\ell$, cut off near the horizon, adds $c k^7(M,Q)$ to the two *raw* coefficients while preserving the growing data. Taking a coordinate coefficient odd in $k$ alone would therefore be ambiguous.

Use the equality of the two signed solutions through second order to identify their lower-order fields first. Their first odd difference solves the **homogeneous linearized RN equations**. For $\ell\ge2$ decompose the polar part of this difference in the quotient metric as
$$
 (\delta\bar g_{AB}/D_\rho)^{\rm TF}=h_T D_{\langle A}D_{B\rangle}Y,\qquad
 \delta\bar g_{\rho A}^{\rm pol}=jD_A Y,\qquad D_\rho=\rho^2-k^2 .
$$
Under a pullback by $\xi^\rho=XY,\ \xi^A=Z D^A Y$, $h_T$ shifts by $2Z$ and $j$ shifts by $X+D_\rho Z'$, with a prime here denoting $\partial_\rho$. Consequently the asymptotic coefficients of
$$
 \delta N-N_0'(j-\tfrac12D_\rho h_T'),\qquad
 \delta\Phi-\Phi_0'(j-\tfrac12D_\rho h_T')
$$
are invariant. In the reconstruction gauge both correction terms vanish. A change of lower-order coordinates can be composed with the inverse identification before taking the difference. A common lower-order coordinate change acts on an odd signal only at fourth and higher tidal orders. These prescriptions also cover gauges that insert artificial odd terms at lower order.

For $\ell=1$ the invariant is $\delta\Phi-(\Phi_0'/N_0')\delta N$. At infinity its coefficient is $D_{\Phi,1}-(Q/M)D_{N,1}$. A displacement shifts the two dipoles in the ratio $Q/M$, and transforming to the mass centre sets $D_{N,1}=0$. This gives the factor $k/M$ times the dimensionful transverse seed dipole. It removes a spurious lower power from an uncentred electric dipole. The applied moments in the tables are defined about the unperturbed RN centre. A finite translation of an entire external system also translates its applied harmonics and must be referred back to that centre for comparison.

In the overlap $k\ll\rho\ll1$, $\log[(t+1)/2]$ has unit coefficient of $\log\rho$. At this first perturbative logarithm its coefficient is a linear solution, so the extremal transfer in the exterior solution can be applied directly. To display the calculation divide the dimensionless log coefficients of QQD and QQO by $k^4$ and take their limits $L_G^0,L_E^0$. In degree three the physical growing log has $G_{\log}=E_{\log}=L_G^0+L_E^0$. In degree five its slow component has $E_{\log}-G_{\log}=(L_E^0-L_G^0)/2$, since $(M-1)/k^2\to1/2$. The coefficient in $a_{\rm GNC}=\Phi/r$ is the first sum in degree three and $2(E_{\log}-G_{\log})/3$ in degree five. The independent strong equations give, with $H_j=\Pi_j(Q^2)$,
$$
\begin{aligned}
 \lambda_3&=\Pi_3\!\left[D(-20H_2/21+5H_4/7)+O(15H_2/28-55H_4/126)\right],\\
 \lambda_5&=\Pi_5\!\left[O(-57H_2/22+1235H_4/396)\right].
\end{aligned}
$$
All four equivariant maps, including the zero QQD contribution in degree five, were recovered without inserting these coefficients into the finite-temperature solve. The linear transfer uses the same round angular frame and ingoing normalization as the exterior solution. The radial quotient lapse has no log in these homogeneous logarithmic partners. In $F^2=-2|d\Phi|_{\bar g}^2$ only the radial cross term with $\Phi_0'(0)=1$ can then contribute at $r^4\log r$. Differentiating $r^5\log r$ gives $-20(\lambda_3+\lambda_5)$, as in Eqs. (S81) and (S86). [Extremal comparison](extremal_axis_output.txt) · [Extremal projection](../../non_axisymmetric/implementation_b/check_formula.py) · [Exterior transfer](../../exterior_sources/README.md)

The two seed response ratios at degree three are $R_{32}=8/105,\ R_{31}=-16/525$. They weight $L_G^0,L_E^0$ differently in $D_7$. In $E_9-N_9$ the same two terms have relative coefficients $-1/2,+1/2$. Eliminating the two seed amplitudes gives the boxed degree-three identity. In degree five $R_{52}/R_{51}=-7/4$; the actual QQO log satisfies $L_G^0+L_E^0=0$. Using its slow transfer gives $-16\lambda_5/2205$. The leading degree-three mode has equal lapse and electric tails. At extremality this is the decaying MP harmonic, $\delta h\propto\rho^{-4}$, giving $\delta a_{\rm GNC}\propto\rho^{-3}$ in the throat. Its exponent is $-c-1$ for $c=2$. Thus the weight-four input also excites a channel which is nonresonant at weight four. The boxed difference isolates the $c=4$ signal. Since $k=2\pi T+O(T^2)$ in charge units, the two thresholds correspond to seventh and ninth powers of the temperature at leading order.

## Test configurations

All entries below have a factor $\epsilon^3$. In the triangle let $T=(1-z^2)^{3/2}\cos3\phi=x(x^2-3y^2)$, $Q=qP_2(z)$, $O=oT$. In the half-turn example use $Q=q(x^2-y^2)/2,\ O=o\,xyz$. In either case denote the unit-amplitude octupole by $Y$. The degree-three coefficients multiply $Y$; the degree-five coefficients multiply $T(1-9z^2)$ or $xyz(1-3z^2)$, respectively. Both examples have zero dipole to every perturbative order by their discrete symmetries. “Slow” in this table denotes the specified $E=-G$ growing data. The gravity-only rows use $E_2=E_3=0$ with the same $Q,O$.

| Configuration | Degree-three $D_7$ | Degree-three $N_9$ | Degree-three $E_9$ | Degree-five $k^9$, both |
|---|---:|---:|---:|---:|
| Triangle, slow | $-18q^2o/49$ | $12o^3/245-599q^2o/1470$ | $12o^3/245-481q^2o/1470$ | $-76q^2o/24255$ |
| Triangle, gravity only | $-18q^2o/49$ | $12o^3/245-142q^2o/245$ | $12o^3/245-367q^2o/735$ | $-76q^2o/24255$ |
| Half-turn, slow | $-16q^2o/147$ | $-8o^3/2205-796q^2o/6615$ | $-8o^3/2205-92q^2o/945$ | $304q^2o/218295$ |
| Half-turn, gravity only (exterior Sec. 3) | $-16q^2o/147$ | $-8o^3/2205-352q^2o/2205$ | $-8o^3/2205-904q^2o/6615$ | $304q^2o/218295$ |

For the unit triangle the extremal coefficients are $\lambda_3=-T/14,\ \lambda_5=19T(1-9z^2)/44$. Their sum times $-20$ is precisely $T[10/7-(95/11)(1-9z^2)]$. For the half-turn they are $\lambda_3=q^2o\,xyz/63,\ \lambda_5=-19q^2o\,xyz(1-3z^2)/99$. Although these two $\lambda_3$ coefficients have opposite signs, the respective $k^7$ coefficients have the same sign for $q^2o>0$. [Example output](example_output.txt)

A separate dipolar test uses $Q=qP_2(z),\ D=h x,\ O=A=B=0$. It gives
$$
 D_{\Phi,1}^{\rm odd}=\epsilon^3 hq^2 x
 \left(-\frac{16}{21}k^7+\frac{8}{21}k^9\right)+O(\epsilon^3 k^{11}) .
$$
For tides about one common axis, there are only zonal harmonics in a suitably rotated frame. All 117 allowed seed vertices for the input degrees and output degrees 1 through 9 vanished exactly. Since the dimensionless vertices are independent of $k$, all the corresponding odd moments vanish at cubic order for every $k>0$, including independent axisymmetric MP amplitudes. This statement concerns the tidal orders computed here.

## Verification and reproduction

The quartic calculation and the differential-equation calculation share the background, angular conventions and quadratic fields. The latter substitutes the lower fields pointwise on the sphere, including the second-order shift, and obtains cubic secular coefficients by a separate polynomial solve. Its 87 polarized measurements span each angular tensor in the table and include two extra configurations for each fit. In five representative configurations the full solution was also reconstructed in every harmonic through degree nine. Substitution checked both potentials, the lapse and angular metric equations, axial momentum and all three conserved fluxes. The configurations include the two requested discrete symmetries, common-axis data, a crossed balanced dipole, and independent nonaligned inputs in both towers. [Coefficient verification](direct_coefficients_output.txt) · [Reconstruction verification](reconstruction_output.txt) · [Exact profiles at $k=9/40$](solution_examples.json)

The high-precision check solved the cubic equations at eight positive $k=2s/(1-s^2)$, $s=2^{-j}$, $j=4,\ldots,11$. It extracted the antisymmetric real large-radius tail using 100-decimal arithmetic, 11 pairs of signed radii $32(3/2)^i$, and extrapolation in $1/t^2$. The recurrence for the differentiated regular solution avoids using the analytic tail/log ratio in this extraction. Fits of $D/k^7$ or $D/k^9$ in $k^2$ recovered every tested leading coefficient to absolute error below $2\times10^{-32}$, and the degree-one and degree-three subleading coefficients to below $2\times10^{-26}$. These numerical fits test the triangle, the original gravity-only half-turn and the crossed dipole. [Numerical results](numerical_output.txt)

A symbolic check verifies the exact charging map, target metric, 17 radial mode equations through degree nine, and all 17 tail/log ratios by Laurent expansion. It independently integrates the two triangle projections. A separate off-shell coordinate-Ricci calculation with nonzero axial shear checked the lapse, angular trace and both momentum equations against the radial action and gave four zero residuals. The background checks assume real $t>1,\ k>0,\ 0<v<1,\ |\chi|<\pi/2$ and the positive exterior square root. The interval integral uses polynomial continuation, and the parity extraction uses the real branch of the exterior logarithm. [Symbolic verification](wolfram_output.txt)

The JSON profiles specify $u,b,a,w$ and the shift stream. Each cubic harmonic is the sum of its displayed polynomial, its regular degree derivatives, and the matching-scale homogeneous modes. These give $N,\Phi$ and the complete metric by the inverse Fermi and charging formulas above. The profiles use the quotient gauge. Apply the dipole subtraction in the gauge section to read the moment at the physical mass centre.

The calculation fixes the odd buffer response at order $\epsilon^3$. The even far-zone multipole split, global matter completion, and higher orders in tidal amplitude are separate observables or calculations.

## Commands and expected outputs

`coefficients.py` produces `angular_coefficients.json` for the independent coefficient and axis checks. `wolfram_output.txt` records the returned expressions from both symbolic files.

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B coefficients.py` | exact N and electric coefficients through k^9. `angular_coefficients.json` | 1.4 |
| `python -B direct_fields.py` | triangle strong equations at k=9/40, degrees 3 and 5. | 1.1 |
| `python -B extremal_axis.py` | extremal projections and 117 zonal vertices. `extremal_axis_output.txt` | 5.5 |
| `wolframscript -file geometry_check.wl` | four coordinate Ricci residuals and nonzero shear. `wolfram_output.txt` | 4.5 |
| `python -B numerical_check.py` | eight values of k at 100-digit precision. `numerical_output.txt` | 5.3 |
| `python -B radial_kernel.py` | 115 second-order angular channels. `quadratic_output.txt` | 0.7 |
| `python -B reconstruct.py` | reconstruction of the triangle, half-turn and dipole examples. `solution_examples.json`, `reconstruction_output.txt` | 12.3 |
| `python -B response.py` | triangle and half-turn moments. `example_output.txt` | 2.1 |
| `python -B verify_coefficients.py` | 87 exact polarized projections. `direct_coefficients_output.txt` | 7.3 |
| `wolframscript -file wolfram_checks.wl` | 17 radial modes, 17 tail/log ratios and two triangle projections. `wolfram_output.txt` | 8.1 |

Times are wall seconds. The [smoke-test record](../../SMOKE_TESTS.md) lists the individual comparisons.
