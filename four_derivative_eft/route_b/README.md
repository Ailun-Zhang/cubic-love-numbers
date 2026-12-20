# Static polar spectrum and linear logarithm, route B

Section S10 and the “Four derivatives” row of Table S2 use the zero first-order shifts of both towers and the conversion of a second-tower tide into the first tower of the same degree. In the notation below $a=c_1$, $d=c_2$ and $b=c_3$. The calculation uses the throat action, the nonlinear-electrodynamics field equations and a direct Riemann-tensor check. Results beyond the order or operator basis of the Letter are identified below.

## Conventions and field redefinitions

The signature is $(-+++)$, the sphere has positive curvature, $R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots$, $R_{bd}=R^a{}_{bad}$, and $\tilde F^{\mu\nu}=\tfrac12\epsilon^{\mu\nu\rho\sigma}F_{\rho\sigma}$. For $X=F^2$, the action is
$$
S=\frac{1}{16\pi G}\int d^4x\sqrt{-g}\,[R-2\Lambda-X+a_1 X^2+a_2(F\cdot\tilde F)^2+a_3 WFF+c_6 X^3].
$$
Here $G=1$, $[a_i]=$ length squared, $[c_6]=$ length to the fourth power and $\hat a=a/r_+^2$. Extremal RN has $M=Q=r_+$, $A_t=N=(R-r_+)/R$ and $X=-2r_+^2/R^4$. This is the parity-even on-shell basis after the field redefinitions and Gauss–Bonnet reduction.

For Riemann-basis coefficients $(a,b,d)$ of $X^2,(F\cdot\tilde F)^2,RFF$, the Weyl-basis coefficients are $a_1=a+d$, $a_2=b+d$, $a_3=d$. Conversely $a=a_1-a_3$, $b=a_2-a_3$, $d=a_3$. The on-shell identity is $RFF\simeq WFF+X^2+(F\cdot\tilde F)^2$. A direct calculation with the Riemann operator and its corrected background gives the contribution $-(24/35)\,31d$ to $\kappa_2$ in horizon units.

For coefficients $b_1,\ldots,b_8$ multiplying $R^2,R_{\mu\nu}^2,\mathrm{Riem}^2,RX,R^{\mu\nu}F_{\mu\rho}F_\nu{}^\rho,RFF,X^2,(F\cdot\tilde F)^2$, respectively, the reduction gives $a_1=b_7+b_2+4b_3+b_5/2+b_6$, $a_2=b_8+b_2+4b_3+b_5/2+b_6$, $a_3=b_6$. The proposed correspondence $a_1=2(d_0+d_6)$, $a_2=2d_9$, $a_3=4d_6$ with the invariant conventions of arXiv:2303.07358 and 2403.00051 remains normalization-dependent.

The Gaussian-null coordinate $r$ is affine with $g_{vr}=1$ and $A_v=ra$. The time has unit norm at infinity. With $r_+=1$ and the angular conventions of Sec. S6, $F^2=-2-8\mathcal Qr-12\mathcal Or^2+\cdots$ for the indicated linear harmonics. In areal radius $\rho=R-r_+$ and Regge–Wheeler gauge, $g_{tt}=\bar g_{tt}(1+H_0P_\ell)$, $g_{\rho\rho}=\bar g_{\rho\rho}(1+H_2P_\ell)$, $g_{AB}=\bar g_{AB}(1+KP_\ell)$ and $A_t=\bar A_t(1+a_fP_\ell)$. At the first resonance the log multiplies $(H_0,H_2,K,a_f)\propto(2,-2,-2,1)$, with $w/a_f^{(0)}=\ell\kappa_\ell/(\ell+2)$. On RN $\rho=r$, and their order-$a$ difference affects $\kappa_\ell$ at order $a^2$.

## Throat spectrum

Both roots $c=\ell\mp1$ have zero first-order shifts in the four-derivative couplings. The $a_2$ term vanishes on electric fields. For $a_1$, a second variation of the action and the nonlinear-electrodynamics equations give the same characteristic roots to 30 digits. At $a_1=10^{-3}$ the lower $\ell=2$ root is $\gamma=1.00000626\ldots$. In the electric sector $a_1X^2\simeq(a_1/2)C^2$. The throat is conformally flat and the linearized Bach tensor annihilates both mode vectors, $M_1u_0=0$. Their exponents coincide with the decaying exponents of static biharmonic functions. The action calculation also gives zero shift for $WFF$. A structural explanation for that cancellation remains open. The factor $D-4$ occurs in Eq. (17) of arXiv:2303.07358 and Eq. (30) of arXiv:2503.19646. The $Z\to1$ results for $\delta\gamma^{(7,8)}$ in Sec. 5.1 of arXiv:2403.00051 concern the axial sector.

For $L=\ell(\ell+1)$ and $\sigma=1-2\Lambda r_+^2$, the RN–(A)dS result is $\gamma(\gamma+1)=[L+\sigma\pm\sqrt{\sigma^2+2L(1+\sigma)}]/\sigma$, as in Eq. (3.15a) of arXiv:2210.02473. The corresponding first-order shifts are
$$
\delta^-_\ell=\frac{4(\ell-1)\ell(\ell+1)}{4\ell^2-1}\Lambda r_+^2,\qquad
\delta^+_\ell=\frac{4\ell(\ell+1)(\ell+2)}{(2\ell+1)(2\ell+3)}\Lambda r_+^2.
$$
In $R-\mathcal H(s)$, $s=F^2$, the background and linear spectrum depend only on $\mathcal H,\mathcal H',\mathcal H''$ at the horizon. The effective constant is $\Lambda_{\rm eff}=\tfrac12[\mathcal H-s\mathcal H'+\tfrac12s^2\mathcal H'']$. For $y=\gamma(\gamma+1)$, $u=e^2/v_1$, $\lambda_1=\Lambda v_1$ and $\tilde\sigma=v_1/v_2=3+4\lambda_1-2u$, the exact characteristic polynomial is
$$
(6+6\lambda_1-5u)(y^2-2y)-2L\tilde\sigma(4+4\lambda_1-3u)y
+\tilde\sigma^2(2+2\lambda_1-u)(L^2-2L)=0.
$$
At first order only $\Lambda_{\rm eff}$ enters. The sextic term gives $\Lambda_{\rm eff}=4c_6/r_+^6$. The additional second-order terms for $a_1$ alone are
$$
\delta^-_\ell=-8\hat a_1^2\frac{(\ell-1)\ell(\ell+1)(\ell-4)}{4\ell^2-1},\qquad
\delta^+_\ell=8\hat a_1^2\frac{\ell(\ell+1)(\ell+2)(\ell+5)}{(2\ell+1)(2\ell+3)}.
$$
At $\ell=2$ these are $6.4\hat a_1^2$ and $38.4\hat a_1^2$. The complete six-derivative result, including the other six-derivative operators and $a_1a_3,a_3^2$, remains open.

## Linear logarithm and detuning

At fixed spherical RN datum $S$, $\kappa_\ell$ is the ratio of the $r^{\ell+1}\log r$ and $r^{\ell-1}$ coefficients of the linear invariant. The two-derivative relative log coefficient is zero. For the corrected RN exterior the result is
$$
\kappa_\ell=-\frac{6(\ell+2)[4(L-1)a_1+(2L-1)a_3]}{(2\ell+1)(2\ell+3)r_+^2}
=-\frac{6(\ell+2)[4(L-1)a+(6L-5)d]}{(2\ell+1)(2\ell+3)r_+^2}.
$$
Specifically $\kappa_2r_+^2=-(24/35)(20a_1+11a_3)=-(24/35)(20a+31d)$ and $\kappa_3r_+^2=-(10/21)(44a_1+23a_3)=-(10/21)(44a+67d)$. The invariant coefficients are $-8\kappa_2\mathcal Q$ and $-12\kappa_3\mathcal O$, and those of $a$ are $(\kappa_2/2)\mathcal Q$ and $(3\kappa_3/5)\mathcal O$. The latter invariant octupole adds to $-20(\lambda_3+\lambda_5)$. These are the common-axis couplings $S^2\mathcal Q$ and $S^2\mathcal O$ across the exponent difference 2. In the proposed invariant convention $\kappa_2=-(96/35)(10d_0+21d_6)/r_+^2$.

The general formula interpolates $\ell=2,3,4$. At $\ell=5$ the route-B calculation records $-4872/143$ for $a_1$ and $-2478/143$ for $a_3$. Sec. S10 reports the $a_1$ check at $\ell=5$. The field-equation file evaluates the $a_1$ part for $\ell=2,\ldots,5$. The action file is distributed at $\ell=2$. The $\ell\ge3$ Weyl term has one route-B derivation with the on-shell identity. An analytic derivation for arbitrary $\ell$ and general nonlinear $O(\hat a\epsilon^2),O(\hat a\epsilon^3)$ coefficients remains open. Route A also gives the nonlinear pure-$a$ level-three terms.

For $\sigma=2\delta_{\mathcal Q}+\delta_{\mathcal O,\mathcal D}$ and $\Delta=\sigma-\delta_{\rm out}$ the detuned profile is $\lambda(r^{4+\sigma}-r^{4+\delta_{\rm out}})/\Delta$. The three mismatches in Sec. S10 are $(1264/1155,32/15,104/105)\Lambda_{\rm eff}r_+^2$ for $QQO\to5$, $QQO\to3$ and $QQD\to3$. The distinct powers resolve at $r\lesssim e^{-1/|\Delta|}$. The estimate of the classical throat cutoff is $r\sim1/S_0$, $\ln S_0\lesssim200$.

## Scales, regularity and limitations

For $G=1/M_P^2$ the Euler–Heisenberg estimate uses $a=a_1=\alpha^2M_P^2/(90\pi m_e^4)$, $b=(7/4)a$, $d\approx0$, $c_6=-\alpha^3M_P^4/(315\pi m_e^8)$. With $\xi=E_h/E_c=r_S/r_+$, $r_S=\sqrt\alpha M_P/m_e^2=7.9\times10^8$ m ($M\approx5\times10^5M_\odot$), the weak-field condition is $\xi\ll1$. The estimate notes Schwinger discharge for $\xi\gtrsim10^{-2}$. It gives $\hat a_1=(\alpha/90\pi)\xi^2=2.6\times10^{-5}\xi^2<3\times10^{-5}$, $c_6/r_+^4=-(\alpha/315\pi)\xi^4$, $\Lambda_{\rm eff}r_+^2=-2.9\times10^{-5}\xi^4$. Further values are
$$
\kappa_2=-3.5\times10^{-4}\xi^2,\quad \kappa_3=-5.4\times10^{-4}\xi^2,\quad
(\delta_{\mathcal Q},\delta_{\mathcal O},\delta_{\mathcal D})
=(-4.7,-8.1,-4.7)\times10^{-5}\xi^4,\qquad |\Delta|\le6.3\times10^{-5}\xi^4.
$$
For a generic scale $\kappa\sim\hat a\sim(\ell_{\rm UV}/r_+)^2$ and $\delta\sim(\ell_{\rm UV}/r_+)^4$. For a light charged particle with $z=qM_P/m\gg1$, pure $F^{2n}$ terms are enhanced by $z^2$ over curvature–Maxwell terms.

The coefficient of $\log r$ in the invariant contains $-8\delta_{\mathcal Q}\mathcal Qr-8\kappa_2\mathcal Qr^3-12\kappa_3\mathcal Or^4-20(\lambda_3+\lambda_5)r^4$. For the coefficient comparison the crossover is $2|\kappa_2\mathcal Q|/(5|\lambda_3+\lambda_5|)$. In the $a_1$-dominated estimate it is $5.5\hat a_1/(c\,\epsilon_{\mathcal Q}\epsilon_{\mathcal O})$, with $c=|\lambda_3+\lambda_5|/(\epsilon_{\mathcal Q}^2\epsilon_{\mathcal O})\approx0.1$–$0.4$. The estimated scales are $30a/(r_+^2\epsilon^2)$ for comparable amplitudes and $10^{-3}\xi^2/(\epsilon_{\mathcal Q}\epsilon_{\mathcal O})$ in QED. Classical dominance in the throat requires $\epsilon_{\mathcal Q}\epsilon_{\mathcal O}\gtrsim10^2\hat a$, or $\epsilon^2\gg10^2\hat a$ for parametric dominance. The degree-five coefficient is $-20\lambda_5[1+O(\hat a)]$, and the degree-three term includes $-20\lambda_3-12\kappa_3\mathcal O$. A nonzero exponent shift dominates below $[2|\delta_{\mathcal Q}|/(5c\epsilon_{\mathcal Q}\epsilon_{\mathcal O})]^{1/3}$. For independent coefficients the quadrupole conversion scales with $|20c_1+31c_2|$ in Eq. (S141). Equation (S143) compares fourth derivatives instead of the invariant itself.

The classical invariant is $C^3$. At first four-derivative order it is generically $C^2$, with $\partial_r^3 F^2\supset-48\kappa_2\mathcal Q\log r$. Per unit $\mathcal Q(D_AD_BY_2)^{\rm TF}$ the parallelly propagated shear has terms $-(16/15)\Lambda_{\rm eff}r_+^2/r+\kappa_2r\log r$. The classical shear is $-6T_{AB}r^2\log r$. The $1/r$ singularity first arises at six-derivative order and its QED coefficient is $3.1\times10^{-5}\xi^4\epsilon_{\mathcal Q}$.

Under $(v,r)\mapsto(v/s,sr)$ a component with $p$ lower $r$ and $q$ lower $v$ indices has weight $r^{q-p}$. The relative logs begin at $r^4\log r$ classically and at $r^3\log r$ with the first EFT insertion. The classical log powers in $\gamma_{AB},F_{rA},R_{rArB},g_{vA},g_{vv}$ are $4,3,2,5,6$. On the classical solution all action scalars are finite and the strongest source component in the corrected equations has $r^2\log r$. At weight $-4$ the divergent components include $-12T_{AB}\log r$ in $\nabla_r^2R_{rArB}$, $24W_A\log r$ in $\nabla_r^3 F_{rA}$ and $-480(\lambda_3+\lambda_5)\log r$ in $\nabla_r^4 F^2$. For a structured probe $(D_\tau^2 E)^2$ is integrable and $(D_\tau^3 E)^2$ is the first nonintegrable power in this sequence. The estimate predicts power-law nonadiabatic excitation. The scalar logarithms survive local field redefinitions.

In the $0+1$ dimensional description, $\Delta_i=c_i+1$ equals $\ell$ or $\ell+2$, $\mu\propto r$, and the resonant terms satisfy $\Delta_k-1=\sum_i(\Delta_i-1)$. The degree-three and degree-five flows at dimension five contain the cubic $\lambda_\ell(g_2^{\mathcal Q},g_2^{\mathcal Q},g_3^{\mathcal O,\mathcal D})$, the degree-three linear mixing $\tilde\kappa_3S^2g_3^{\mathcal O}$ and $\delta_5g_5$. At dimension four the quadrupole flow is $\mu\partial_\mu g_4^{(\ell=2)}=\tilde\kappa_2S^2g_2^{\mathcal Q}$. The $2+2+3\to5$ coupling and the homogeneous datum $B$ leave the invariant scale $r_\star=r_0 e^{-B/\lambda}$ fixed by exterior matching. Higher-order exponent shifts resum secular $\hat a^2\log r$ terms. Protection by short $\mathcal N=2$ multiplets is a conjecture.

Further open comparisons concern the $d_i$ conventions, parity-odd induced axial fields at $O(a\epsilon)$, and the $\gamma=1$ limit of Eq. (75) of arXiv:2403.00051. The quoted limiting numbers are $336/5,-2048/5,-416/5$, with a spherical $\rho\log\rho$ profile and tidal coefficient proportional to $1-Z^2$. The interpretation of parallelly propagated curvature in arXiv:2403.00051 and 2408.05549 also depends on the observable used to diagnose the validity of the effective theory. The Schwarzian regime $T\lesssim1/(S_0r_+)$ and massless-loop nonlocalities of relative order $\ell_P^2/r_+^2$ lie outside the calculation.

## Commands and expected outputs

Each file returns a symbolic expression. In an interactive kernel, `Get["filename.wl"]` displays it. The returned ratios, roots and polynomial are the comparison values for this route.

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `wolframscript -file eft_linear_log_action.wl` | quadrupole action ratio -24(20 A1 + 11 A3)/35. | 26.7 |
| `wolframscript -file eft_linear_log_nled_eom.wl` | NLED ratios for degrees 2–5, including -4872 A1/143. | 14.3 |
| `wolframscript -file eft_nled_exact_polynomial.wl` | five zero equation residuals and the exact indicial polynomial. | 4.9 |
| `wolframscript -file eft_riemFF_check.wl` | direct Riemann coupling gives -744 d/35. | 17.6 |
| `wolframscript -file eft_throat_first_order.wl` | first-order shifts, cosmological and sextic checks. | 46.7 |

Times are wall seconds. The [smoke-test record](../../SMOKE_TESTS.md) lists the individual comparisons.
