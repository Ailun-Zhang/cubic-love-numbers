# Static exterior tides and the extremal Reissner–Nordström horizon

The [Weyl exterior checks](weyl_exterior_checks.wl) test the radial equations, transfer factors and regularity estimates. The [root driver](../verify.wl) runs them together with the near-horizon calculations.

Section S9 and the “Exterior” row of Table S2 use the transfer of the applied moments, the cubic exterior solution and the supporting shell. Equations (S125)–(S134) connect the exterior data to the horizon and its differentiability. The scripts check the field equations, independent gauges and explicit examples. The existence argument uses estimates in weighted spaces.

In four-dimensional electrostatic Einstein–Maxwell theory, the level-four obstruction **is realized by actual small exterior solutions**. On a finite electrovacuum buffer one may prescribe two tidal moments for each harmonic of degree at least two, and one balanced dipolar moment. The resulting map onto the leading horizon quadrupole, dipole and octupole is a submersion at RN. Its cubic logarithmic coefficient is nonzero on an open dense set of these data. A family with three discrete rotation symmetries has exactly zero force vector and a nonzero coefficient. The buffer can be completed to an asymptotically flat exterior with smooth, compactly supported, individually chosen material stress and current satisfying the dominant energy condition on the stress. No equation of state for that matter is prescribed.

Throughout, the central horizon has area $4\pi$ and charge $+1$, $A_t$ vanishes there, and the background Killing time has unit norm at infinity. The growing moments refer to the applied field in an electrovacuum buffer about the hole. The total ADM mass and the multipoles measured outside all sources are different observables. All formulas use the sign $A_t=N_0$ on RN and a future ingoing chart with $g_{vr}=+1$.

## 1. Reduction and the regular linear exterior

Write the metric and the potential as
$$
 ds_4^2=-N^2dt^2+N^{-2}\bar g,\qquad A=\Phi\,dt,\qquad
 h=\frac{2}{N+\Phi},\qquad b=\frac{\Phi-N}{2}.
$$
Thus $N=h^{-1}-b,\ \Phi=h^{-1}+b$. On the full extremal RN exterior, $s=R_{\rm areal}-1$, $\bar g=ds^2+s^2\Omega$, $h_0=1+1/s,\ b_0=0,\ N_0=\Phi_0=s/(1+s)$, with $\Omega$ the unit round metric. On $s>0$ the reduced equations are
$$
 \bar\Delta b=-\frac{2h}{1-hb}|db|^2,\qquad
 \bar\Delta h=-\frac{2b}{1-hb}|dh|^2,\qquad
 \bar R_{ij}=S_{ij}:=\frac{4(h_i b_j+b_i h_j)}{(1-hb)^2}.                 \tag{1}
$$
Indeed the $tt$ Einstein equation and electric Maxwell equation give $\bar\Delta\log N=N^{-2}|d\Phi|^2$ and $\bar\Delta\Phi=2\,d\log N\cdot d\Phi$. The spatial Einstein equation gives $\bar R_{ij}=2N^{-2}(N_iN_j-\Phi_i\Phi_j)$. Substitution in both directions gives (1), with contractions taken in $\bar g$. In particular $\delta b$ is flat harmonic in any spatial gauge. The other potential is sourced, and its equation includes the variation of the quotient metric. Holding that metric flat would lose an Einstein equation.

Use the geodesic radius of $\bar g$ from the vertex representing the horizon, so $\bar g=ds^2+s^2 y_{AB}dx^A dx^B$, $y(0)=\Omega$. Let $Y$ be any real degree-$\ell$ harmonic. For $\ell\ge2$,
$$
 \begin{split}
 \delta b&=B s^\ell Y,\qquad
 \delta y_{AB}=kY\Omega_{AB},\quad k=\frac{8B}{\ell-1}s^{\ell-1},\\
 \delta h&=H Y,\qquad H=A_\ell s^\ell-\frac{3B}{2\ell-1}s^{\ell-2},\\
 \delta N&=fY=(-N_0^2 H-Bs^\ell)Y,\qquad
 \delta\Phi=pY=(-N_0^2 H+Bs^\ell)Y .                                      \tag{2}
 \end{split}
$$
For example $\delta\bar R_{ss}=-(k''+2k'/s)Y=-8\ell B s^{\ell-3}Y$, $\delta\bar R_{sA}=-k'D_A Y/2=-4B s^{\ell-2}D_A Y$. The angular Ricci equation is $(\ell(\ell+1)-2)k-4sk'-s^2k''=0$. Finally $\delta\bar\Delta h_0=-k'Y/s^2$, so $\Delta_0\delta h=6B s^{\ell-4}Y$. This explains the factor $-3/(2\ell-1)$ in (2). In three dimensions, a difference of solutions with the same $\delta b$ has a linearized Ricci-flat quotient metric, hence a linearized flat metric. Fixing polar gauge and the round vertex removes that freedom. The remaining $\delta h$ is harmonic. The negative radial powers of homogeneous solid harmonics violate the centred round-horizon conditions. A displacement of the Coulomb pole changes the choice of centre.

For $\ell=1$, a nonzero $B$ would give $k=8B\log s+\cdots$ in the trace equation and destroy the round vertex. Independently, aligning the putative dipole with the Weyl axis gives $\delta\kappa=\mathrm{const}-4B\cos\theta$, and elementary flatness at both poles requires $B=0$. The regular solution is (2) with $k=B=0,\ H=A_1s$. At $\ell=0$, a constant in $h_0=C+1/s$ represents the relative clock or environmental redshift. A change in the Coulomb residue changes the horizon radius. Fixed radius, clock and electrostatic gauge leave no pair of growing monopolar tides.

### Gaussian-null fields and transfer

At first order $s=r$ in this polar gauge. Put $n=r/(1+r),\ R=1+r$. In the coordinate substitution $t=v-\int n^{-2}dr+\tau(r)Y,\ x^A_{\rm static}=x^A+Z(r)D^A Y$, define
$$
 \tau'=2f/n^3,\qquad Z'=-\tau/R^2,\qquad \tau(0)=Z(0)=0 .
$$
These conditions give $g_{rr}=g_{rA}=0,\ g_{vr}=1$, fix the round angular labels, and impose the cut of SM Sec. S6 $[r^2]g_{vA}=0$. The apparent singularity in $\tau'$ cancels, including for the slow quadrupole. The full linear Gaussian-null fields are
$$
 \begin{split}
 \delta g_{vv}&=-2nfY,\quad \delta g_{vA}=-n^2\tau D_A Y,\\
 \delta g_{AB}&=R^2\big[(k-2f/n)\Omega_{AB}Y+2Z D_A D_B Y\big],\\
 \delta F_{rv}&=p'Y,\quad \delta F_{Av}=pD_A Y,\quad
 \delta F_{rA}=(n'\tau+p/n^2)D_A Y,\quad \delta F_{AB}=0,\\
 \delta a&=\frac{pY}{r}
 =r^{\ell-1}\left[B\left(1+\frac{3}{(2\ell-1)(1+r)^2}\right)
              -\frac{A_\ell r^2}{(1+r)^2}\right]Y .                           \tag{3}
 \end{split}
$$
Integrating $F_{rA}$ from zero recovers $A_A$ in the radial Maxwell gauge of SM Sec. S6. These exact profiles also give all near-horizon Taylor coefficients. In particular the three successive coefficients of $\delta a/Y$ starting at $r^{\ell-1}$ are $2(\ell+1)B/(2\ell-1),\ -6B/(2\ell-1),\ 9B/(2\ell-1)-A_\ell$.

Define $G_\ell,E_\ell$ for this $Y$ as the leading $s^\ell$ coefficients of $\delta N,\delta\Phi$. Thus $\delta g_{tt}\sim-2G_\ell s^\ell Y$. Arbitrary harmonic functions of degree $\ell$ can replace the single coefficients times $Y$. Taking the large-radius limit of (2) gives
$$
 B=(E_\ell-G_\ell)/2,\qquad A_\ell=-(E_\ell+G_\ell)/2 .
$$
The slow amplitude and the **raw** fast coefficient in the convention of SM Sec. S6 are
$$
 a_{\ell-1,\ell}=\frac{\ell+1}{2\ell-1}(E_\ell-G_\ell),\qquad
 a_{\ell+1,\ell}=\frac{E_\ell+G_\ell}{2}
                  +\frac{9(E_\ell-G_\ell)}{2(2\ell-1)} .                     \tag{4}
$$
If the entire slow profile (3) is subtracted, the independent fast amplitude is $(E_\ell+G_\ell)/2$. The determinant of (4), with columns $G,E$, is $-(\ell+1)/(2\ell-1)$. It is nonzero for $\ell=2,3$ and every higher $\ell$. At $\ell=1$ the admissible map is one-to-one on the balanced line $E_1=G_1$, of rank one per $m$. Including all $m$, the first variations of the three inputs to the obstruction are
$$
 \boxed{\ \mathcal Q_1=E_2-G_2,\qquad
         \mathcal D_1=E_1=G_1,\qquad
         \mathcal O_1=\tfrac45(E_3-G_3).\ }                                  \tag{5}
$$
Subscript 1 here denotes the coefficient of the common perturbation parameter. A regular MP harmonic has $E=G$ in these conventions. Growing solid harmonics are exact linear solutions at all finite radii. Their interpretation as *small* fields requires the usual overlap $1\ll s$ with the perturbation still small, or a fixed finite outer boundary followed by the small-amplitude limit.

## 2. Existence on an electrovacuum tidal buffer

Here is a small-data boundary problem that realizes the map. It also specifies precisely which low multipoles are allowed to adjust. Choose any fixed $0<L<\infty$, as large as desired, and prescribe
$$
 (h-h_0)|_{s=L}=H_L,\qquad \Pi_{\ge2}b|_{s=L}=B_L .                          \tag{6}
$$
A sufficiently small neighborhood of zero in these data gives an actual static electrovacuum on $0<s\le L$. The round vertex metric, the unit Coulomb residue and the common angular frame are fixed. Smallness can depend on $L$. To apply specified linear moments, take the traces of (2) in (6). The solution supplies the constant and linear parts of $b(L)$. A preselected matter model can impose further relations on these traces.

**Radial reconstruction of the metric.** Put $D=s\partial_s,\ K=\tfrac12 y^{-1}Dy$, so the ordinary shape operator of a sphere is $s^{-1}(I+K)$. Write $S_s=s^2S_{ss},\ S_a{}^A{}_B=y^{AC}S_{CB}$, and $M=S_a+\tfrac12(S_s-\operatorname{tr}S_a)I$. In three dimensions $R_{sAsB}=R_{AB}+\bar g_{AB}(R_{ss}-\bar R/2)$. The radial curvature and metric equations are therefore
$$
 (D+1)K=-K^2-M,\qquad Dy=2yK,\qquad y(0)=\Omega .                            \tag{7}
$$
The constraints follow. Let $P_{ij}=(\bar R_{ij}-S_{ij})-\tfrac12\bar g_{ij}(\bar R-\operatorname{tr}S)$. Equation (7) sets $P_{AB}-\bar g_{AB}\operatorname{tr}_{\bar g_{S}}P_{AB}=0$, hence $P_{AB}=0$. Call the left-minus-right scalar residuals in (1) $e_b,e_h$. Direct differentiation gives $\bar\nabla^i(S_{ij}-\bar g_{ij}\operatorname{tr}S/2)=4(b_j e_h+h_j e_b)/(1-hb)^2$, which vanishes. For $d=\sqrt{\det(s^2y)}$, the contracted Bianchi identity reduces to
$$
 \partial_s(dP_{sA})=0,\qquad
 \partial_s(dP_{ss})+\partial_A(d\,\bar g^{AB}P_{sB})=0 .                    \tag{8}
$$
The bounds below give $P_{sA}=O(s^{-1+\delta})$, $P_{ss}=O(s^{-2+\delta})$. Multiplication by $d=O(s^2)$ sets both constants of integration to zero. Thus the solution satisfies the full Einstein–Maxwell equations.

**Bounded inverses and small solutions.** Fix $0<\delta<1$, $0<\alpha<1$, and a sufficiently large finite integer $k$. One may use $\delta=3/4,\ k=24$ and smooth boundary data for the differentiability statements below. Denote by $C^{k,\alpha}_w$ the space with the usual outer-boundary norm and uniformly bounded $t^{-w}\|u(t\,\cdot)\|_{C^{k,\alpha}}$ on dyadic annuli. Use round-sphere frames for $y,K$ and the radial derivative $D$ together with angular derivatives in these norms. Use
$$
 b\in C^{k+2,\alpha}_{1+\delta},\quad
 h=h_0+u,\quad u\in C^{k+2,\alpha}_{-1+\delta},\quad
 y-\Omega,\ K\in C^{k+1,\alpha}_{\delta}.
$$
In (7), $M$ is in the last space and depends on at most one derivative of the potentials. The right inverses of $D$ and $D+1$ on positive weight are $\int_0^s f(t)dt/t$ and $s^{-1}\int_0^s f(t)dt$. Both preserve the indicated Hölder regularity, with bounds $1/\delta$ and $1/(1+\delta)$ on the weighted supremum norm. At $b=0$, the derivative of $M$ with respect to $y$ vanishes. The integral form of (7) has invertible triangular derivative in $K,y-\Omega$, so the implicit function theorem gives them as analytic functions of $u,b$. Equivalently one can evolve the symmetric pair $y,\tfrac12Dy$, which preserves symmetry of the metric. For small data $y>0,\ h>0,\ 1-hb>0$. Equation (7) loses at most one angular derivative of the potentials. The scalar equations differentiate $y$ at most once, within the two derivatives allowed by the Laplacian.

Insert this solution in the first two equations of (1) with traces (6). The residual map into the two spaces of weights $1+\delta-2,-1+\delta-2$ and the two trace spaces is analytic. Its linearization is triangular in $b,u$. The first diagonal block is the flat Laplacian with projected trace $\Pi_{\ge2}$ and weight $1+\delta$. The second is the flat Laplacian with full Dirichlet trace and weight $-1+\delta$. At $b=0$ changing $u$ alone leaves the metric fixed, which gives the second block. The inverse in each case can be constructed with the scalar Green function.

* At weight $\gamma=-1+\delta\in(-1,0)$, a source of size $O(s^{\gamma-2})$ is locally integrable. The ordinary Dirichlet Green integral is $O(s^\gamma)$ by splitting at $2s$ or by the barrier $s^\gamma$. A homogeneous solution in this space has a removable harmonic singularity because the weight excludes the $1/s$ term. The boundary fixes its regular part.
* At weight $\beta=1+\delta\in(1,2)$, first use the Dirichlet Green solution with the given high trace and zero low trace. It has a finite value and first derivative at the vertex. Subtract its constant and linear Taylor polynomial there. Splitting the Newton integral at $2s$ and using the kernel's second-order Taylor remainder on the far region against $O(t^{\beta-2})$ gives $O(s^\beta)$. The subtracted polynomial changes precisely the free outer traces of degrees zero and one. A regular homogeneous harmonic with zero high trace and value and gradient zero at the vertex vanishes.
* Interior Schauder estimates on scaled annuli and the ordinary boundary estimates give the corresponding $C^{k+2,\alpha}_w$ bounds. Any fixed sphere has a bounded projection onto its four low scalar harmonics.

The Banach implicit function theorem now yields existence, local uniqueness in this gauge and weight class, and analytic small-parameter dependence. This argument works around $h_0=C+1/s,\ b=0$ whenever $h_0>0$ on the chosen ball. This constructs solutions at fixed nonzero amplitude.

### Asymptotic control and the horizon chart

The weighted solution has the finite, differentiable power-log expansions required to apply the Gaussian-null calculation of SM Sec. S6. The argument matters because pointwise $O(s^\delta)$ alone would not justify differentiating four times. Set $z=b/s,\ P=sh-1$. Relative to the limiting throat, $z,P,K,y-\Omega$ all have positive weight, including the RN term $Cs$ in $P$. Up to terms at least quadratic in these fields and their scaled derivatives, (1) and (7) are, in triangular order,
$$
 \begin{split}
 [(D+1)(D+2)+\Delta_\Omega]z&=0,\\
 (D+1)K&=4(D+1)z\,I,\qquad D(y-\Omega)=2\Omega K,\\
 [(D-1)D+\Delta_\Omega]P&=\operatorname{tr}K-2z .
 \end{split}                                                                 \tag{9}
$$
For example $s^2\bar\Delta=D^2+(1+\operatorname{tr}K)D+\Delta_y$. This gives the two scalar rows directly. The positive indicial weights are integers $n=\ell-1,\ell+1$. At a scalar root the inverse on a power of $s$ times a polynomial in $\log s$ introduces one additional log.

For clarity, a finite-order remainder argument proceeds as follows. Start with the zero relative jet and remainder of weight $\delta$. If the current remainder is $O(s^d)$ with scaled derivatives, replacing it by zero in the nonlinear terms produces an error $O(s^{d+\delta})$, losing at most the differential order of the equation. Solve (9), retaining the nonlinear terms computed from the known jet, to any noninteger cutoff below $d+\delta$, in the order $z,K,y,P$. Include the free regular harmonics whose weights are crossed. For the ordinary flat Poisson equation $\Delta v=f$, the particular solution in channel $j$ is
$$
 \frac{1}{2j+1}\left[s^j\int t^{1-j}f_j(t)\,dt
                   -s^{-j-1}\int_0^s t^{j+2}f_j(t)\,dt\right].              \tag{10}
$$
This identity, applied to $b$ or $h$ with their respective shifts, gives the remainder estimate for the *actual* solution after subtraction of the explicit power-log primitives and extraction of the finitely many low harmonics. In the first primitive integrate from a fixed outer slice for harmonics above the target weight. The high-mode denominators are separated from zero. Angular differentiation of smooth data and scaled Schauder estimates give the corresponding differentiated remainder. The radial inverses in (7) preserve each improved positive weight. Iteration passes any prescribed finite order with sufficiently many derivatives. For smooth boundary data, angular derivatives of all orders can also be obtained by differentiating the rotation-equivariant solution map along rotated boundary data, and higher radial derivatives follow from the equations. All finite jet extractions are continuous operations on the improved remainders and depend smoothly on finite-dimensional boundary parameters. Only finitely many steps are needed for the log and its differentiability class.

At the first weight (9) gives, for a quadrupole $b_2(n)$ and a constant $c$,
$$
 b=s^2 b_2+\cdots,\quad h=s^{-1}+c-b_2+\cdots,\quad
 y=\Omega+8s b_2\Omega+\cdots,\qquad
 N=s-cs^2+O(s^3(1+|\log s|)^p).
$$
In particular the $1/s$ coefficient of $N^{-2}$ is **angle independent**. The divergent part of a single angle-independent tortoise function therefore works on the whole sphere. More explicitly, write $v=t+T(s,x)$, $T=T_0+\psi,\ T'_0=s^{-2}+2c/s$. The ingoing eikonal equation is
$$
 \partial_s\psi=N^{-2}-T_0'
 -\frac{N^2}{s^2}\frac{|d_\Omega\psi|_y^2}
 {1+\sqrt{1-N^4s^{-2}|d_\Omega\psi|_y^2}},\qquad \psi(0,x)=0 .              \tag{11}
$$
The first term after subtraction is bounded by a power of $|\log s|$, with angular derivatives, hence integrable. The remaining Hamiltonian is smooth in the angular gradient near zero, with bounded gradient derivatives there. The characteristic ODEs with initial momentum zero have integrable angular forcing and locally integrable Lipschitz bounds. Starting at $s=0$ by their integral equations gives a unique local characteristic flow, with $\psi,d_\Omega\psi=O(s(1+|\log s|)^p)$. Its angular Jacobian tends to the identity. Successive integration of the finite expansions preserves powers and logs with differentiated remainders. The normal $\nabla v$ is affinely geodesic, with radial component $\sqrt{1-N^4s^{-2}|d_\Omega\psi|_y^2}$ and angular component $N^2 s^{-2}y^{-1}d_\Omega\psi$. Use its affine parameter $r$ from zero and its starting angle as the label. Then $r=s+O(s^5(1+|\log s|)^{2p})$, $g_{vr}=1$, and $[r^2]g_{vA}=0$. The leading angular metric is $\Omega$ and $\Phi/r\to1$. This constructs the same future horizon chart and cut as the input. The local recursion in that chart determines the first log, including its tensor partners. In particular (11) does not create a spurious, angle-dependent tortoise logarithm.

These arguments give one-sided statements on the exterior. A classical two-sided electrovacuum collar can also be obtained if an extension is desired. On the other side take a small ball with background $h_0=1/s-1$, and use $r'=-r,\ v'=-v$ in its ingoing solution. This is the signed continuation of the RN background. Match the free Gaussian-null coefficients up to weight three after the factor $(-1)^n$ at weight $n$. To see that this finite matching is possible, vary the interior boundary harmonics for all roots through that weight, including the constant in $h$. The diagonal entries of the linearized map follow from the leading coefficients. A slow mode contributes $2(\ell+1)B/(2\ell-1)$, and a previously unused homogeneous $h$ mode contributes $-A_\ell$ at the fast root. These coefficients persist for background constant $-1$, as follows from (2) with $N_0=s/(1-s)$, and the monopole has $\delta a_1=-\delta C$. The finite-dimensional inverse function theorem matches all these free data for small perturbations. The recursion, which is log-free through weight three, fixes every other coefficient through that order. Thus the metric and two-form join with $C^3$ and $C^2$ regularity, sufficient for the classical field equations at the null surface. At the surface $g(\partial_v,\dot x)=\dot r$, so future timelike curves cross toward decreasing $r$. The exterior nonsmoothness already follows from its one-sided transverse derivatives.

## 3. Force balance, the cubic obstruction, and an example

The slow dipole tests force balance in the centred static frame. A static charged test body's Killing energy is $mN-q_{\rm e}\Phi$. For $m=q_{\rm e}$ its positional derivative measures exactly the mismatch $d(N-\Phi)=-2\,db$. The horizon regularity condition gives the corresponding linear equality $E_1=G_1$ without treating the central hole as a test body. For fixed source positions and a fixed applied uniform field, the round centred problem may be overdetermined. In (6) the boundary value of the force-producing combination $b$ at degree one is adjusted by the solution. The free harmonic part of $h$ at degree one sets the independent MP dipole $\mathcal D_1$. Thus (5) can be prescribed independently even when products of moments generate a dipole.

An explicit balance formula illustrates the distinction. Take $h_0=C+1/s$ and $b^{(1)}=s^2 U+s^3 V$, for degree-two and degree-three functions $U,V$, in a series $b=\epsilon b^{(1)}+\epsilon^2 b^{(2)}+\cdots$. At first order $y=(1+\epsilon k)\Omega,\ k=8s U+4s^2 V$. In the mixed $UV$ term,
$$
 \Pi_1\Delta_0 b^{(2)}
 =-(216s^2+56C s^3)\Pi_1(UV),\qquad
 \Pi_1 b^{(2)}(L)=-(12 L^4+2C L^5)\Pi_1(UV).                               \tag{12}
$$
Indeed the metric contribution to the Poisson source is $-k'\partial_s b^{(1)}+ks^{-2}\Delta_\Omega b^{(1)}$. The potential contribution is $-2h_0|db^{(1)}|^2$, with $\Pi_1(DU\cdot DV)=8\Pi_1(UV)$. Applying the flat degree-one radial Laplacian to the right side of the second formula recovers the first. The allowed weight excludes the two homogeneous dipole solutions. Pure $U^2,V^2$ have even parity. Formula (12) fixes the boundary *potential combination* in this polar gauge. Setting it to zero at second order would in general restrict the applied multipoles. Such corrections leave the leading cubic obstruction unchanged.

For a smooth small-amplitude family with applied moment derivatives $G,E$, evaluate below $(Q,D_1,O)=(\mathcal Q_1,\mathcal D_1,\mathcal O_1)$ from (5), $H_j=\Pi_j(Q^2)$. The near-horizon identity of SM Sec. S6 now gives an **exterior** result,
$$
 \begin{split}
 [r^4\log r]\,a&=\epsilon^3\Lambda+O(\epsilon^4),\\
 \Lambda&=\Pi_3\!\left[D_1\!\left(-\tfrac{20}{21}H_2+\tfrac57H_4\right)
                     +O\!\left(\tfrac{15}{28}H_2-\tfrac{55}{126}H_4\right)\right]
         +\Pi_5\!\left[O\!\left(-\tfrac{57}{22}H_2+\tfrac{1235}{396}H_4\right)\right],\\
 [r^4\log r]\,(F_{\mu\nu}F^{\mu\nu})&=-20\epsilon^3\Lambda+O(\epsilon^4).
                                                                               \tag{13}
 \end{split}
$$
Here the $O(\epsilon^4)$ estimate follows by inserting $(\mathcal Q,\mathcal D,\mathcal O)=\epsilon(Q,D_1,O)+O(\epsilon^2)$ into the exact cubic. The remainder is in the fixed finite-dimensional harmonic space. The two channel functions at finite amplitude are denoted by $\lambda_3,\lambda_5$. Equation (5) is onto and its finite jet map is smooth, so a finite set of boundary moments is already a submersion onto $(\mathcal Q,\mathcal D,\mathcal O)$ locally. The zero set of the nonzero cubic polynomial in (13) is a proper real algebraic set of leading moments. Its complement is open dense, even within the subspace $D_1=0$. For each such direction every sufficiently small nonzero amplitude has a nonsmooth horizon. One can also pull back the exact cubic zero set by the small-data submersion. These genericity statements refer to freely variable buffer data subject to equilibrium. Families with common-axis symmetry and the MP family are important exceptions.

**An example with no vector force at any order.** Put $(x,y,z)=(n_1,n_2,n_3)$. Prescribe purely gravitational growing moments in (2), per unit $\epsilon$,
$$
 E_\ell=0,\quad G_1=0,\quad
 G_2=-q(x^2-y^2)/2,\qquad G_3=-5o\,xyz/4 ,
$$
and zero other growing moments. The traces in (6) are obtained from (2) at $L$. Here $E_\ell=0$ sets the leading growing electric coefficient to zero. The induced electric potential in the buffer is nonzero. Then $Q=q(x^2-y^2)/2,\ O=o\,xyz,\ D_1=0$. A half-turn about each coordinate axis preserves both tides. Their common fixed vector space is zero. Uniqueness of the small solution enforces this symmetry, so every dipolar datum and vector force vanishes to **all** orders. Exact harmonic projection gives
$$
 \Lambda_3=\frac{q^2o}{63}xyz,\qquad
 \Lambda_5=-\frac{19q^2o}{99}xyz(1-3z^2).
$$
Consequently the leading invariant coefficient on the *whole* sphere is
$$
 \boxed{\ [r^4\log r]\,F^2
 =-20\epsilon^3 q^2o\, xyz\left[\frac1{63}-\frac{19}{99}(1-3z^2)\right]
 +O(\epsilon^4).\ }                                                         \tag{14}
$$
It is $-20\epsilon^3q^2o/(189\sqrt3)+O(\epsilon^4)$ at $(1,1,1)/\sqrt3$. A separate computation solves the nonlinear **exterior** equations (1), (7) in their own gauge for this interaction, through two quadrupoles and one octupole. It recovers both harmonics and (14) by the static contraction $F^2=-2|d\Phi|_{\bar g}^2$. Positive-weight RN or fast descendants cannot enter this cubic interaction at weight four. Lower-order changes of radius and angle do not mix a log into the smooth lower jets. [Exterior recurrence](exterior_cubic_check.py) · [Exact output](exterior_cubic_output.txt)

As a normalization check, replacing $xyz$ by $P_3(z)$ in $G_3$ gives the nonaxisymmetric example evaluated here with the same $q,o$. Its coefficient in $F^2$, divided by $\epsilon^3 q^2o$ at leading order, is
$$
 \frac{20}{63}P_3(z)-\frac{1900}{693}P_5(z)
       +\frac{475}{66}z(1-z^2)^2\cos4\phi .
$$
It equals $-80/33$ at the north pole. For this second example the high-multipole data can still be prescribed via (6), with any necessary low boundary correction supplied by the solution.

## 4. An asymptotically flat supported environment

A fixed law of motion for a companion would add independent conditions. For the class allowing specified external stress and charge there is an explicit completion, including a positive-energy version. Build the buffer solution past a distant annulus. In that annulus start with a spherical shell of neutral matter with density $\mu(\mathcal R)$ in areal radius $\mathcal R$, central charge one, and
$$
 m'=4\pi\mathcal R^2\mu,\quad f_b=1-\frac{2m}{\mathcal R}+\frac1{\mathcal R^2},
 \quad (\log N_b)'=\frac{m/\mathcal R^2-1/\mathcal R^3}{f_b},\quad
 \Phi_b'=\frac{N_b}{\mathcal R^2\sqrt{f_b}} .                                 \tag{15}
$$
Use $m=1$ inside and take $g_b=-N_b^2dt^2+f_b^{-1}d\mathcal R^2+\mathcal R^2d\Omega^2$. Choose $\mathcal R>4m$ in the shell. Its radial pressure vanishes and its tangential pressure is $\mathcal R\mu(\log N_b)'/2$, strictly smaller than $\mu$ in absolute value wherever $\mu>0$. Outside the shell the metric is ordinary RN with the total mass, after normalizing the time at infinity.

In common background proper-radius coordinates, write the distorted electrovacuum fields as the continued inner RN fields plus $v_\epsilon=O(\epsilon)$ in $C^2$ on the annulus. Add $\chi v_\epsilon$ to the shell metric and potential. Choose a smooth, compactly supported density with a nondecreasing inner ramp, a positive plateau and a falling outer ramp. The cutoff is one through the whole inner ramp, changes only on the plateau and is zero on the outer ramp. Use the same time and electric gauge for both inner fields. Define the material stress and current by the exact Einstein and Maxwell residuals on the annulus. They are smooth, compactly supported, and obey the material conservation equation including the electromagnetic force by the Bianchi identity. Staticity gives vanishing energy flux in the static frame. This procedure constructs the material together with the spacetime. A specified equation of state or freely gravitating companions would require a separate existence argument.

The pressure margin survives this operation. On the plateau the change of stress is $O(\epsilon)$. At the inner edge the field values and first two derivatives of the shell and continued RN background differ by $O(\mu)$. Indeed in proper radius $\sigma$, $\mathcal R_{\sigma\sigma}=m/\mathcal R^2-1/\mathcal R^3-4\pi\mathcal R\mu$, and $(\log N_b)_\sigma,\ (\Phi_b)_\sigma$ involve $m,\mathcal R,N_b$ but no density derivative. The integrals from the inner edge are bounded by a constant times its local density on a nondecreasing ramp. The distorted core and the continued inner RN background each solve electrovacuum, so the mixed difference of the smooth residual map is $O(\epsilon\mu)$ there. On the outer ramp (15) applies directly. Thus the **material dominant energy condition** holds for small tides. To obtain RN everywhere at $\epsilon=0$, use $\mu=K_0\epsilon\mu_0$, $\epsilon>0$, with the fixed constant $K_0$ large enough to dominate the cutoff stress and then $\epsilon$ small. The asymptotic clock rescaling is $1+O(\epsilon)$. If $v$ is multiplied by a constant, the reciprocal rescaling of $r$ keeps $g_{vr}=1$, so (14) keeps its leading cubic coefficient. The explicit family can use the three half-turns throughout. It has no strut. The source stresses in this completion are tailored and generally anisotropic. [Shell construction and edge estimate](#force-balance-and-a-distant-material-completion)

The applied moments can thus be generic even for an exterior that is exactly spherical *outside* its matter. Global source-free static electrovacuum with the usual regularity and asymptotic hypotheses obeys a restrictive RN/MP classification. A single axisymmetric companion has zero obstruction for the separate reason given by the common-axis theorem of the Letter (proof in SM Sec. S8) whenever its regular-axis hypotheses hold. Physical-source discussions for linear perturbations and MP examples provide complementary boundary-condition checks. [Chruściel and Tod, static electrovacuum classification](https://arxiv.org/abs/gr-qc/0512043) · [Deformations of Extremal Black Holes and the UV, Appendix D](https://doi.org/10.1103/PhysRevD.111.024056)

## 5. Sharp regularity and infalling curvature

Here $\lambda_3,\lambda_5$ are the **actual** two level-four logarithmic coefficients for the solution, with their amplitudes included. Let
$$
 T_{AB}=(D_A D_B)^{\rm TF}(-\lambda_3/3+\lambda_5/6),\qquad
 W_A=D_A(5\lambda_3/12+\lambda_5/6).
$$
The highest log solves the homogeneous level-four indicial equations. In the cut used above the coefficients in $\gamma_{AB}=g_{AB}$ and $A_A$ are respectively $T_{AB}$ and $W_A$, multiplying $r^4\log r$. The logarithms in $g_{vA}$ and $g_{vv}$ start at $r^5\log r,\ r^6\log r$. With $F=dA$ and $R^\alpha{}_{\beta\mu\nu}=\partial_\mu\Gamma^\alpha_{\nu\beta}-\partial_\nu\Gamma^\alpha_{\mu\beta}+\cdots$,
$$
 \begin{split}
 [r^3\log r]F_{rA}&=4W_A,\qquad [r^4\log r]F_{rv}=5(\lambda_3+\lambda_5),\\
 [r^4\log r]F^2&=-20(\lambda_3+\lambda_5),\\
 [r^2\log r]R_{rArB}&=-6T_{AB}.                                              \tag{16}
 \end{split}
$$
For the invariant, the background is $F_{rv}=1$ at the horizon and $F^2=-2F_{rv}^2+\cdots$, with all other logarithmic contractions at higher weight. The last line follows independently from the exact Gaussian-null identity
$R_{rArB}=-\partial_r^2\gamma_{AB}/2+
\gamma^{CD}\partial_r\gamma_{AC}\partial_r\gamma_{BD}/4$.
Neither the gradient nor the trace-free Hessian has a kernel on degrees three and five, and the two degrees cannot cancel identically. Together with the controlled higher remainders this makes the bounds sharp.

| Quantity | Regularity when the obstruction is nonzero |
|---|---|
| Metric in Gaussian-null coordinates | $C^3$, fails to be $C^4$ |
| Maxwell two-form in Gaussian-null coordinates | $C^2$, fails to be $C^3$ |
| Maxwell scalar $F_{\mu\nu}F^{\mu\nu}$ | $C^3$, fails to be $C^4$ |
| Parallelly propagated curvature along a transverse timelike infaller at $T_{AB}\ne0$ | Finite and $C^1$ in proper time, with a tidal component that fails to be $C^2$ |

Indeed $r=\dot r_H(\tau-\tau_H)+O((\tau-\tau_H)^2)$ at a transverse crossing, with $\dot r_H\ne0$. At leading log order the tidal shear is $-6\dot r_H^2 T_{AB}\,r^2\log r$ on a transverse screen. The orthonormal change to a parallelly propagated frame is regular to this order, so some second proper-time derivative diverges logarithmically, while curvature and its first derivative remain bounded. A node of $T_{AB}$ can remove this leading term for a particular crossing. The north pole of the $P_3(z)$ example witnesses the scalar obstruction even though its leading shear vanishes there.

## Verification and reproduction

The exterior transfer and nonlinear existence argument above are derived here. SM Secs. S6 and S8 supply the general Gaussian-null obstruction polynomial and the all-order common-axis theorem. The tests exercise independent coordinate gauges, full field-equation residuals, angular projections and the physical invariant.

| Check | Reproduction files and saved outputs |
|---|---|
| Projective reduction, arbitrary-$\ell$ radial Einstein equations, linear GNC profile, second-order dipole source, nonlinear radial curvature and constraint transport | [Wolfram polar checks](exterior_polar_check.wl) · [transcript](exterior_polar_output.txt) |
| Independent Weyl derivation, spin projection, and direct full 4D linearized Einstein and Maxwell residuals at $\ell=1,2,3,4$ with symbolic radius and angle | [Derivation](#linear-exterior-in-a-weyl-seed-and-in-gaussian-null-coordinates) · [Wolfram checks](linear_weyl_check.wl) · [transcript](linear_weyl_output.txt) |
| Exact two-potential and tensor recurrence in polar gauge for $Q^2 O$, including the full-sphere scalar computed by direct $F^2$ contraction | [Python recurrence](exterior_cubic_check.py) · [transcript](exterior_cubic_output.txt) |
| Half-turn symmetry, Cartesian and spherical projectors, spherical shell Einstein and Maxwell equations | [Python](balance_check.py) · [output](balance_python_output.txt) · [Wolfram](balance_check.wl) · [output](balance_check_output.txt) |
| Both $\ell=3,5$ log tensors in all 14 homogeneous 4D equations, nine angular field coefficients against the archived stereographic solver, full-sphere $P_3$ example | [Python](regularity_check.py) · [output](regularity_check_output.txt) · [Wolfram](regularity_check.wl) · [output](regularity_wolfram_output.txt) |
| Exact pointwise 4D substitution of the exported finite jet with and without its logarithms, three points, and a separate all-$m$ rational-data comparison with the 18-component Gaussian-null solve | [Runner](exterior_4d_residual.py) · [component residuals](exterior_4d_residual.txt) · [all-$m$ comparison](exterior_all_m.txt) |

The algebra assumes $s>0$, a positive lapse and quotient metric, $1-hb>0$, regular sphere tensors, integer multipoles, and the stated future affine and electrostatic conventions. The invariant Richardson extrapolations for the nonaxisymmetric example evaluated here are $-1.624697942671,\ 0.144287774612,\ -2.424242424242$ at the three test points. Each agrees with its independently projected coefficient to the displayed precision. All 18 components agreed exactly in the deterministic all-$m$ rational spot check. The existence statement on a fixed small-data buffer and the shell pressure margin follow from the estimates in Sections 2 and 4.

## Linear exterior in a Weyl seed and in Gaussian null coordinates

The Weyl seed uses $h_{\rm W}=h-1$ and $q=b/(1-b)$ in terms of the polar variables of SM Sec. S9. On the RN background $b=0$, so $\delta q=\delta b$. The radial profiles use different coordinate gauges and give the same horizon transfer determinant.

Use $M=Q=1$, $s=R_{\rm RN}-1>0$, $R=1+s$, $N_0=\Phi_0=s/R$, and the Killing time of the unperturbed RN exterior. All changes in fields below are first variations. A spherical harmonic of any fixed normalization can be used at both ends.

### Weyl derivation and completeness

For one axisymmetric seed write the metric as $-N^2dt^2+N^{-2}[e^{2\kappa}(ds^2+s^2d\theta^2)+s^2\sin^2\theta\,d\phi^2]$ and $A=\Phi\,dt$. Put $h=2/(N+\Phi)-1$ and $q=(\Phi-N)/(2-\Phi+N)$. The RN fields are $h_0=1/s,\ q_0=\kappa_0=0$. Substitution in Eq. (S105) gives
$$
\Delta_0\delta q=0,\qquad \Delta_0\delta h=-2\delta q/s^4 .
$$
Here the second equation uses the Weyl coordinates of the axisymmetric seed. The first equation also holds on the flat RN quotient for arbitrary angular dependence since $q_0=0$. The growing regular solutions for $\ell\ge2$, with $P=P_\ell(x),\ x=\cos\theta$, give
$$
\delta q=b s^\ell P,\quad \delta h=(f s^\ell+b s^{\ell-2}/(2\ell-1))P,\quad
\delta\Phi=-N_0^2\delta h+\delta q,\quad
\delta N=-N_0^2\delta h-\delta q .
$$
The two Weyl quadratures give
$$
s\partial_s\delta\kappa=4bs^{\ell-1}(1-x^2)(x P'-\ell P),\quad
\partial_x\delta\kappa=-4bs^{\ell-1}(\ell xP+(1-x^2)P').
$$
The Legendre recurrence and elementary flatness then yield
$\delta\kappa=4\ell b s^{\ell-1}(P_{\ell-2}-P_\ell)/(2\ell-1)$.
An unprojected Weyl seed can include lower spatial multipoles. Take the irreducible degree-$\ell$ projection of the entire linearized solution and its rotated copies. Since the field equations linearized about RN commute with rotations, these give all $m$. For exhaustiveness, the difference between any two solutions with the same $\delta q$ has linearized Ricci-flat three-dimensional quotient metric. This follows from $R_{ij}=2N^{-2}(N_iN_j-\Phi_i\Phi_j)$, with $\Phi_0=N_0$. Three-dimensional flatness then fixes this quotient up to a diffeomorphism on the simply connected shell. The remaining potential is an MP harmonic. The decaying solid harmonics are singular at the centred horizon, with a dipolar displacement of its location counted as gauge.

### Exact radial profiles in the horizon gauge of SM Sec. S6

Let $Y$ be the degree-$\ell$ harmonic after projection. In the formulas below evaluate the following profiles at $s=r>0$, and put $N=N_0,\ J=\ell(\ell+1)$. The lapse perturbation in static coordinates is $\delta N=NpY$, and the radial coefficients in the spatial metric are
$$
\begin{split}
p&=-f r^{\ell+1}/R-b r^{\ell-1}\bigl(R+1/[(2\ell-1)R]\bigr),\\
k&=-4\ell b\,r^{\ell-1}/(2\ell-1),\qquad
t_s=8b\,r^{\ell-1}/[(\ell-1)(2\ell-1)] .
\end{split}
$$
Here $kY$ is the scalar projection of $\delta\kappa$, and $t_s$ is the coefficient multiplying $T_{AB}=(D_AD_B+J\Omega_{AB}/2)Y$ in the trace-free angular metric divided by $R^2$. To obtain $t_s$, project the Weyl perturbation's trace-free $\theta\theta$ component $\delta\kappa$ onto $T_{\theta\theta}=(1-x^2)P_\ell''/2$. Matching the highest power of $x$ fixes the result because $\delta\kappa$ contains $1-x^2$. Spin-two orthogonality gives the full projection.

Start in the background's ingoing chart $\bar v=t+\int N^{-2}ds$. The infinitesimal pullback to GNC has $\bar v=v+VY,\ s=r+SY$, and angular displacement $Z D^A Y$. The conditions $g_{rr}=0,\ g_{vr}=1,\ g_{rA}=0$ imply
$$
V'=(2p-k)/N^2,\quad S'=-k,\quad S(0)=0,\quad
Z'=-V/R^2,\quad Z(0)=0 .
$$
For integer $\ell\ge2$ the first derivative is the polynomial
$$
V'=-2 f r^{\ell-1}R-\frac{2b}{2\ell-1}r^{\ell-2}R\bigl[2(\ell-1)+(2\ell-1)r\bigr].
$$
Consequently $S=4br^\ell/(2\ell-1)$. The cut choice $[r^2]g_{vA}=0$ fixes $V(0)=4b/3$ for $\ell=2$ and $V(0)=0$ otherwise. It leaves the electric profile independent of this integration constant. At first order all remaining metric components are
$$
\begin{split}
\delta g_{vv}&=[-2N^2p-(N^2)'S]Y,\qquad
\delta g_{vA}=(S-N^2V)D_A Y,\\
\delta g_{AB}&=R^2\big[(k-2p+2S/R)\Omega_{AB}Y+t_s T_{AB}+2Z D_AD_BY\big].
\end{split}
$$
Write $\varphi=-N^2(f r^\ell+b r^{\ell-2}/(2\ell-1))+b r^\ell$ for the radial Weyl electric perturbation. Then
$$
\delta a=\frac{\varphi+N'S}{r}Y
= r^{\ell-1}\left[b\left(1+\frac{3}{(2\ell-1)R^2}\right)
-\frac{f r^2}{R^2}\right]Y.
$$
The two-form has $\delta F_{rv}=\partial_r(r\,\delta a)$, $\delta F_{Av}=\partial_A(r\,\delta a)$, $\delta F_{rA}=(N'V+\varphi/N^2)D_AY$, and $\delta F_{AB}=0$. Integration of $F_{rA}$ from zero gives $A_A$ in radial gauge with $A_A(0)=0$.

### Transfer and the exceptional low multipoles

Define $(G,E)$ by the growing coefficients of $\delta N,\delta\Phi$, respectively, multiplying $s^\ell Y$ at large radius in the local tidal expansion. Thus $b=(E-G)/2,\ f=-(E+G)/2$. Expanding the exact GNC profile gives
$$
\frac{\delta a}{Y}=r^{\ell-1}\left[
\frac{2(\ell+1)b}{2\ell-1}-\frac{6b}{2\ell-1}r
+\left(\frac{9b}{2\ell-1}-f\right)r^2+O(r^3)\right].
$$
The two raw horizon coefficients at levels $\ell-1,\ell+1$ have transfer determinant $-(\ell+1)/(2\ell-1)$ in column order $(G,E)$. If one first subtracts the entire displayed slow solution, the independent fast coefficient is $-f=(E+G)/2$.

At $\ell=1$ the Weyl equations give $\delta\kappa=C-4b x$. The two axes require $b=0$, leaving the single balanced MP profile $\delta a=-f r^2Y/R^2$, with $E=G=-f$. The formulas for the metric and two-form then hold with $b=k=S=t_s=V(0)=0$. An independent degree-one uniform force would require support on the central object or a different frame/horizon boundary problem. At $\ell=0$, a regular constant addition to the MP harmonic $N^{-1}=C+1/s$ changes the relative Killing-clock normalization. Fixing $M=Q=1$, electrostatic gauge and clock removes the isolated monopolar parameter. An environment can set a monopole redshift. There is no pair of independent monopolar tides.

Running `wolframscript -file linear_weyl_check.wl` from this directory verifies both radial equations, transfer, affine-gauge transformation, the tensor projection and the dipolar condition. The script independently constructs the complete four-dimensional linearized Einstein and Maxwell residuals of the projected static metric at $\ell=1,2,3,4$, with $r,x$ symbolic and arbitrary mixing for $\ell\ge2$. The stored result is in [linear_weyl_output.txt](linear_weyl_output.txt).

## Force balance and a distant material completion

These constructions apply to a static electrovacuum exterior on a finite ball, extending from the degenerate horizon to a chosen finite buffer radius. The shell construction takes that exterior as input. By itself a shell cutoff cannot promote a formal horizon series to such an exterior.

### A nonzero witness with vanishing vector force

Let $(x,y,z)$ denote the Cartesian components of the outward unit normal on the round horizon. Choose

$$
  \mathcal Q=q(x^2-y^2)/2,\qquad \mathcal O=o xyz,\qquad \mathcal D=0.
$$

The half-turns about the three coordinate axes fix both harmonics. Their common fixed subspace on vectors is zero. Consequently a solution or perturbation series preserving this group has zero vector force and zero dipole at every order. In particular $\Pi_1(\mathcal Q\mathcal O)=0$. The statement holds for a prescribed invariant environment and its invariant solution. It does not require solving for a cancellation between different pieces of the force. A force-free non-invariant configuration can also have a charge-balanced Majumdar–Papapetrou dipole.

Cartesian harmonic decomposition of the Appendix F.3 formula gives

$$
 \lambda_3=\frac{q^2o}{63}xyz,\qquad
 \lambda_5=-\frac{19 q^2o}{99}xyz(x^2+y^2-2z^2).
$$

For example, at $(1,1,1)/\sqrt 3$, the coefficient of $r^4\log r$ in $F^2$ is $-20 q^2o/(189\sqrt3)$. The computation in [balance_check.wl](balance_check.wl) uses the angular operator $D=(\delta^{ij}-n^in^j)\partial_i\partial_j-2n^i\partial_i$. On an odd polynomial of degree at most seven, the projector onto degree $k$ is $\prod_{j=1,3,5,7;\,j\ne k}(D+j(j+1))/(j(j+1)-k(k+1))$. Its independent Cartesian trace-decomposition check uses the homogeneous identity $\Delta_{\mathbb R^3}(|x|^{2p}h_k)=2p(2k+2p+1)|x|^{2p-2}h_k$, for a harmonic polynomial $h_k$. The spherical tensor checks are recorded in [balance_check_output.txt](balance_check_output.txt).

For a Newtonian picture of these buffer moments, take neutral bodies at a common large radius $L$. Place two bodies of mass $m_0+d$ at the opposite $x$ poles, two of mass $m_0-d$ at the $y$ poles, and two of mass $m_0$ at the $z$ poles. Add four equal masses $m_t$ at unit directions $(\pm1,\pm1,\pm1)/\sqrt3$ with positive product of signs. All masses can be positive. The Legendre expansion of their gravitational potential has vanishing dipole, quadrupole $-3d(x^2-y^2)/L^3$, and octupole $-20m_t xyz/(\sqrt3 L^4)$, where the radial factors have been stripped. This illustrates the leading multipoles of supported distant bodies. It supplies no exact static finite-body metric. The support forces on those bodies and their stresses must be included in a relativistic model. For the separate problem of an unsupported charged particle outside RN, the equilibrium condition is explicit. [Bini, Geralico and Ruffini, Phys. Rev. D 75, 044012 (2007)](https://doi.org/10.1103/PhysRevD.75.044012)

### Smooth asymptotically flat completion with a compact shell

An actual small static electrovacuum distortion in a ball extending past a large radius admits the following completion when the distant stress and electric current can be chosen. This construction even permits the dominant energy condition on the material stress. It prescribes an anisotropic material stress and charge current through the field equations. An equation of state or a model of individual bodies would impose additional conditions.

Take background areal radius $R$ on an annulus $1\ll R_a<R_b$ inside that ball. Pick $\mu(R)\ge0$ smooth with support in this annulus, nondecreasing on the inner ramp, strictly positive on a plateau, and flat at both ends of its support. Choose its mass small enough that throughout the shell $R>4m(R)$, where

$$
 m(R)=1+4\pi\int_{R_a}^R\mu(s)s^2\,ds,\quad
 f=1-2m(R)/R+1/R^2,\quad
 P=\frac{m/R^2-1/R^3}{f}.
$$

Continue $m=1$ in the core and $m=m(R_b)$ outside. Use

$$
 g_b=-N_b^2dt^2+f^{-1}dR^2+R^2d\Omega^2,\quad
 (\log N_b)'=P,\quad \Phi_b'=N_b/(R^2\sqrt f).
$$

Fix the integration constants by matching the chosen inner RN time normalization and horizon potential. The exterior is RN of mass $m(R_b)$ and charge one, with a possible constant rescaling of time. Its asymptotic norm can be set to one by a single time rescaling. The undistorted source is neutral, with $p_r=0$, $p_t=R\mu P/2$. Maxwell's equation follows from $R^2\sqrt f\,\Phi_b'/N_b=1$, and the radial conservation equation gives $2p_t/R=\mu N_b'/N_b$. Direct evaluation of the full Einstein equations yields the same pressures. The condition $R>4m(R)$ bounds $|p_t|/\mu$ strictly below one uniformly.

Use the background radial proper-distance coordinate $\ell$ through the annulus. In this common chart let $Y_b=(g_b,\Phi_b)$, let $Y_c$ be the RN inside continued across the annulus with the same time and gauge conventions, and write the given electrovacuum solution as $Y_c+v$ with $\|v\|_{C^2}=O(\epsilon)$ on this compact region. The chart is a background identification between shell and core. Choose a cutoff $\chi$ that is one on the entire inner ramp and decreases to zero in the interior of the positive plateau. Set

$$
 Y=Y_b+\chi v,\qquad
 T^{\rm mat}_{ab}=G_{ab}[g]/(8\pi)-T^{\rm EM}_{ab}[g,F],
 \qquad 4\pi J^a=\nabla_b F^{ba},\qquad F=d\Phi\wedge dt.
$$

All quantities are smooth on the shell. The construction is static and electric, and the resulting stress and current vanish in the electrovacuum core and outside the shell. The Einstein and Maxwell identities give matter force balance with this current. The source can have stresses and charge multipoles of either sign. Its total energy density can be kept positive and larger than the absolute principal pressures wherever there is matter.

To verify this last assertion near the inner edge, consider the residual map $\mathcal E:Y\mapsto(T^{\rm mat},J)$. It is smooth in the two-jet on this annulus. In proper-distance coordinates

$$
 R_\ell=\sqrt f,\quad R_{\ell\ell}=m/R^2-1/R^3-4\pi R\mu,\quad
 (\log N_b)_\ell=(m/R^2-1/R^3)/\sqrt f,\quad
 (\Phi_b)_\ell=N_b/R^2 .
$$

There is no derivative of $\mu$ in the second derivatives of $R,N_b,\Phi_b$. The integrals of $\mu$ back to the inner edge are bounded by a constant times its local value on the rising ramp. The ODEs and their common initial data therefore give $|j^2(Y_b-Y_c)|\le C\mu(R(\ell))$ there. The mixed first-difference identity for $\mathcal E$, using $\mathcal E(Y_c)=\mathcal E(Y_c+v)=0$, gives

$$
 |\mathcal E(Y_b+v)-\mathcal E(Y_b)|\le C'\epsilon\mu(R(\ell)).
$$

On the cutoff transition, the residual changes by $O(\epsilon)$ and the density has a positive lower bound. On the outside ramp the solution equals the undistorted shell. The strict pressure margin consequently persists for small $\epsilon$, including relative to the slightly perturbed static frame. Staticity and a purely electric field give zero material energy flux in that frame. This proves the dominant energy condition throughout the shell. If the entire spacetime should reduce to RN as the tide is turned off, the shell density may instead be $K\epsilon\mu_0$, $\epsilon>0$, with $K$ fixed and large enough to dominate the $O(\epsilon)$ cutoff stress. The time rescaling at infinity then differs from one by $O(\epsilon)$ and preserves the leading cubic coefficient in an affine coordinate rescaled accordingly.

This completion exemplifies a static asymptotically flat exterior with deliberately supported distant matter. The tidal moments in the electrovacuum buffer describe the applied fields on the central hole. They are independent of the ADM multipoles of the whole system, whose external region can be chosen exactly spherical here. In a globally source-free, asymptotically flat and regular static electrovacuum spacetime, the applicable uniqueness hypotheses instead lead to RN or Majumdar–Papapetrou. [Chruściel and Tod, classification of static electro-vacuum spacetimes](https://arxiv.org/abs/gr-qc/0512043)

The [shared solution](../non_axisymmetric/implementation_b/solution_examplenum.json) is the independent stereographic witness used by the pointwise residual and regularity checks.

## Commands and expected outputs

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B balance_check.py` | half-turn symmetry, multipoles and shell pressure. `balance_python_output.txt` | 1.0 |
| `wolframscript -file balance_check.wl` | two projectors, symmetry and shell Einstein–Maxwell residuals. `balance_check_output.txt` | 4.1 |
| `python -B exterior_4d_residual.py` | three Richardson limits with and without the logarithm. `exterior_4d_residual.txt` | 19.4 |
| `python -B exterior_4d_residual.py --all-m` | all 18 level-four components. `exterior_all_m.txt` | 332.6 |
| `python -B exterior_cubic_check.py` | half-turn exterior recurrence and invariant. `exterior_cubic_output.txt` | 3.6 |
| `wolframscript -file exterior_polar_check.wl` | polar reduction, constraints and dipole balance. `exterior_polar_output.txt` | 4.3 |
| `wolframscript -file linear_weyl_check.wl` | transfer and linear four-dimensional residuals. `linear_weyl_output.txt` | 4.6 |
| `python -B regularity_check.py` | regularity and nine angular fields. `regularity_check_output.txt` | 11.7 |
| `wolframscript -file regularity_check.wl` | five regularity and invariant checks. `regularity_wolfram_output.txt` | 5.4 |

Times are wall seconds. The [smoke-test record](../SMOKE_TESTS.md) lists the individual comparisons.
