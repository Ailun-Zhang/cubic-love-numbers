# Matched static response at small temperature, route B

[throat_modes.wl](throat_modes.wl) derives the near-horizon mode matrix. Its degree-five eigenvalues are 20 and 42. The root [verification script](../../verify.wl) checks this system alongside the charge map.

Equation (9), SM Sec. S5 and Table S2 use the odd parts of the cubic dipole, octupole and degree-five multipole. This calculation matches regular near-horizon modes to decaying modes on extremal RN. Route A evaluates the moments directly on the full non-extremal background. The free-energy analysis below is additional to the Letter.

## Matching and gauge

Units are $G=1$, charge $Q=1$, extremal radius 1, $s=\rho=r_{\rm areal}-M$, $k=\sqrt{M^2-Q^2}=2TS$ and $\theta=2\pi QT=k/Q$ to leading order. The harmonic data $\mathcal Q,\mathcal D,\mathcal O$ and the projections $H_j=\Pi_j(\mathcal Q^2)$ have the normalization of Eq. (S81). Inner products and squared norms use $d\Omega$ on the unit sphere.

At $t=\rho/k$ the leading fields are $V_0=N_0^2=t^2-1$, $\Phi_0=t$ and $\bar g_0=dt^2+(t^2-1)d\Omega^2$. A level-$n$ field at order $k^n$ is a polynomial of degree at most $n$ in the absence of resonance. The regular MP-type modes have $\delta V=2(t^2-1)^2P_\ell'$, $\delta\Phi=t(t^2-1)P_\ell'$ and $\delta\bar g=0$. For the second tower the angular trace perturbation is $(t^2-1)P_\ell'Y$. In the combinations of definite $\mathfrak{sl}(2)$ Casimir, $c=\ell\pm1$, $\delta F^2=-4\partial_t\delta\Phi\propto P_c(t)$, checked at $\ell=1,2,3$. For $\ell=1$, $c=2$ is physical and $c=0$ is an angular diffeomorphism.

The regular resonant solution is $\partial_\nu P_\nu(t)|_{\nu=c}=P_c(t)\log[(1+t)/2]+\text{polynomial}$. Its decaying term relative to the coefficient of $t^c\log t$ is $R'(c)t^{-c-1}$, where $R'(2)=4/45$ and $R'(4)=64/11025$. At level $n$ this gives $k^{n+c+1}\rho^{-c-1}$. Equivalently the odd response is the integral of regular mode times source over $-k<\rho<k$. The accessible sectors satisfy $c\le n$ and $n-c$ even. At cubic order these are $c=1,3$ at level three and $c=2,4$ at level four.

At $c=4$ the quartic polynomial's leading coefficient fixes its $P_4$ projection. The invariant contains
$$
-20(\lambda_3+\lambda_5)\frac8{35}k^4\partial_\nu P_\nu(t)|_4
=-20(\lambda_3+\lambda_5)\left[
\left(\rho^4-\frac67 k^2\rho^2+\frac3{35}k^4\right)\log\rho+\cdots+
\frac{64}{11025}k^9\rho^{-5}\right].
$$
At $c=2$, the polar-gauge recurrence extends the extremal half-turn calculation through one order in $k^2$. It retains $\mathcal Q^i(\mathcal O\text{ or }\mathcal D)^jk^{2m}$ and imposes the Hamiltonian constraint at radial weight 0. The angular diffeomorphism at order $\mathcal Q^2 k^2$ acts on the lower-order scalar. Removing it gives the invariant logarithmic coefficient. Six independent data sets with $m=0,\pm2$ test the two scalar equations, radial curvature and constraints. The momentum residuals also vanish.

The executable `run_k2.py` prints the intermediate polar-coordinate coefficient. Its degree-five comparison prints `False` and the degree-seven component is nonzero. The gauge-corrected calculation in `fit_k2.py` subtracts the Lie derivative, asserts zero in degree seven and $(120/7)\lambda_5$ in degree five, and fits the six cases. Its degree-three remainder after subtracting $(120/7)\lambda_3$ is $\mu_3$. The following combinations enter the charge-one coefficients of Eqs. (S63)–(S64):
$$
\begin{aligned}
\mu_1&=\Pi_1[\mathcal D(-320H_0/7+80H_2)+\mathcal O(160H_2/7-120H_4/7)],\\
\mu_3&=\Pi_3[\mathcal D(1920H_2/49-1440H_4/49)+\mathcal O(-720H_0/7+8370H_2/49+3960H_4/49)].
\end{aligned}
$$
Both vanish for common-axis data. The associated invariant is $(\mu_1+\mu_3)(2/3)k^4\partial_\nu P_\nu(t)|_2$, with asymptotics $(\mu_1+\mu_3)k^2[(\rho^2-k^2/3)\log\rho+\cdots+(4/45)k^5\rho^{-3}]$. The two non-axisymmetric quadrupole tests at level three give zero logs in $F^2$ at $k^0$ and $k^2$ after gauge subtraction. Consequently the $k^5$ response vanishes.

## Far-zone moments

The MP decaying mode has $\delta h=m s^{-\ell-1}Y$, $\delta b=0$, $\delta F^2\sim-4(\ell-1)m s^{-\ell}Y$. The other mode has $\delta b=B s^{-\ell-1}Y$, $\delta h=3Bs^{-\ell-3}Y/(2\ell+3)$ and a relative sphere perturbation $-8Bs^{-\ell-2}Y/(\ell+2)$, giving $\delta F^2\sim 8\ell(\ell+1)B s^{-\ell-2}Y/(2\ell+3)$. The MP-type source pairs with the $b$ moment and the second-tower source with the MP moment.

| Degree | Leading odd tail at charge one | Comparison with route A |
|---|---|---|
| 1 | $\delta b=(\mu_1/36)\theta^7 s^{-2}$, hence $\delta\Phi-\delta N=(\mu_1/18)\theta^7s^{-2}$ | The relative displacement of the charge and mass centres gives the mass-centred electric dipole. QQD coefficients $(-160/63,40/9)$ and QQO $(80/63,-20/21)$ agree. For $\mathcal D=n_x,\mathcal Q=P_2(n_z)$ the coefficient is $-16/21$. |
| 3 | $\delta h=-(\mu_3/90)\theta^7s^{-4}$ and the $c=4$ contribution is $\delta b=-(8/735)\lambda_3\theta^9s^{-4}$ | At order $k^7$, $N$ and $\Phi$ have common coefficient $D_7=\mu_3/90$. For QQD the coefficients at $j=(2,4)$ are $(64/147,-16/49)$, and for QQO at $j=(0,2,4)$ they are $(-8/7,93/49,44/49)$. At $k^9$, $E_9-N_9+(3/14)D_7=-(16/735)\lambda_3$. |
| 5 | $\delta h=(16/2205)\lambda_5\theta^9s^{-6}$ | Both $\delta N$ and $\delta\Phi$ have coefficient $-(16/2205)\lambda_5$ at $k^9s^{-6}$, the leading term of Eq. (S62). |

For the triangle, $\mathcal Q=qP_2$, $\mathcal O=o\sin^3\vartheta\cos3\phi$, the results are $\lambda_3=-q^2\mathcal O/14$, $\lambda_5=-(19/44)q^2(9\cos^2\vartheta-1)\mathcal O$, $\mu_1=0$, $\mu_3=-(1620/49)q^2\mathcal O$. The three corresponding coefficients in $\delta h_3,\delta b_3,\delta h_5$ are $(18/49)q^2\mathcal O$, $(4/5145)q^2\mathcal O$ and $-(76/24255)q^2(9\cos^2\vartheta-1)\mathcal O$.

For the half-turn configuration $\mathcal Q=q(x^2-y^2)/2$, $\mathcal O=o xyz$, the results are $\mu_3=-(480/49)q^2\mathcal O$, $\lambda_3=q^2\mathcal O/63$ and $\lambda_5=(19/99)q^2(3z^2-1)\mathcal O$. The octupolar $\delta h$ coefficient is $(16/147)q^2\mathcal O$. The triangle and half-turn octupoles in $N,\Phi$ have coefficients $-18/49$ and $-16/147$.

For $\mathcal Q=(x^2-y^2)/2$ and $\mathcal O=P_3(z)$, $\mu_1=-(32/49)z$, $\mu_3=-(528/49)P_3(z)$. With $\mathcal D=z$ in place of the octupole, $\mu_1=-(128/21)z$, $\mu_3=-(128/49)P_3(z)$ and $\lambda_3=(4/63)P_3(z)$. For $P_2,P_1,P_3$ about a common axis all four forms vanish. Route B checks the cubic response through $\theta^9$. Route A's 117 zonal vertices give the cubic cancellation for every $k>0$ for the computed input degrees. Higher tidal orders remain open.

## Thermodynamic extension

At fixed $T,Q$ the first law gives
$$
dF=-\frac{2\ell+1}{2\pi}[\langle m_{\rm ind},dB_{\rm appl}\rangle+
\langle B_{\rm ind},dA_{\rm appl}\rangle],\qquad B_3=5\mathcal O/8,\quad A_1=-\mathcal D .
$$
Its weight follows from the extremal test-charge energy $-2mb$ and the cross term $-8\nabla(\delta h)\cdot\nabla(\delta b)/(16\pi)$. The independent mixed derivatives have the same $12/7$ ratio in the $H_2$ and $H_4$ coefficients. The fourth-order term is
$$
\frac{\theta^7}{4\pi}\left[\frac7{144}\langle\mathcal O,\mu_3\rangle+
\frac1{12}\langle\mathcal D,\mu_1\rangle\right].
$$
It equals $-(18/49)q^2o^2\theta^7$ for the triangle and $-(2/441)q^2o^2\theta^7$ for the half-turn example. There is no fourth-order logarithm. The homogeneous data add $-(\theta^9/\pi)[(4/105)\langle\lambda_3,a_{4,3}\rangle+(22/735)\langle\lambda_5,a_{4,5}\rangle]$.

Scale dependence enters as $a_4+\lambda\log\theta$ and, for the $c=2$ data, through $\mu\log\theta$ at order $k^2$. The sixth-order term obtained from scale covariance is
$$
-\frac{\theta^9\log\theta}{\pi}\left[
\frac4{105}\|\lambda_3\|^2+\frac{22}{735}\|\lambda_5\|^2+
\frac7{3456}\|\mu_3\|^2+\frac1{288}\|\mu_1\|^2\right].
$$
For the triangle the total coefficient is $-2.0318q^4o^2$, including $-0.0076$ from $\lambda$ in units of $q^4o^2$. For the half-turn example the corresponding values are $-0.00742$ and $-1.6\times10^{-5}$. Relative to $-(64/1225)Q\|\lambda\|^2\theta^9\log\theta$, the two weights are $35/(48\pi)$ and $55/(96\pi)$, or $35/12$ and $55/24$ with sphere averages. The general coefficient is $W_cR'(c)\|\Lambda\|^2$, with $\Lambda=-20\lambda$ or $\mu$ and $W=(2\ell+1)/(2\pi)$ times the applied and induced conversion factors. The weights are $21/(1280\pi),33/(2560\pi)$ for $c=4,\ell=3,5$, and $5/(128\pi),35/(1536\pi)$ for $c=2,\ell=1,3$. At fourth order the pairing is minus one-half the weight times the induced and applied data. At sixth order the running amplitude enters the pairing. The absolute free-energy normalization still needs an independent calculation. The unperturbed $F_0=M-k/2$ already contains odd powers of $k$.

## Balance and horizon diagnostics

The regular inner dipole gives $\delta b=(\mathcal D k^2/4)sY_1$. For fixed charge, $MG_1=QE_1$ and $E_1-G_1=(k^2/2)\mathcal D+O(k^4)$ with $M-Q=Q\theta^2/2$ at leading order. The growing moments are held fixed in the buffer, with the dipole balance adjusted as $k$ varies. The triangle and half-turn symmetries exclude a vector at every order. For $T>0$ the inner logarithm $\log(\rho+k)$ is regular at the horizon. Nonperturbative existence at finite temperature and uniformity as $T\to0$ remain open.

For $\rho\ll Q$, the invariant contains $-20\lambda(8/35)k^4[\partial_\nu P_\nu|_4+(a_4/\lambda+\log k+\mathrm{const})P_4](\rho/k)$. The fourth transverse derivative at the horizon is $-480\lambda\log\theta+O(1)$, and the second derivative of $R_{rArB}$ is $-12T_{AB}\log\theta+O(1)$. In the overlap $k\ll\rho\ll Q$ the odd tail is $(4/45)(\mu_1+\mu_3)k^7\rho^{-3}[1+O(k^2/\rho^2)]-(256/2205)(\lambda_3+\lambda_5)k^9\rho^{-5}[1+\cdots]$.

The $c=2$ response can be expressed as a quadrupole-induced shift. Its linear invariant amplitudes are $-12\mathcal D\rho^2,-12\mathcal O\rho^2$. With $M_Q:(\mathcal D,\mathcal O)\mapsto(\mu_1,\mu_3)$, $\delta c=-(\theta^2/12)M_Q$ and $R(2+\delta c)=(4/45)\delta c$ to first order. On the triangle octupole $\delta c=+(135/49)q^2\theta^2$. The $c=4$ term mixes sectors at extremality. An independent order-$k^4$ check of the predicted $k^4\log\rho$ coefficient $-\mu/3-(12/7)\lambda$ is open.

## Commands and expected outputs

Run `lin_inner.py` before `lin_solve.py` to create `lin_inner.pkl`. The fitted forms use the gauge subtraction in `fit_k2.py`. Both pickle files are generated locally.

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B lin_inner.py` | linear inner equations; lin_inner.pkl consumed by lin_solve.py. `lin_inner.pkl` | 103.1 |
| `python -B check_legendre.py` | R′(2)=4/45 and R′(4)=64/11025; tails 2/15 and 8/315. | 1.1 |
| `python -B eval_forms.py` | angular examples and common-axis zeros. | 18.5 |
| `python -B ext_k2.py` | linear profiles Q, O and D. | 1.6 |
| `python -B fit_k2.py` | six gauge-subtracted data sets; both level-four forms and both Xi forms. `fit_results.pkl` | 211.0 |
| `python -B gauge_log.py` | library import; angular gauge subtraction exercised by fit_k2.py. | 0.6 |
| `python -B level3_check.py` | two level-three examples; gauge-subtracted logs zero. | 29.4 |
| `python -B momentum_check.py` | both momentum-constraint violation lists empty. | 68.8 |
| `python -B run_k2.py` | unsubtracted degree-five check prints False; degree seven survives in this gauge. | 28.2 |
| `python -B lin_solve.py` | regular modes for degrees 1, 2 and 3 from regenerated lin_inner.pkl. | 2.9 |

Times are wall seconds. The [smoke-test record](../../SMOKE_TESTS.md) lists the individual comparisons.
