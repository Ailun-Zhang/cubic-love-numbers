# The level-five quadrupole obstruction at the extremal RN horizon

[rank_check.py](rank_check.py) tests the level-five discriminant with independent higher data using the exact spin-weighted coefficients. Run `python -B rank_check.py` from this directory. The [output](rank_check_output.txt) gives the factor $25600/18711$ in Eq. (S95).

Section S7 gives the quintic channel coefficients, their axisymmetric zeros and the principal-axis invariant. Table S2 lists the consistency checks. The cubic terms and the nonzero monopole specialization below extend the calculation to additional data. Equation (S81) fixes the lower-order obstruction in the potential. Equation (S86) gives the corresponding Maxwell invariant for a triangle.

**Every real triaxial quadrupole produces a logarithm in both resonant channels.** For the quadrupole tensor $S=q\,\mathrm{diag}(1,t,-1-t)$, with $q\ne0$, one principal generator already detects the obstruction in the Maxwell invariant,

$$
\left.[r^5\log r]\,F_{\mu\nu}F^{\mu\nu}\right|_{\boldsymbol n=\boldsymbol e_1}
=\frac{248384512}{22297275}\,q^5(t-1)(t+2)(2t+1)^2 .
$$

The full angular coefficient vanishes identically exactly at $t=-2,-\tfrac12,1$, the three repeated-eigenvalue cases. At every other $t$, the fifth affine derivative of the invariant has a logarithm along this generator.

## Electric potential and free data

The calculation uses the $M=Q_{\rm charge}=1,\ \Lambda=0$ conventions, with $g_{vr}=1$, $g_{vA}=O(r^3)$, and $a_0=1$. Write $Q(\boldsymbol n)=n^i S_{ij}n^j$ for the **tidal** quadrupole. It is the degree-two part of the ordinary coefficient of $r$ in $a$. A free datum is the resonant harmonic projection of an ordinary coefficient of $a$. All such data other than $Q$, including the level-one monopole $U$, are set to zero. Induced ordinary coefficients are solved for at every level.

The Gaussian-null component of the one-form is $A_v=ra$. Implementation A uses the static time one-form and the field

$$
d\tau=dv-\frac{b}{r^2}dr-\frac{P_A}{r}dx^A,\qquad F=d(ra)\wedge d\tau .
$$

The cut gives $P_A=O(r^2)$, and $b_0=1$. Thus $F_{rA}|_{r=0}=\partial_A Q$. Implementation B carries this field in radial gauge through $A=ra\,dv+B_A dx^A$. Imposing a literally $dv$-only Maxwell one-form in these same coordinates would require $\partial_AQ=0$. The calculation below uses the static field of the manuscript and both solvers. [Implementation A field](../non_axisymmetric/implementation_a/gnc.py) · [Implementation B field](../non_axisymmetric/implementation_b/gnc_nonaxis.py)

## The two covariants in each channel

Let $\Pi_\ell$ be orthogonal projection on degree-$\ell$ harmonics of the unit round sphere. Products inside a projector are pointwise. Define $H_2=\Pi_2(Q^2)$ and

$$
[r^5\log r]\,a=\lambda_4+\lambda_6,\qquad
[r^5\log r]\,F_{\mu\nu}F^{\mu\nu}=-24(\lambda_4+\lambda_6).
$$

There are no earlier logarithms and no $(\log r)^2$ at this order for pure $Q$. The corresponding logarithm in the potential $A_v=ra$ is at $r^6\log r$.

| Channel | Coefficient of $\Pi_\ell(Q^5)$ | Coefficient of $\Pi_\ell(Q H_2^2)$ |
|---|---:|---:|
| $\lambda_4$, Majumdar–Papapetrou tower | $-3966092/2041875$ | $29898232/1225125$ |
| $\lambda_6$, second tower | $650488/117975$ | $-2812404/39325$ |

The weight counts $w_\ell,w_{\ell+1}$ in $\mathrm{Sym}^5(V_2)$ are $(8,6)$ for $\ell=4$ and $(5,3)$ for $\ell=6$. The difference is two in both cases. For each channel the two columns in the table have rank two, checked over the rationals. The fitted map agrees with all 9 and 13 magnetic-component polynomials in the five independent quadrupole amplitudes. [Exact recoupling](A5/recoupling.json) · [Cartesian check](cartesian_quadrupole.json)

An equivalent tensor form displays the axisymmetric cancellation. Set $I_k=\operatorname{tr}(S^k)$ and $B(\boldsymbol n)=\boldsymbol n^{\mathsf T}(S^2-I_2\mathbf1/3)\boldsymbol n$. For the homogeneous Cartesian polynomial $Q(x)=x^{\mathsf T}Sx$, one has $\nabla^2(Q^2)=8x^{\mathsf T}S^2x$. Taking its trace-free quadratic part gives $14H_2=8B$, since $\nabla^2(|x|^2 H_2)=14H_2$ for the solid harmonic $H_2$. The two coefficients become

$$
\begin{aligned}
\lambda_4&=\frac{4881344}{8085825}\,\Pi_4\!\left[Q(I_3Q-I_2 B)\right],\\
\lambda_6&=\frac{1071392}{353925}\,\Pi_6\!\left[Q(I_2Q^2-6B^2)\right].
\end{aligned}
$$

For an axisymmetric tensor of eigenvalues $(-\sigma/2,-\sigma/2,\sigma)$, one has $B=(\sigma/2)Q$, $I_3=(\sigma/2)I_2$, and $I_2=3\sigma^2/2$. Each bracket vanishes pointwise. For diagonal input the tensor expression is already an all-angle polynomial prescription, with $I_2=2q^2(1+t+t^2)$ and $I_3=-3q^3t(1+t)$.

## Explicit diagonal answer at every angle

Use the third eigenvector as the polar axis and take $\phi=0$ along the first eigenvector. For even $L$, define a real harmonic from its list of even-$m$ amplitudes,

$$
\mathcal H_L(b_0,b_2,\ldots,b_L)
=b_0P_L(\cos\theta)+2\sum_{m=2,4,\ldots,L}
  \frac{L!}{(L+m)!}\,b_m P_L^m(\cos\theta)\cos(m\phi).
$$

Here $P_L^m$ is the associated Legendre function with the Condon–Shortley convention. Set

$$
\Delta=(t-1)(t+2)(2t+1),\quad u=t^2-1,\quad
v=t^2+4t+1,\quad w=(9t^2+14t+9)/5 .
$$

The coefficients for the tide $Q=q(n_1^2+t n_2^2-(1+t)n_3^2)$ are

$$
\boxed{\begin{aligned}
\lambda_4&=\frac{4881344}{56600775}\,q^5\Delta\,
       \mathcal H_4(u,-v,-7u),\\
\lambda_6&=-\frac{2142784}{3893175}\,q^5\Delta\,
       \mathcal H_6(u,w,u,-11(t-1)^2).
\end{aligned}}
$$

Write $K_4=4881344/56600775$ and $K_6=-2142784/3893175$. At $\boldsymbol e_1$, each coefficient is $K_L q^5\Delta(2t+1)$. This proves there are no additional real shape zeros for either channel. At $\boldsymbol e_3$ the value is $K_L q^5\Delta(t^2-1)$, so testing that pole alone would introduce a spurious zero at $t=-1$. As a separate polynomial check, the monic gcd of the Cartesian angular coefficients in $t$ is $\Delta/2$ for each channel. [Factored angular coefficients](A5/diagonal.json) · [Cartesian coefficients and zeros](cartesian_quadrupole.json)

## Field equations and extraction

The spin-weighted recursion accepts an arbitrary level bound and ships with logs through level eight. The level-five driver solves again from the throat with independent free amplitudes, selects the pure-$Q$ sector, and exports its lower-order nonlinear sources. The second implementation constructs the equations directly in complex stereographic coordinates. Its new level-five driver specifies the diagonal tide and retains the full even-$m$ sector fixed by rotation through $\pi$ about the third axis. The finite angular bound $\ell\le 2n$ follows from the maximum input angular momentum at weight $n$. [Recursion and conventions](../README.md) · [Spin-weighted driver](A5/run_level5.py) · [Stereographic driver](B5/run.py)

At level five the lower pure-quadrupole jet is log-free. For each harmonic, writing $M(s)$ for the indicial matrix and $K$ for its kernel vector normalized by $K_a=1$, the ordinary equation reads

$$
M(5)y_{5,0}+M'(5)K\,\lambda_{\ell m}=-S_{5,\ell m}.
$$

The prescribed ordinary $a$-projection fixes the homogeneous part of $y_{5,0}$. An independent elimination needs only the $rr,vr$ Einstein equations, the radial Maxwell equation and the divergence of staticity. In variables $(b,a,\gamma_{+-},\operatorname{div}P)$, with $J=\ell(\ell+1)$, their matrix is

$$
\mathsf M(s,J)=
\begin{pmatrix}
0&0&-s(s-1)/2&0\\
(s+1)(s+2)/2&2(s+1)&-s/2&(s+1)/2\\
0&J-s(s+1)&-s/2&1\\
J&0&0&s-1
\end{pmatrix}.
$$

With $e_a=(0,1,0,0)^{\mathsf T}$ and $\widehat S=(\Pi_{\ell m}S_{rr},\Pi_{\ell m}S_{vr},\Pi_{\ell m}S_{M_r},0)^{\mathsf T}$, the log coefficient is

$$
\lambda_{\ell m}
=-\left.\frac{e_a^{\mathsf T}\operatorname{adj}(\mathsf M)\widehat S}
                     {\partial_s\det\mathsf M}\right|_{s=5,\,J=\ell(\ell+1)} .
$$

The two determinant slopes are $5940$ and $-8580$. A separate sphere integral gives every surviving magnetic component for symbolic $t$ directly from the three lower-jet sources. The integral selects the azimuthal Fourier coefficient of each stereographic numerator, then integrates the resulting polynomial against the differentiated Legendre polynomial on $[-1,1]$. For $q=1,t=0$ this gives $(\lambda_4,\lambda_6)|_{\boldsymbol e_3}=(9762688/56600775,-4285568/3893175)$. [Lower-jet sources](A5/pure_sources.json) · [Sphere integration and adjugate](verify_quadrupole.wl) · [Integration output](wolfram_quadrupole.json)

The invariant factor follows independently by linearizing its first logarithm about the radial throat field. In this gauge $F^2$ has radial contribution $-2[\partial_r(ra)]^2$, with $\partial_r(ra)|_0=1$. The angular and metric perturbations have zero linear contribution to the invariant on the throat. An $r^5\log r$ in $a$ therefore gives the factor $-4(5+1)=-24$. The complete contractions in both coordinate implementations give the same result, including angular components of $F$.

## Additional cubic terms

Here $S_3$ and $T$ are the ordinary free $\ell=2,4$ projections of $a_3$. The $S_3$ sector is needed when all level-three free modes are allowed. Set $H_j=\Pi_j(Q^2)$, $J_j=\Pi_j(O^2)$, $K_j=\Pi_j(DO)$. The complete cubic coefficients of $r^5\log r$, counting all free amplitudes as degree one, are

$$
\begin{aligned}
\lambda_4^{(3)}=\Pi_4\Big[&
 S_3\!\left(-\tfrac{175}{99}H_2+\tfrac{35}{18}H_4\right)
+T\!\left(\tfrac{189}{275}H_2-\tfrac{182}{297}H_4\right)\\
&+Q\!\left(\tfrac{15}{22}K_2-\tfrac{83}{36}K_4
           +\tfrac{25}{132}J_2-\tfrac{61}{66}J_4+\tfrac{91}{330}J_6\right)
+\tfrac{665}{792}O\,\Pi_1(DQ)\Big],\\[2mm]
\lambda_6^{(3)}=\Pi_6\Big[&
 T\!\left(-\tfrac{15484}{3575}H_2+\tfrac{3871}{715}H_4\right)
+Q\!\left(\tfrac{21805}{6864}J_4-\tfrac{28035}{9152}J_6\right)\Big].
\end{aligned}
$$

The $QD^2$ sector vanishes in both channels. The cubic part of the invariant is $-24(\lambda_4^{(3)}+\lambda_6^{(3)})$. A full decomposition of $a_5$ finds additional inherited logarithms of degree four in the amplitudes when level four has a log. Their angular degrees are $1,3,5,7$. [Cubic derivation and checks](C5/README.md) · [Exact coefficient data](C5/cubic.json) · [Independent spherical integrals](C5/gaunt_check.json)

**Level-one monopole convention.** The full extremal RN exterior in this gauge has $a_{\rm RN}=1/(1+r)$, hence $U=-1$. If one retains a nonzero $U$ and sets every free tide except $Q$ to zero, the same recursion adds the following term to $\lambda_4$,

$$
U\,\Pi_4\!\left[\frac{12376}{10125}Q^4-\frac{396508}{37125}H_2^2\right].
$$

The $\ell=6$ answer is independent of $U$ for these data. The main formulas use $U=0$ and also give the homogeneous $Q^5$ contribution for any $U$. [Monopole specialization](C5/README.md) · [Independent $U=-1,t=0$ solve](B5/t0_m-1.json)

## Verification and reproduction

- Implementation A substituted the ordinary and logarithmic jet back into its 16 field and staticity equations for arbitrary free multipoles. A separate stereographic curvature and Maxwell calculation gives zero in all ten Einstein equations, four Maxwell equations, six static one-form closure components and four Maxwell Bianchi components, coefficient by coefficient through level five. Deleting only the level-five logs from the pure tide produces nonzero Einstein and Maxwell residuals. [Full solve](A5/full_run.json) · [Independent coordinate residuals](A5/coordinate_residual.json)
- The adjugate calculation recovers the resonant amplitudes using only lower-order fields. The independent sphere integration and a SymPy Cartesian harmonic projection agree identically for every angle and every $t$. The Cartesian computation independently converts between the two covariant bases and determines their ranks and common shape zeros. [All-mode elimination](A5/full_projection_check.json) · [Cartesian computation](quadrupole_covariants.py)
- Implementation B independently solved for symbolic $t$ in the $A_r=0$ gauge. Its harmonic polynomials for $a$ and $F^2$ agree identically with the result above. Substitution of its exported fields, including $r\partial_r\log r=1$, gives zero for all 22 Einstein, Maxwell, staticity and purely electric components through level five as identities in both stereographic variables, $t$, and $\log r$. All higher ordinary resonant $a$-projections are zero. Removing the level-five logs makes 17 components nonzero. In the triaxial $t=0$ solve the no-log linear system is inconsistent. A third curvature evaluation in real coordinates also passed at two rational points off the principal axes. [Symbolic second solve](B5/tsymbolic_m0.json) · [Full residual and deletion control](B5/residual_tsymbolic_m0.json) · [No-log rank test](B5/t0_m0.txt) · [Real-coordinate check](B5/real_chart.json)
- For the cubic terms, the coordinate-field check covers the full polynomial in all independent amplitudes. Two angular projectors agree on every magnetic component. Direct sphere integrals passed 110 component/sector comparisons on generic rational data. Implementation B matched all 110 cubic coefficients in $a$ and all 110 in $F^2$ on the two separately specified families in the cubic calculation. [Cubic program](C5/cubic.py) · [Gaunt-integral check](C5/verify_gaunt.wl) · [Independent B comparison](C5/b_comparison.json)

## Commands and expected outputs

The spin-weighted calculation, stereographic cases and cubic comparisons have separate command tables. Start in [A5](A5/README.md), [B5](B5/README.md) or [C5](C5/README.md) for those entries. The two commands below run in this directory.

| Command | Expected result and stored comparison | Time (s) |
|---|---|---:|
| `python -B quadrupole_covariants.py` | both channels have a two-dimensional covariant basis. `cartesian_quadrupole.json` | 1.1 |
| `wolframscript -file verify_quadrupole.wl` | project lower-order sources at both resonances. `wolfram_quadrupole.json` | 4.3 |

Times are wall seconds. The [smoke-test record](../SMOKE_TESTS.md) lists the individual comparisons.
