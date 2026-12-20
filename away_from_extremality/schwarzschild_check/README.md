# Cubic static tidal response of a Schwarzschild black hole

## From worldline coefficients to the horizon

Run `python -B triangle.py` here to reproduce Eqs. (16)–(22) with exact rational arithmetic. The [output](triangle_output.txt) includes the three operator values, the two degree-five contractions, the normalized moments and the tilt derivative. The source for the independent degree-five input is Table I of [Parra-Martinez and Podo](https://arxiv.org/abs/2612.04246).

[worldline.wl](worldline.wl) verifies the operator reduction for general real trace-free inputs and calls [contractions.wl](contractions.wl) for the triangle and tilt. Use `Get["worldline.wl"]` from this directory. The [full driver](../../verify.wl) runs the same calculation along with the charge and near-horizon tests.

## Independent vacuum solution

Independent check of Eq. (S52) and the “Angular dependence” entry in Table S2. The calculation solves the static vacuum equations to third order in a gauge of Regge–Wheeler type and uses none of the code of [`../route_a`](../route_a/README.md) and [`../every_charge`](../every_charge/README.md). It was set up from a written specification that gave the published octupole coefficient as calibration and none of the values to be checked. Those values, the coefficients of $g_2^2g_3$ in the table below, agree with `../every_charge/all_charge_output.txt` and with Eq. (S52) of the Supplemental Material.

The complex octupole calibration gives $L=(1792/1287)g^3$ on $(X+iY)^3$, using $U_1=g(x^3-x)(X+iY)(5Z^2-1)$. This reproduces the value $c=448/1287$ of B. Bucciotti (arXiv:2611.25059). Indeed, $U-U_0=\tfrac12\ln(1+A)$ and the lower-order fields are polynomial, so the conversion of the cubic logarithm gives $\tfrac12 c(2g)^3=4c g^3$. The calibration was obtained before the mixed tides were run.

For the mixed tide $U_1=g_2T_2q+g_3T_3o$, take $q=(3Z^2-1)/2$ in the triangle and common-axis configurations and $q=(X^2-Y^2)/2$ in the half turn. The following entries are the coefficients of $g_2^2g_3$ in $L$. Each multiplies the indicated angular function itself and $T_\ell(x)\ln(x+1)$, with $T_\ell$ monic.

| Applied tides | $\ell=3$ angular function | $\ell=3$ coefficient | $\ell=5$ angular function | $\ell=5$ coefficient |
|---|---|---:|---|---:|
| Triangle | $o=X(X^2-3Y^2)$ | $392/165$ | $o(1-9Z^2)$ | $392/715$ |
| Half turn | $o=XYZ$ | $896/1485$ | $o(1-3Z^2)$ | $-1568/6435$ |
| Common axis | $P_3(Z)$ | $0$ | $P_5(Z)$ | $0$ |

The coefficient of the homogeneous $x^{-\ell-1}$ tail per unit $L$ is **$8/105$ for $\ell=3$** and **$32/10395$ for $\ell=5$**. The common-axis sources are nonzero in both channels. Their projections onto the respective resonant radial functions vanish.

## Static equations and gauge

Write the metric in static reduction form,

$$
ds^2=-e^{2U}dt^2+e^{-2U}\gamma_{ij}dx^i dx^j,\qquad
\frac{\gamma_{ij}dx^i dx^j}{M^2}
=e^{2a}dx^2+s\,e^{2b}\Omega_{AB}(d\theta^A+v^A dx)(d\theta^B+v^B dx),
\qquad s=x^2-1 .
$$

Here $x=r/M-1$ uses the background areal radius, $\Omega$ is the round unit sphere, and $D$ is its connection. The angular metric is conformal to $\Omega$ and the radial shift obeys $D_Av^A=0$. This gives the usual polar Regge–Wheeler conditions at linear order and retains an axial radial–angular metric component at higher orders. Put $u=U-U_0$, so $U_0'=1/s$. The calculation uses $M=1$ in the dimensionless spatial equations. The exterior is $x>1$, with the regular limit taken at $x=1$.

Vacuum implies $R_{ij}[\gamma]=2U_iU_j$ and $\Delta_\gamma U=0$. To project these equations, define

$$
h=\frac{x}{s},\qquad B=h+b'-v^AD_A b,\qquad
W=\frac1s+u'-v^AD_Au,\qquad \Sigma_{AB}=D_{(A}v_{B)} .
$$

The extrinsic curvature of the constant-$x$ spheres is $K^A{}_B=e^{-a}(B\delta^A_B-\Sigma^A{}_B)$. The scalar, radial–angular and Hamiltonian equations used in the solution are

$$
\begin{aligned}
0={}&(\partial_x-v^AD_A)(s e^{2b-a}W)+e^a(\Delta u+D a\cdot D u),\\
0={}&D_A B-BD_Aa+D_B\Sigma^B{}_A+D_B(2b-a)\Sigma^B{}_A+2W D_Au,\\
0={}&s(B^2-W^2)-e^{2a-2b}(1-\Delta b-|Du|^2).
\end{aligned}
$$

The tracefree angular equation is

$$
0=\left[D_A D_Ba+a_Aa_B-2b_{(A}a_{B)}+2u_Au_B\right]^{\rm TF}
-s e^{2b-2a}\left[\Sigma'_{AB}+(2B-a')\Sigma_{AB}\right].
$$

These expressions retain all terms through cubic order. For example, $\Sigma^A{}_B\Sigma^B{}_A$ in the Hamiltonian and the Lie derivative of $\Sigma^A{}_B$ along $v$ first enter at fourth order. The prime denotes $\partial_x$, and angular indices in these formulas use $\Omega$.

For $\lambda=\ell(\ell+1)$, insert all lower-order solutions and denote the resulting order-$k$ sources in the scalar, polar and axial radial–angular, polar tracefree angular, and Hamiltonian equations by $S,J_e,J_o,E,H$. Vector amplitudes are coefficients on the gradient or curl harmonic. The polar tensor amplitude is the coefficient on $(D_AD_B Y)^{\rm TF}$. For $\ell\ge2$, the order-$k$ solution obeys

$$
\begin{aligned}
a_k&=-E,& v_k&=\frac{2J_o}{\lambda-2},&
b_k'&=h a_k-\frac{2u_k}{s}-J_e,\\
\mathcal D_\ell u_k&=F_\ell,&
\mathcal D_\ell u&=(s u')'-\left(\lambda+\frac4s\right)u,&
F_\ell&=a_k'-2h a_k+2J_e-S,\\
b_k&=\frac{2x b_k'-2u_k'-2a_k+H}{\lambda-2}.
\end{aligned}
$$

At first order $a_1=v_1=0$. Per unit tide, the pairs $(u_1,b_1)$ are $(s,-2x)$ for the quadrupole and $(xs,1/5-x^2)$ for the octupole. At second order the polynomial particular solution with zero free $T_\ell$ coefficient is used. For the monopole the radial gauge is fixed by setting its $u_2$ to zero, the integrated scalar flux is held at its background value, and the free term proportional to $x$ in its $b_2$ is set to zero. For the polar dipole in the control its $a_2$ and the integration constant in its $b_2$ are set to zero. The field equations and horizon conditions were checked with these choices.

## Second-order axial metric

Take $z=Z=\cos\theta$, $d=1-z^2$ and $\epsilon^{z\phi}=+1$. Write the coefficient of $g_2g_3$ in the shift as $v_2^A=\epsilon^{AB}D_B\Psi$. In the radial–angular equation the mixed quadratic source includes $2T_2'T_3 qD_Ao+2T_3'T_2 oD_Aq$. Its curl contains the Wronskian $T_2'T_3-T_3'T_2=-s^2$. Since $D_B\Sigma^B{}_A=(2-\lambda)v_A/2$ on a curl harmonic, the axial equation gives

$$
\lambda(\lambda-2)\Psi_\ell=-4s^2[\{q,o\}]_\ell,\qquad
\{q,o\}=\partial_zq\,\partial_\phi o-\partial_\phi q\,\partial_z o .
$$

In real angular functions the two computed potentials are

$$
\begin{aligned}
\frac{\Psi_{\rm triangle}}{s^2}
 &=\frac{z\,d^{3/2}\sin(3\phi)}{10},\\
\frac{\Psi_{\rm half}}{s^2}
 &=\frac{z^2-1/3}{14}
   -\frac{z^4-6z^2/7+3/35}{72}
   +\frac{d^2\cos(4\phi)}{360}.
\end{aligned}
$$

The triangle excites axial $(\ell,|m|)=(4,3)$. The half turn excites $(2,0),(4,0),(4,4)$. The common-axis bracket vanishes, and the single-mode calibration also has zero second-order axial shift. The cubic calculation retains the advection in $B$, $W$ and the scalar flux, the shear term in the radial–angular equation, and the evolution of the shear in the tracefree angular equation.

## Angular projection and radial resonance

The scalar basis is $H_{\ell m}=e^{im\phi}d^{|m|/2}$ times the monic polynomial proportional to $\partial_z^{|m|}P_\ell(z)$. Its gradients, curls and tracefree derivatives give the vector and tensor bases. The code uses $i\epsilon^{AB}D_BH_{\ell m}$ for the axial vector, which keeps its stored amplitudes rational. For the half turn it uses $io$ for the octupole and $i$ times each output function. The phase cancels because the target coefficient is linear in $o$. For example, the positive-$m$ coefficients on $H_{53}$ and $H_{52}$ of the two degree-five output functions in these conventions are $-9/2$ and $-3/4$, respectively.

Azimuthal integration imposes $m=m_1+m_2$. Each surviving test-function contraction has azimuthal number zero and is a polynomial in $z$ of degree at most $\ell_1+\ell_2+\ell$. This follows from the angular-momentum product rule, since the sphere derivatives in the bases commute with rotations. The code integrates the contractions with rational interpolatory weights on $z=k/10$, $-9\le k\le9$. It checks the degree bound $\ell_1+\ell_2+\ell\le18$ for each integral and the exact even moments through degree 18. Odd moments vanish by reflection.

The monic $T_j=sP_j''/\operatorname{lc}(P_j'')$ satisfy $\mathcal D_\ell T_j=[j(j+1)-\lambda]T_j$. Expand the normalized forcing as $F_\ell=\sum_j d_jT_j$. A horizon-regular solution, with the free cubic growing tide set to zero, is

$$
u_{3,\ell}=\sum_{j\ne\ell}\frac{d_jT_j}{j(j+1)-\lambda}+L G_\ell,\qquad
L=\frac{d_\ell}{2\ell+1},\qquad
\mathcal D_\ell G_\ell=(2\ell+1)T_\ell .
$$

To construct $G_\ell$, use $\mathcal D_\ell[T_\ell\ln(x+1)]=T_\ell+2(x-1)T_\ell'$. Matching polynomial coefficients gives $G_\ell=T_\ell\ln(x+1)+R_\ell$, with

$$
R_3=-\frac{(x-1)(15x^2+24x+8)}{15(x+1)},\qquad
R_5=\frac{(x-1)(96+370x-385x^2-1610x^3-945x^4)}{945(x+1)} .
$$

The following polynomials specify the full $U_3$ in every channel of the table via the preceding formula. The amplitude monomial and the stated angular function have been factored out. Here $y=x^2$.

| Configuration | $\ell$ | $F_\ell/(sx)$ | $d_\ell$ |
|---|---:|---|---:|
| Calibration | 3 | $32(8970y^3+14860y^2-15667y+4199)/6435$ | $12544/1287$ |
| Triangle | 3 | $-2(27445y^2-38536y+1827)/825$ | $2744/165$ |
| Triangle | 5 | $2(455y^2+2590y-2304)/975$ | $392/65$ |
| Half turn | 3 | $-4(12760y^2+97y-4579)/2475$ | $6272/1485$ |
| Half turn | 5 | $-4(1820y^2+560y+5329)/2925$ | $-1568/585$ |
| Common axis | 3 | $-8(247082y^2-78785y-11175)/28875$ | $0$ |
| Common axis | 5 | $-16(910y^2-700y+4119)/1365$ | $0$ |

For example, the triangle forcing at $\ell=3$ is $(2744/165)T_3+(151012/3575)T_5-(998/15)T_7$. The two control forcings have support only on $\{T_5,T_7\}$ and $\{T_3,T_7\}$, respectively. A second calculation of each resonant coefficient used associated-Legendre polynomial orthogonality,

$$
d_\ell=\frac{\int_{-1}^1 T_\ell(\xi) F_\ell(\xi)\,d\xi}
              {\int_{-1}^1 T_\ell(\xi)^2\,d\xi}.
$$

This integral is an algebraic projection of polynomials. The radial solution uses the exterior branch of the logarithm.

## Homogeneous decaying amplitude

At infinity the growing radial branch has powers $x^{\ell-2k}$, while the homogeneous decaying branch starts at $x^{-\ell-1}$. These sequences have opposite parity. All nonresonant particular solutions in the formula for $u_{3,\ell}$ are polynomials. Thus, with $t=1/x$, the coefficient sought per unit $L$ is

$$
[t^{\ell+1}]\big[T_\ell(1/t)\ln(1+t)+R_\ell(1/t)\big]
=\begin{cases}8/105 & \ell=3,\\ 32/10395 & \ell=5.\end{cases}
$$

This extraction includes the rational part required for horizon regularity. It also agrees in both cases with the leading coefficient of $sQ_\ell''/\operatorname{lc}(P_\ell'')$ using $Q_0=\tfrac12\ln[(x+1)/(x-1)]$. In that normalization the coefficient is

$$
\frac{(\ell+1)(\ell+2)}{\ell(\ell-1)}
\frac{2^{2\ell}(\ell!)^4}{(2\ell)!(2\ell+1)!}.
$$

## Substitution checks and second-order freedom

The Python calculation substitutes the reconstructed $(u,b,a,v)$ back into the scalar equation, Hamiltonian, both radial–angular projections, both tracefree angular projections, normal–normal Ricci equation, and angular trace Ricci equation. The last two evaluate $R_{\nu\nu}-2(\nu U)^2$ and $q^{AB}(R_{AB}-2U_AU_B)$, where $\nu$ is the unit spatial radial normal and $q_{AB}=s e^{2b}\Omega_{AB}$. The code multiplies equations by regular nonzero factors on $x>1$. All residuals below are identities in $x$ with exact rational coefficients.

| Cubic amplitude | Projected $(\ell,m)$ checked | Residual vector in the eight equations |
|---|---|---|
| Calibration, $g^3$ | $(3,3)$ | $(0,0,0,0,0,0,0,0)$ |
| Triangle, $g_2^2g_3$ | $(3,\pm3),(5,\pm3)$ | $(0,0,0,0,0,0,0,0)$ for each |
| Half turn, $g_2^2g_3$ | $(3,\pm2),(5,\pm2)$ | $(0,0,0,0,0,0,0,0)$ for each |
| Common axis, $g_2^2g_3$ | $(3,0),(5,0)$ | $(0,0,0,0,0,0,0,0)$ for each |

The same equations vanish for all angular modes at the lower orders used by each calculation. The retained second-order monomials are $g^2$ for the calibration and $g_2^2,g_2g_3$ for the mixed tides. Every second-order radial field is polynomial. The cubic fields are regular at $x=1$, and the angular part of $2u-a$ vanishes there, as required for constant surface gravity. The independent Wolfram calculation gives $\mathcal D_\ell u_{3,\ell}-F_\ell=0$ in all seven table entries, and zero mixed axial curl residual in each real configuration.

**Adding second-order growing tides leaves every listed $L$ unchanged.** The field construction was rerun after adding nonzero multiples of $T_\ell$ to every excited second-order polar tide with $\ell\ge2$, together with its linear metric partner. This shifted 3 Fourier entries in the calibration, 6 in the triangle, 6 in the half turn, and 4 in the control. Both signs of $m$ are counted separately.

There is also a coefficient-independent check. A change induced by such an addition is bilinear in two regular linear tides of degrees $p,j$. Their $u$ functions have radial parities $(-1)^p,(-1)^j$, and their $b$ functions have the opposite parities. The bilinear $a$ source is proportional to $T_pT_j$. The term $a'-2ha$, the gradient source $J_e$, and the scalar source in $F_\ell$ all have parity $(-1)^{p+j-1}$. Each is divisible by $s$ after using the linear equations. The polar angular selection rule requires $p+j+\ell$ even, so the forcing has parity opposite to $T_\ell$. Its resonant coefficient vanishes for any amplitude of the added tide.

## Reproduction

The calculation was run with Python 3.12.13 and SymPy 1.14.0. From this directory, the first command runs the calibration followed by the three real configurations, the homogeneous additions, the residual assertions, and the tail checks. The second prints the axial shifts, forcings, radial decompositions, and normalized cubic metric fields. In its output `w` denotes $\ln(x+1)$.

```sh
python -B compute.py --shift-check     # stored as compute_output.txt
python -B compute.py --show-fields
```

The main script assembles the applied harmonics and solves each order. The supporting modules contain the projected Einstein equations, angular contractions, and exact radial inverse. [compute.py](compute.py), [vacuum.py](vacuum.py), [angular.py](angular.py), [radial.py](radial.py).

The Wolfram check takes the seven displayed source polynomials, projects by exact integration, reconstructs the radial solutions, extracts the two Laurent coefficients, and differentiates the real axial potentials on the sphere. With this directory as the Wolfram working directory, run [radial_check.wl](radial_check.wl).

```wolfram
Get[FileNameJoin[{Directory[], "radial_check.wl"}]]
```

The Wolfram check starts from the tabulated radial forcings. The construction of those forcings from the metric and the eight field-equation substitutions are performed by the Python scripts.
