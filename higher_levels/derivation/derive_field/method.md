# Symbolic Einstein–Maxwell derivation in affine Gaussian null gauge

The computation operates over the rational function field $\mathbb Q(c)$. It uses the [tensor contractions](../../../non_axisymmetric/implementation_a/gnc.py) directly, without numerical or fitted obstruction data. See [all_m.json](all_m.json). The coordinates, signs and multipole amplitudes are exactly those of implementation A.

## The finite angular and radial calculation

Use a bookkeeping parameter multiplying an initially unrestricted spin-2 multipole $Q$, and use a second parameter to select the part linear in $T$ of degree $j=c-1$ or $j=c+1$. The algebra retains $1,Q,T,Q^2,QT,Q^2T$. On bidegree $(d,e)$, the radial exponent is $d+ce$. The pole variables $Q_i,T_h$ obey

$$
D_+Q_i=(2-i)Q_{i+1},\quad D_-Q_i=-(2+i)Q_{i-1},\qquad
D_+T_h=(j-h)T_{h+1},\quad D_-T_h=-(j+h)T_{h-1}.
$$

The product rules follow by Leibniz. In the residual test a new spin-zero pole variable $s$ also has radial weight one, with $D_\pm s=0$. This lets the same computation retain both $sQT$ and $s^2T$.

All projections used below act on scalars. With $C=-D_-D_+$, projection onto $J$ in a finite list $S$ is

$$
\Pi_J=\prod_{k\in S\setminus\{J\}}\frac{C-k(k+1)}{J(J+1)-k(k+1)}.
$$

For $Q^2,QT,Q^2T$ the lists are respectively $\{0,2,4\}$, $\{j-2,j,j+2\}$, and $\{j-4,j-2,j,j+2,j+4\}$. At a fixed integer spin, omit negative labels. Rotational covariance and inversion parity give these lists, including the spin-zero input whenever it occurs.

Write the seven fields as $(b,a,P_+,P_-,h,\sigma_+,\sigma_-)$, where $g_{vv}=-r^2/b,\ g_{vA}=rP_A/b,\ h=\gamma_{+-},\ \sigma_\pm=\gamma_{\pm\pm}$. The throat values are $(1,1,0,0,2,0,0)$. At grade one the quadrupole is $(0,Q,0,0,8Q,0,0)$, and the monopole is $(-2s,s,0,0,-4s,0,0)$. At grade $T$, $a=T,\ h=0$, and

$$
 b=-2T\quad(j=c-1),\qquad b=\frac{2(c-1)}{c+2}T\quad(j=c+1),\qquad
 P_\pm=\frac{D_\pm b}{c-1},\quad \sigma_\pm=\frac{2D_\pm P_\pm}{c}.
$$

These fields solve all linearized equations.

Let $R_{rr},R_{vr},R_M,R_{\pm\pm}$ denote the coefficients of the lower-jet residuals of the Einstein $rr,vr$, Maxwell (the code's M0), and Einstein $\pm\pm$ equations. With $z$ the radial exponent and $H=J(J+1)$, define

$$
h=\frac{2R_{rr}}{z(z-1)},\qquad U=\frac z2h-R_{vr},\qquad V=\frac z2h-R_M,\qquad
P(z,J)=\begin{pmatrix}
 \frac{z+1}{2}(z+2-H/(z-1))&2(z+1)\\
 -H/(z-1)&H-z(z+1)
\end{pmatrix}.
$$

For a log-free intermediate grade the projected pair solves $P(z,J)(b_J,a_J)^\mathsf T=(\Pi_JU,\Pi_JV)^\mathsf T$. The remaining fields follow from

$$
P_\pm=\frac{D_\pm b}{z-1},\qquad
\sigma_\pm=\frac2z D_\pm P_\pm+\frac{2R_{\pm\pm}}{z(z+1)}.
$$

Apply these equations first to $Q^2$ at $z=2$, then to $QT$ at $z=c+1$. Neither projection list contains a physical root there. The known first-order fields together with these two induced grades determine the cubic source by substitution in the original tensor contractions.

For $n=c+2$ and $L=n\pm1$, the cubic resonant scalar is

$$
p_L=\left.
  \frac{\Pi_L\left(P_{11} V - P_{21}U\right)}
       {\partial_z\det P(z,L)}\right|_{z=n}.
$$

Here $z$ is differentiated at fixed $L$. This follows by applying the adjugate row to the polynomial-in-$\log r$ equations with $z=n+\partial_{\log r}$. Lower-order sources contain no logarithms. Direct factorization gives

$$
\det P(z,J)=-\frac{z+1}{2(z-1)}(z-J-1)(z-J+1)(z+J)(z+J+2).
$$

The slopes at $L=c+1,c+3$ are
$-\frac{(c+3)(2c+3)(2c+5)}{c+1}$ and
$+\frac{(c+3)(2c+5)(2c+7)}{c+1}$, respectively. Both roots are simple. This also excludes $(\log r)^2$ at the first obstruction. The official Wolfram Language evaluator independently returned these determinant factors and slopes from Factor[Det[p]] and Factor[D[Det[p],z]/.j->(c+d)/.z->c+2] for $d=1,3$.

## Extracting arbitrary azimuthal number

In A's basis the output component is $(D_+)^m p_L/L_{\underline m}$, where $x_{\underline k}$ denotes a falling factorial. Specialize the quadrupole to $Q_0=1$ with the other $Q_i=0$, and set $T_m=1$. Exactly the monomials $Q_{-a}Q_{-b}T_{a+b}$, $0\le a\le b\le2$, can survive these operations. Denote their coefficients in $p_L$ by $p_{ab}$. The multinomial theorem and the ladder formulas give

$$
 M_{Lj}(m)
 =\frac{(L-m)_{\underline{L-j}}}{L_{\underline{L-j}}}
 \sum_{0\le a\le b\le2}p_{ab}
 \binom{2+a}{a}\binom{2+b}{b}
 \frac{m_{\underline{a+b}}}{j_{\underline{a+b}}}.
$$

This uses $L\ge j$ for all four entries. For $j\ge4$ every denominator is nonzero. The same scalar specialization with $(D_-)^{|m|}$ gives the same matrix at negative $m$ by reflection in a meridional plane, with the Wigner sign in both input and output. The five nonconstant coefficients per nonzero entry are stored in pole_coefficients.json. Substitution and rational simplification give

$$
\begin{split}
 M_{c+1,c-1}
 &=\frac{-6m^2(c+4)(c^2-m^2)((c+1)^2-m^2)(2c^2+7)}
 {c(c+1)^2(c+2)(2c-1)(2c+1)(2c+3)(2c+5)},\\
 M_{c+1,c+1}
 &=\frac{18m^2(c-1)(c+4)(3c^2+9c+5-5m^2)}
 {(c+1)(c+2)^2(2c+1)(2c+3)(2c+5)^2},\\
 M_{c+3,c-1}&=0,\\
 M_{c+3,c+1}
 &=\frac{-6m^2(c-1)(c+4)((c+2)^2-m^2)((c+3)^2-m^2)(2c^2+12c+25)}
 {(c+1)(c+2)^3(c+3)(2c+3)(2c+5)^2(2c+7)}.
\end{split}
$$

The only potentially exceptional spins from the displayed extraction are $j=1,2,3$. Directly retaining the physically allowed Wigner indices and applying $(D_+)^m$ checks these finitely many cases, including every admissible $m$. More generally the verification does this for all $2\le c\le10$. For $j\ge4$ the intermediate denominators are nonzero radial factors, distinct spectral gaps, or nonresonant determinants. The allowed degrees have inversion parity opposite to the resonances at $z=c+1$. All identities therefore specialize throughout the generic physical range.

## Full tensor equation checks

Run the following from the `higher_levels/` directory.

~~~powershell
python -I derivation/derive_field/all_m.py
python -I derivation/derive_field/check_recurrence.py
~~~

The first command works in $\mathbb Q(c)$, emits the complete pole coefficient table and simplifies the finite angular sum. The second independently reconstructs the ordinary and logarithmic cubic fields in all helicities. It verifies all 16 tensor, Maxwell and staticity equations at the two linear grades, the two induced grades, the cubic log coefficient and the cubic ordinary coefficient. The unlogged resonant data at the final level are set to zero for this residual test. Adding their kernel values gives the general solution. For a log field $Kp$ the extra ordinary source is $P'(n)Kp$ with the corresponding full tensor pencil. The script computes it by the exact centered difference $[P(n+1)-P(n-1)]Kp/2$, valid because this unreduced two-derivative pencil has degree at most two. Its check of the cubic $(\log r)^0$ residual therefore also checks the sign and normalization of the log. Both $sQT$ and $s^2T$ vanish coefficient by coefficient in the generic field calculation.

The part linear in level-$(c+1)$ data cannot contribute at level $c+2$. Its only possible partner has weight one, giving an even-degree obstruction, which parity excludes. The terms involving $s$ have an additional representation-theoretic check. The products $s^2T$ and $sQT$ admit at most one equivariant map per polar target. When the triangle rules permit this map, its values on zonal inputs are nonzero because the zero-magnetic-index Clebsch–Gordan coefficient has even total degree. Coaxial log cancellation forces its multiplier to vanish.
