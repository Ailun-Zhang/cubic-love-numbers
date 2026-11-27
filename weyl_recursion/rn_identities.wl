(* Evaluate Get["/path/to/rn_identities.wl"]. The returned string is the log.
   Assumptions: M>0, exterior s>0, rho>0 for Weyl equations, N=Exp[U]>0,
   1-a b != 0; smooth axis limits. Spectral examples have s=1, 0<x<1.
   This file uses no data from either Python recursion. *)
(*
  Proof of the local formal statement

  Use dimensionless Weyl radii, s=r/M, x=zeta/r. In the null coordinates
  a=2/(N+Phi), b=(Phi-N)/2, the target line element is 4 da db/(1-ab)^2.
  Its isometry a=h+1, b=q/(1+q) maps RN to h=1/s, q=0. Along q=0 the
  coordinate h is an affine null parameter. Independent q multipoles leave
  this geodesic. A fixed target isometry of a single vacuum Weyl potential
  has rank at most one and cannot generate this two-function sector.
  In particular the harmonic MP and known special distorted solutions do
  not establish the cancellation for both towers.

  Write S=mat[h,q] as defined below. It has unit determinant and
  S=J.Transpose[S].J, J={{0,1},{1,0}}. Its two current equations are
  div(S^-1 grad S)=0 in flat axisymmetric three-space. On the north axis
  prescribe h_A(w)=1/w+sum_l (F_l w^l+B_l w^(l-2)/(2l-1)),
  q_A(w)=sum_l B_l w^l. Multiply all source amplitudes by epsilon.
  At higher orders one may prescribe Laurent-polynomial corrections below.
  Form S_A=mat[h_A,q_A] on w=zeta/M+rho/(2M)(1/t-t).

  For 0<x<1 use |t|=1. Its two roots at w=0 are p=(x+1)/sqrt(1-x^2)
  outside and m=(x-1)/sqrt(1-x^2) inside. With E_12=-1 the only nonzero
  entry of E, the background is I+E/w. Its exterior and interior factors
  are I+E f_- and I+E f_+, where f_-=t/[s(t-m)], f_+=t/[s(p-t)].
  Indeed E^2=0, f_-+f_+=1/w, f_+(0)=0 and f_-(infinity)=1/s.
  On any fixed northern exterior patch the loop and its inverse are regular
  near the circle for sufficiently small amplitudes. Factor the relative loop
  D=(I-E f_-) S_A (I-E f_+)=(I+L)(I+R), with R(0)=0 and L regular outside.
  At order k split D_k-sum_{i=1}^{k-1} L_i R_{k-i} additively. Poles inside
  the circle belong to L, poles outside to R; assign polynomial terms and the
  constant so that R(0)=0 and L is finite at infinity. All coefficients have
  poles only at t=0,m,p,infinity, so partial fractions use only rational
  arithmetic in s,x,sqrt(1-x^2). The analytic small-loop factorization on
  each fixed patch also follows from the implicit function theorem for the
  two bounded Cauchy projections on a Holder loop space about D=I.
  By Aniceto, Camara, Cardoso & Rossello, JHEP 05 (2020) 124, Thm. 6.1,
  the exterior factor at infinity, (I+E/s)(I+L(infinity)), solves the current
  equation. Its reality and J-transpose symmetry follow by reality and
  uniqueness with t -> -1/t. The north-axis limit recovers S_A since w then
  tends uniformly to zeta/M on the circle. The script tests the construction
  against the angular equations through cubic order for two exact x values.

  To track radial weights, scale w by lambda, each amplitude of weight c by
  lambda^(-c). Then h_A scales by lambda^(-1), q_A by lambda. S_A transforms
  by constant diagonal conjugation (diagonal entries lambda^(-1/2),
  lambda^(1/2)). Uniqueness of normalized factors gives this transformation
  for the spacetime S. Thus the h and q coefficients of a source monomial of
  weight W have powers s^(W-1) and s^(W+1), with algebraic angular functions.
  No uniform convergence statement at s=0 is required.

  Induct on amplitude order, first in q and then in h. Once lower coefficients
  are polynomials in x, the angular equation is L_j f=polynomial, with
  L_j=(d/dx)((1-x^2)d/dx)+j(j+1), j=W+1 or W-1. Its ordinary points
  allow analytic continuation and its two endpoint exponents are both zero.
  With analytic forcing the only possible endpoint singularity is logarithmic.
  The algebraic solution therefore extends regularly through both endpoints.
  Self-adjoint projection on P_j now gives zero. Expansion in the Legendre
  basis makes the solution a polynomial plus a free multiple of P_j.
  Given lower orders, add regular north-axis data at this order to set those
  two free multiples arbitrarily. The linear map on this new data is precisely
  the triangular pair of independent linear multipoles, with P_j(1)=1.
  In particular one can impose the zero-free-mode normalization used for the
  polynomial checks, preserving the seed angular selections. The difference
  of two completions at their first differing order solves the log-free
  homogeneous linear system. This proves the vanishing of every forced log
  at every formal order for any finite set of decaying multipoles.

  Ingoing smoothness in the fixed RN normalization

  Set U=log s+u, kappa=O(s), Phi=Phi_H+s+O(s^2). Signed s and angles on the
  horizon two-sphere form a cylinder. A scalar Taylor coefficient in s may
  be any smooth function of x (even in local polar distance at each end).
  The usual parity and degree rules for Cartesian polynomials at a point do
  not restrict this cylinder. For azimuthal period 2 Pi, elementary flatness
  requires kappa=0 on both axes; a smooth coefficient vanishing there contains
  1-x^2. With D=s d/ds, the two exact quadratures in these variables are
  D kappa=(1-x^2)[S_DD-(1-x^2)S_xx-2x S_Dx] and
  kappa_x=x[S_DD-(1-x^2)S_xx]+2(1-x^2)S_Dx. Here
  S_ij=2(h_i q_j+q_i h_j)/(1-hq)^2 with i,j=D or x.
  Every perturbed term in D kappa has positive weight. Its integration
  divides by W. Set the one common axis constant to zero.

  With alpha=[kappa-2u]_(s^1) constant, F0'(r)=s^-2+alpha/s matches the
  two singular terms of e^kappa N^-2, allowing v=t+F0(r). The exact radial
  components are g_vr=N^2 F0' and g_rr=N^2(e^kappa N^-2-F0')
  (e^kappa N^-2+F0'). All factors after cancellation are smooth. The sphere
  metric and Maxwell two-form are smooth since d_angle Phi=O(s^2).
  The singular radial part of the potential is an exact gauge term. For the
  chosen 12-amplitude expansion alpha=2+epsilon(2F_0+8B_2/3), where F_0
  here denotes the fast monopole amplitude. Gaussian null geodesics of the
  smooth ingoing metric with initial dr/dlambda=1 give lambda=r+O(r^2/M)
  and z=lambda/R=s+O(s^2), since R=M+O(r). This argument holds in each
  finite jet, or for actual smooth profiles with controlled remainders.
*)
Catch[Module[{log = {}, check, u, ph, k, rho, zeta, tt, az, vars, met, inv, n,
  gam, ric, f, raised, ef, stress, lap, gd, e1, e2, kr, kz, p, z, s, x, mass,
  aa, bb, la, lb, ga, gb, gc, jlap, jdot, rule, lapse, pot, full, mat, ja, jb,
  chiral, gr, ell, ind, ang, dots, hh, qq, eh, eb, ah, aq, solve, order=3,
  k0, i, y, north, mode, haxis, qaxis, t, w, e, x0, sin0, m, p0, nil,
  fm, fp, minus, plus, gl, left, right, sf, pieces, spacetime, predicted,
  observed, source, project, ttvar, yyvar, rn, radius, atInfinity, fmt,
  amp, dil, normLap, residual, imat, up, pp, uv2, src2, src3, vectors},
  check[label_, expr_] := If[TrueQ[expr], AppendTo[log, label <> "  PASS"],
    Throw["FAILED: " <> label <> "   " <> ToString[expr,InputForm]]];
  fmt[v_] := ToString[v,InputForm];
  u = gr[rho,zeta]; ph = p[rho,zeta]; k = z[rho,zeta]; n = Exp[u];
  vars = {tt,rho,zeta,az};
  met = DiagonalMatrix[{-n^2, Exp[2k]/n^2, Exp[2k]/n^2, rho^2/n^2}];
  inv = Simplify[Inverse[met]];
  gam[i_,j_,l_] := gam[i,j,l] = Simplify[Sum[inv[[i,a]]/2 (
    D[met[[a,j]],vars[[l]]] + D[met[[a,l]],vars[[j]]] -
    D[met[[j,l]],vars[[a]]]),{a,4}]];
  ric[i_,j_] := Sum[D[gam[a,i,j],vars[[a]]] - D[gam[a,i,a],vars[[j]]] +
    Sum[gam[a,i,j] gam[b,a,b] - gam[b,i,a] gam[a,j,b],{b,4}],{a,4}];
  f=Table[D[If[j==1,ph,0],vars[[i]]] - D[If[i==1,ph,0],vars[[j]]],{i,4},{j,4}];
  raised=inv.f.inv;
  ef[i_,j_] := ric[i,j] - 2 ((f.inv.Transpose[f])[[i,j]] -
    met[[i,j]] Total[Flatten[f raised]]/4);
  lap[v_] := D[v,{rho,2}] + D[v,rho]/rho + D[v,{zeta,2}];
  gd[v_,g_] := D[v,rho]D[g,rho]+D[v,zeta]D[g,zeta];
  stress[i_,j_] := D[u,i]D[u,j]-D[ph,i]D[ph,j]/n^2;
  e1=lap[u]-gd[ph,ph]/n^2; e2=lap[ph]-2gd[u,ph];
  kr=rho (stress[rho,rho]-stress[zeta,zeta]); kz=2rho stress[rho,zeta];
  check["4D Einstein tt / Maxwell t", Simplify[{
    ef[1,1]-Exp[4u-2k]e1,
    D[rho Exp[2k-2u]raised[[2,1]],rho]+D[rho Exp[2k-2u]raised[[3,1]],zeta]+
    rho Exp[-2u]e2}]==={0,0}];
  check["4D Einstein rho-rho minus zeta-zeta and rho-zeta", Simplify[{
    ef[2,2]-ef[3,3]-2(D[k,rho]-kr)/rho, ef[2,3]-(D[k,zeta]-kz)/rho}]==={0,0}];
  check["Quadrature curl / source identity", Simplify[
    D[kz,rho]-D[kr,zeta]-2rho(D[u,zeta]e1 - Exp[-2u]D[ph,zeta]e2)]===0];
  check["Quadrature trace / source identity", Simplify[D[kr,rho]+D[kz,zeta]+
    gd[u,u]-gd[ph,ph]/n^2-2rho(D[u,rho]e1-D[ph,rho]e2/n^2)]===0];
  rn=1+mass/radius;
  check["Full RN, outside M>0, s>0", FullSimplify[{
    D[radius^2 D[-Log[rn],radius],radius]/radius^2-rn^2 D[1/rn,radius]^2,
    D[radius^2 rn^2 D[1/rn,radius],radius],D[-Log[rn],radius]^2-rn^2 D[1/rn,radius]^2},
    Assumptions->radius>0&&mass>0]==={0,0,0}];
  (* ga,gb,gc are grad a^2, grad b^2 and grad a dot grad b. *)
  jlap[v_] := D[v,aa]la + D[v,bb]lb + D[v,{aa,2}]ga + D[v,{bb,2}]gb +
    2D[v,aa,bb]gc;
  jdot[v_,g_] := D[v,aa]D[g,aa]ga + D[v,bb]D[g,bb]gb +
    (D[v,aa]D[g,bb]+D[v,bb]D[g,aa])gc;
  rule={la->-2bb ga/(1-aa bb),lb->-2aa gb/(1-aa bb)};
  lapse=1/aa-bb; pot=1/aa+bb;
  check["Projective equations imply original lapse and Maxwell equations",
    Together[{jlap[Log[lapse]]-jdot[pot,pot]/lapse^2,
      jlap[pot]-2jdot[Log[lapse],pot]} /. rule]==={0,0}];
  check["Null target metric and RN shift a=h+1, b=q/(1+q)",
    Together[{(jdot[lapse,lapse]-jdot[pot,pot])/lapse^2-4gc/(1-aa bb)^2,
    jlap[aa+1]+2(bb/(1+bb))jdot[aa+1,aa+1]/(1-(aa+1)bb/(1+bb)),
    jlap[bb/(1+bb)]+2(aa+1)jdot[bb/(1+bb),bb/(1+bb)]/(1-(aa+1)bb/(1+bb))} /. rule]==={0,0,0}];
  ttvar=1/lapse; yyvar=pot-lapse;
  check["Independent unshifted T,Y equations",Together[{
    jlap[yyvar]+ttvar jdot[yyvar,yyvar],
    jlap[ttvar]-2ttvar jdot[ttvar,yyvar]+ttvar^3 jdot[yyvar,yyvar]} /. rule]==={0,0}];
  mat[a_,b_]:={{1+a b,-a},{-4b,1+a b}}/(1-a b);
  full=mat[aa,bb]; ja=Simplify[Inverse[full].D[full,aa]]; jb=Simplify[Inverse[full].D[full,bb]];
  chiral=ja la+jb lb+D[ja,aa]ga+D[jb,bb]gb+(D[ja,bb]+D[jb,aa])gc;
  check["SL(2,R) determinant and conserved chiral current",Factor[Det[full]]===1 &&
    Map[Together,chiral /. rule,{2}]===ConstantArray[0,{2,2}]];
  ind=y(y+1)-ell(ell+1);
  check["Indicial determinant, U and relative Phi",Expand[Det[{{ind+2,-2(y+1)},
    {-2y,ind}}]-(y-ell-1)(y-ell+1)(y+ell)(y+ell+2)]===0];
  check["Full linear slow-tower radial equation",Factor[
    ((ell-2)(ell-1)-ell(ell+1))/(2ell-1)+2]===0];
  check["Lin. kappa endpoints, primitive and c=1 balance",And@@Table[
    FullSimplify[D[4ell/(2ell-1)(LegendreP[ell-2,x]-LegendreP[ell,x]),x]
      +4ell LegendreP[ell-1,x]]===0,{ell,2,8}] &&
    Simplify[4(1-x^2)+8LegendreP[2,x]/3]===8/3];
  (* Third-order independent construction. Use linear north-axis data with zero
     higher-order axis coefficients, including any regular homogeneous corrections
     needed to attain those values. This convention differs from rn_tides.py. *)
  ang[j_,v_] := Expand[j(j+1)v+D[(1-x^2)D[v,x],x]];
  dots[j_,l_,v_,g_] := j l v g+(1-x^2)D[v,x]D[g,x];
  project[v_,l_] := (2l+1)Integrate[Expand[v LegendreP[l,x]],{x,-1,1}]/2;
  (* Direct leading s^3 audit in the original U and relative Phi equations.
     For a pure B2 seed set amp=epsilon*s. Positive RN descendants have
     strictly higher radial weight. The unshifted Python solver includes them. *)
  dil[v_] := amp D[v,amp];
  normLap[v_] := dil[dil[v]]+dil[v]+D[(1-x^2)D[v,x],x];
  residual[u0_,p1_,j_] := Coefficient[Expand[#],amp,j]& /@ {
    1+normLap[u0]-Sum[(-2u0)^i/i!,{i,0,j}] ((1+p1+dil[p1])^2+(1-x^2)D[p1,x]^2),
    normLap[p1]-2(dil[u0](1+p1+dil[p1])+(1-x^2)D[u0,x]D[p1,x])};
  imat[c_,l_] := With[{d=c(c+1)-l(l+1)},{{d+2,-2(c+1)},{-2c,d}}];
  up=-4amp LegendreP[2,x]/3; pp=2amp LegendreP[2,x]/3;
  src2=-residual[up,pp,2];
  uv2=Total[Table[LinearSolve[imat[2,l],project[#,l]& /@ src2] LegendreP[l,x],{l,{0,2,4}}]];
  up+=amp^2 uv2[[1]]; pp+=amp^2 uv2[[2]];
  check["B2^2 original lapse-potential residual",residual[up,pp,2]==={0,0}];
  src3=-residual[up,pp,3]; vectors=Table[project[#,l]& /@ src3,{l,{2,4}}];
  check["B2^3 original equations, both exact Fredholm tests",
    {3,4}.vectors[[1]]==0 && {1,-1}.vectors[[2]]==0 && FreeQ[Flatten[vectors],0]];
  AppendTo[log,"  RHS at (L,n)=(2,3),(4,3): "<>fmt[vectors]<>
    " with left null vectors (3,4),(1,-1)"];
  solve[j_,v_,north_] := Module[{part,degree=Max[0,Exponent[v,x]]},
    If[project[v,j]=!=0,Throw["nonzero angular obstruction"]];
    part=Sum[If[l==j,0,project[v,l]LegendreP[l,x]/(j(j+1)-l(l+1))],{l,0,degree}];
    Expand[part+(north-(part /. x->1))LegendreP[j,x]]];
  hh[0]=1; qq[0]=0; eh[0]=-2; eb[0]=0;
  Do[
    eb[k0]=Expand[Sum[qq[i]ang[k0-i+1,qq[k0-i]]-
      2dots[i+1,k0-i+1,qq[i],qq[k0-i]],{i,1,k0-1}]];
    aq=Expand[Sum[hh[i]eb[k0-i],{i,0,k0-1}]];
    qq[k0]=solve[k0+1,aq,If[k0==1,1,0]];
    ah=Expand[Sum[qq[i]eh[k0-i],{i,1,k0}]];
    hh[k0]=solve[k0-1,ah,If[k0==1,1/3,0]];
    If[Expand[ang[k0-1,hh[k0]]-ah]=!=0||Expand[ang[k0+1,qq[k0]]-aq]=!=0,
      Throw["angular field substitution failed"]];
    eh[k0]=Expand[Sum[hh[i]ang[k0-i-1,hh[k0-i]]-
      2dots[i-1,k0-i-1,hh[i],hh[k0-i]],{i,0,k0}]],{k0,1,order}];
  AppendTo[log,"Cubic Legendre recursion with independently specified north-axis data  PASS"];
  (* M(w)=M_- M_+, M_+(0)=I. Rational partial-fraction split on |t|=1. *)
  nil={{0,-1},{0,0}};
  atInfinity[expr_] := Module[{f0=Cancel[expr],num,den,deg},
    num=Numerator[f0]; den=Denominator[f0]; deg=Exponent[den,t];
    If[Exponent[num,t]>deg,Throw["exterior factor diverges at infinity"]];
    Coefficient[num,t,deg]/Coefficient[den,t,deg]];
  sf[expr_] := Module[{terms,reg,inner},
    (* Explicit list construction also handles a single rational summand. *)
    pieces=Apart[Cancel[expr],t];
    terms=If[Head[pieces]===Plus,List@@pieces,{pieces}];
    reg=Total[Select[terms,Function[v, (Denominator[v]/.t->0)=!=0 &&
      (Denominator[v]/.t->m)=!=0]]];
    inner=Cancel[reg-(reg/.t->0)];
    {Cancel[expr-inner],inner}];
  Do[
    sin0=Sqrt[1-x0^2]; m=(x0-1)/sin0; p0=(x0+1)/sin0;
    w=x0+sin0(1/t-t)/2;
    fm=t/(t-m); fp=t/(p0-t);
    check["Pole split at x="<>fmt[x0],Together[fm+fp-1/w]===0];
    minus=IdentityMatrix[2]+fm nil; plus=IdentityMatrix[2]+fp nil;
    haxis=1/w+e/3; qaxis=e w^2;
    Do[gl[k0]=Map[Cancel,(IdentityMatrix[2]-fm nil).
      Map[SeriesCoefficient[#,{e,0,k0}]&,mat[haxis,qaxis],{2}].
      (IdentityMatrix[2]-fp nil),{2}],{k0,1,order}];
    Do[source=gl[k0]-Sum[left[i].right[k0-i],{i,1,k0-1}];
      left[k0]=Map[First[sf[#]]&,source,{2}]; right[k0]=Map[Last[sf[#]]&,source,{2}];
      If[Map[Cancel,source-left[k0]-right[k0],{2}]=!=ConstantArray[0,{2,2}],
        Throw["factor residual"]];
      ,{k0,1,order}];
    observed=Table[(IdentityMatrix[2]+nil).Map[atInfinity,left[i],{2}],{i,1,order}];
    spacetime=mat[Sum[hh[i]e^i,{i,0,order}],Sum[qq[i]e^i,{i,0,order}]] /. x->x0;
    predicted=Table[Map[SeriesCoefficient[#,{e,0,i}]&,spacetime,{2}],{i,1,order}];
    check["WH reconstruction vs Legendre PDE, orders 1..3, x="<>fmt[x0],observed===predicted];
    AppendTo[log,"  cubic matrix = "<>fmt[Last[observed]]],
    {x0,{3/5,5/13}}];
  StringRiffle[log,"\n"]
]]
