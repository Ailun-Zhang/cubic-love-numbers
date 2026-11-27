(* Evaluate Get[".../verify_identities.wl"] in a Wolfram kernel.
   Generic complex variables in rational identities exclude displayed poles.
   Real radial and angular assumptions enter only where specified below. *)
Module[{lines = {}, check, equal, eye, nil, mat, h, q, delta, gs, gauged,
  om, t, x, a, b, w, s, lam, cap, k, n, i, j, lap, grad, fe, uu, ww, e,
  g11, g12, g21, g22, near, stripped,
  uf, wf, r, zz, uc, wc, stress, kr, kz, rules, root, polar, du, dw, us, ux,
  ws, wx, gap, radialK, angularK, v1, u1, k1, ek, nu, gx, metric, ext,
  ai, bi, den, mj, axes, as, bs, sh, testMajorant, safe, polyH, denom,
  num, mon, res, rho, zeta},
 Catch[
  SetAttributes[check,HoldRest];
  check[name_, pred_] := If[TrueQ[Check[pred,$Failed]], AppendTo[lines, name <> " = True"],
    Throw[Failure["Identity", <|"Check" -> name|>]]];
  equal[left_, right_] := AllTrue[Flatten[{left - right}], Together[#] === 0 &];
  eye = IdentityMatrix[2]; nil = {{0, -2}, {0, 0}};
  mat[hh_, qq_] := {{1+hh qq, -2 hh}, {-2 qq, 1+hh qq}}/(1-hh qq);
  h = 1/w+b; q = w^2 a; delta = 1-h q;
  gs = eye + {{2 w a (w b-1), 2 (a (1+w b)-b)},
              {-2 w^2 a, 2 w a (1+w b)}}/delta;
  check["nilpotent residue, analytic factors, determinant",
    equal[nil.nil, 0 eye] && equal[(eye+nil/w).gs, mat[h,q]] && equal[Det[gs],1]];
  (* The scalar multiple of D_s^-1 below avoids square-root branches. *)
  gauged = DiagonalMatrix[{s,1}].(gs /. w -> s k).DiagonalMatrix[{1/s,1}];
  check["scaled non-background is O(s)",
    equal[Map[Cancel,gauged,{2}] /. s -> 0, eye]];
  om = x+(1+x)/(2 lam)-(1-x)lam/2; t=(1-x)/(1+x);
  check["scaled throat factors and roots",
    equal[1/om, lam/(lam+1)+t lam/(1-t lam)] &&
    equal[om /. lam -> -1,0] && equal[om /. lam -> 1/t,0]];
  near={{k g11,g12},{k^2 g21,k g22}};
  stripped={{k(g11-2b g21),g12+2b(g11-g22)-4b^2 g21},
            {k^2 g21,k(g22+2b g21)}};
  check["complete pole cancellation on the fixed spectral circle",
    equal[om t lam/(1-t lam),(1-x)(1+lam)/2] &&
    equal[(eye+nil b/k).near.(eye-nil b/k),stripped]];
  check["whole-sphere norm constants and extraction margin",
    FullSimplify[Abs[x]+(1+x)/4+1-x<=3 && 3(1-x)/2<=3,-1<=x<=1] &&
    Norm[eye+nil,"Frobenius"]<5/2 && (3(5/23))/(2-5/23)==15/41 && 15/41<4/9];
  cap = 16 ((1-a)^2+b^2)-((1+a)^2+b^2);
  check["cap centre, radius and farthest real point",
    Expand[cap-15 ((a-17/15)^2+b^2-(8/15)^2)] === 0 &&
    (1+17/15)/(8/15) == 4];

  lap[f_] := D[(1-x^2) D[f,x],x];
  grad[f_] := D[f,s]^2 + (1-x^2) D[f,x]^2/s^2;
  fe[f_] := (D[s^2 D[f,s],s]+lap[f])/s^2;
  uu=s (1+e s^n uf[x]); ww=e s^(n+1) wf[x];
  res=Coefficient[Expand[#],e,1]/s^n& /@
    {(uu-ww) fe[uu]-2 grad[uu], (uu-ww) fe[ww]+2 grad[ww]};
  check["both triangular operators and the same-weight coupling",
    TrueQ[FullSimplify[res == {lap[uf[x]]+n(n-1)uf[x]-2wf[x],
      lap[wf[x]]+(n+1)(n+2)wf[x]},s>0 && Element[n,Integers] && n>=1]]];
  check["top angular degree cancels twice",
    FullSimplify[(i+1)(j+1)x^(i+1)x^(j+1)+(1-x^2)D[x^(i+1),x]D[x^(j+1),x]
         == (i+1)(j+1)x^(i+j) &&
      lap[x^(j+1)]+(j+1)(j+2)x^(j+1) == j(j+1)x^(j-1),
      x>0 && Element[{i,j},Integers] && i>=1 && j>=1]];

  uc=uf[r,zz]; wc=wf[r,zz];
  stress[i_,j_] := -2 (D[uc,i] D[wc,j]+D[wc,i] D[uc,j])/(uc-wc)^2;
  kr=r (stress[r,r]-stress[zz,zz]); kz=2r stress[r,zz];
  rules={D[uc,{zz,2}]-> 2 (D[uc,r]^2+D[uc,zz]^2)/(uc-wc)-D[uc,{r,2}]-D[uc,r]/r,
         D[wc,{zz,2}]->-2 (D[wc,r]^2+D[wc,zz]^2)/(uc-wc)-D[wc,{r,2}]-D[wc,r]/r};
  check["Weyl quadrature closed on both scalar equations",
    equal[(D[kz,r]-D[kr,zz]) /. rules,0]];
  root=Sqrt[1-x^2]; rho=s root; zeta=s x;
  polar=Transpose[Inverse[{{D[rho,s],D[rho,x]},{D[zeta,s],D[zeta,x]}}]];
  du=polar.{us,ux}; dw=polar.{ws,wx};
  {radialK,angularK}=Transpose[{{D[rho,s],D[rho,x]},{D[zeta,s],D[zeta,x]}}].
    (-4rho/gap^2 {du[[1]] dw[[1]]-du[[2]] dw[[2]],
                  du[[1]] dw[[2]]+du[[2]] dw[[1]]});
  check["both polar quadratures from the Weyl Jacobian", FullSimplify[
    radialK == -4(1-x^2)/(s gap^2)(s^2 us ws-s x(us wx+ux ws)-(1-x^2)ux wx) &&
    angularK == -4/gap^2(s^2 x us ws+s(1-x^2)(us wx+ux ws)-x(1-x^2)ux wx),
    s>0 && -1<x<1 && gap!=0]];
  v1=a LegendreP[2,x]; u1=a/3-b-v1/3;
  k1=FullSimplify[Cancel[radialK /. {us->1+2s u1,ux->s^2 D[u1,x],
       ws->2s v1,wx->s^2 D[v1,x],gap->s+s^2(u1-v1)}] /. s->0,-1<x<1];
  check["first conformal coefficient and angle-independent time residue",
    equal[k1,4a(1-x^2)] && equal[4(k1-2(u1-v1)),8(a+b)]];
  metric={{-s^2 nu^2,ek,s^2 nu^2 gx,0},{ek,0,-ek gx,0},
    {s^2 nu^2 gx,-ek gx,ek^2/(nu^2(1-x^2))-s^2 nu^2 gx^2,0},
    {0,0,0,(1-x^2)/nu^2}};
  check["ingoing determinant and horizon value", equal[Det[metric],-ek^4/nu^4] &&
    equal[Det[metric /. {s->0,ek->1,gx->0,nu->1/2}],-16]];
  ext[m_] := {-(1+m[[1,1]])/m[[1,2]],-m[[2,1]]/(1+m[[1,1]])};
  mj=(eye+nil).mat[-1+s bi,s ai].(eye+nil);
  axes=ext[mj];
  check["south-axis extraction for arbitrary data",
    equal[axes,{1/(1+s bi),s ai/(1+2s ai)}]];
  check["south-axis poles of both test germs",
    equal[axes[[2]] /. ai->1/(3(1+s/2)), 2s/(6+7s)] &&
    equal[axes[[2]] /. ai->2/(3+s),2s/(3+5s)]];

  polyH=6 w^2+17w+20; denom=-12w^3-39w^2-45w+60;
  den=5(w+4)(3-w)+2w polyH;
  num={{den,-2s polyH(3-w)/w},{-20 w^2(w+4)/s,den}};
  mon=DiagonalMatrix[{s,1}].mat[1/w+6(w+2)/(5(w+4)),2w^2/(3-w)].DiagonalMatrix[{1/s,1}];
  check["rational raw jump, simple extra poles, behavior at infinity",
    equal[num/denom,mon] && Exponent[PolynomialGCD[denom,D[denom,w]],w]==0 &&
    equal[Map[Cancel[# /. w->1/k]&,mon,{2}] /. k->0,{{-1,0},{5/(3s),-1}}]];
  as[k_]:=2/(3-k); bs[k_]:=6(k+2)/(5(4-k)); sh[k_]:=1+k bs[k];
  testMajorant[k_]:=k (14 as[3k] sh[3k]+2bs[3k]+18as[3k])/(1-3k as[3k] sh[3k]);
  safe=1/5000;
  check["explicit admissible data disk and Neumann majorant",
    (1/2)as[1/2]sh[1/2]<1 && 3safe<1/2 && 9testMajorant[safe]<1/24];
  StringRiffle[Join[{$Version},lines,
    {"Upper bound for 9 gamma(1/5000), rounded upward to 12 decimals = " <>
      ToString[NumberForm[N[Ceiling[10^12 9testMajorant[safe]]/10^12],{13,12}]],
     "PASS"}],"\n"]
 ]]
