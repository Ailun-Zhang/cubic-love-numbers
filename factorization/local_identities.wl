(* Independent algebra in the conventions of the factorization proof. Get[this file]
   returns the transcript and throws a Failure on the first failed identity.
   s>0, rho>0, -1<x<1. Spectral calculations are rational identities away
   from their displayed divisors, then identities of formal Laurent series. *)
Module[{lines = {}, check, rho, zz, tau, s, x, z, y, d, k, a, b, q, h,
  eye, nil, raw, seedIn, seedOut, num, den, curve, vR, vZ, lap, norm,
  n, e, hh, qq, op, lp, uq, uh, fss, fsx, fxx, jac, tensor, kr, kz, ks, kx,
  h1, q1, nu0, nu1, kap1, at, residue, cminus, gx, nu, kap, metric,
  horizon, r, f1, rp, rm, mat, dh, dq, current, pot, phi, gu, gp, stress,
  krho, kzeta, axisLap, ew, em},
 check[name_, expr_] := If[TrueQ[expr], AppendTo[lines, name <> " = True"],
   Throw[Failure["Identity", <|"Name" -> name, "Result" -> expr|>]]];
 curve = zz + rho (1-tau^2)/(2 tau);
 vR = tau (1-tau^2)/(rho (1+tau^2));
 vZ = 2 tau^2/(rho (1+tau^2));
 check["D W (both components)", Together /@
    {D[curve,rho]+vR D[curve,tau], D[curve,zz]+vZ D[curve,tau]} == {0,0}];
 rp = (zz+s)/rho; rm = (zz-s)/rho;
 check["circular residues at m and p", Simplify[{
   -2/(rho (rm-rp)), -2/(rho (rp-rm))} == {1/s,-1/s}]];

 d = 1-x^2;
 z = (1-x)/2;
 k = x-y+z (1-z)/y;
 a = y+z;
 check["spectral identity K y = A(1-A)", Together[k y-a (1-a)] == 0];
 eye = IdentityMatrix[2]; nil = {{0,-2},{0,0}};
 seedIn = eye+nil a/k; seedOut = eye+nil (1-a)/k;
 h = 1+b; den = 1-h q;
 raw = {{1+h q, -2 h/k}, {-2 k q, 1+h q}}/den;
 num = {{1+h q-4(1-a)q, (-2 b+2 ((2a-1)^2+b) q)/k},
        {-2 k q, 1+h q-4a q}};
 check["seed factorization", Simplify[seedOut.seedIn == eye+nil/k]];
 check["cleared jump derived from original monodromy",
    Map[Together, den Inverse[seedOut].raw.Inverse[seedIn]-num, {2}] == 0 eye];
 mat = {{1+hh qq,-2hh},{-2qq,1+hh qq}}/(1-hh qq);
 current = Inverse[mat].(D[mat,hh]dh + D[mat,qq]dq);
 check["target stress from the matrix current",
   Together[Tr[current.current]-8dh dq/(1-hh qq)^2] == 0];

 gu = {D[pot[rho,zz],rho],D[pot[rho,zz],zz]};
 gp = {D[phi[rho,zz],rho],D[phi[rho,zz],zz]};
 stress = Outer[Times,gu,gu]-Exp[-2pot[rho,zz]]Outer[Times,gp,gp];
 krho = rho (stress[[1,1]]-stress[[2,2]]); kzeta = 2rho stress[[1,2]];
 axisLap[v_] := D[v,{rho,2}]+D[v,rho]/rho+D[v,{zz,2}];
 ew = axisLap[pot[rho,zz]]-Exp[-2pot[rho,zz]] gp.gp;
 em = axisLap[phi[rho,zz]]-2 gu.gp;
 check["off-shell Weyl closure identity",
   Simplify[D[kzeta,rho]-D[krho,zz]-2rho(gu[[2]]ew-Exp[-2pot[rho,zz]]gp[[2]]em)] == 0];

 lap[v_] := D[s^2 D[v,s],s]/s^2 + D[d D[v,x],x]/s^2;
 norm[v_] := D[v,s]^2+d D[v,x]^2/s^2;
 op[j_,v_] := D[d D[v,x],x]+j (j+1)v;
 hh = 1/s + e s^(n-1) uh[x]; qq = e s^(n+1) uq[x];
 lp = FullSimplify[{
    D[(1-hh qq)lap[hh]+2 qq norm[hh],e]/s^(n-3),
    D[(1-hh qq)lap[qq]+2 hh norm[qq],e]/s^(n-1)} /. e->0,
    Assumptions->s>0 && Element[n,Integers] && n>=1];
 check["triangular angular operators", Simplify[lp ==
    {op[n-1,uh[x]]+2 uq[x],op[n+1,uq[x]]}]];
 check["separation of angular eigenvalues", Expand[n(n-1)-(n+1)(n+2)] == -4n-2];

 jac = {{Sqrt[d],-x Sqrt[d]/s},{x,d/s}};
 tensor = jac.{{fss,fsx},{fsx,fxx}}.Transpose[jac];
 kr = s Sqrt[d](tensor[[1,1]]-tensor[[2,2]]);
 kz = 2s Sqrt[d] tensor[[1,2]];
 ks = Sqrt[d]kr+x kz; kx = -s x kr/Sqrt[d]+s kz;
 check["both polar quadratures", FullSimplify[{
   ks - s d (fss - d fxx/s^2-2 x fsx/s),
   kx - x (s^2 fss-d fxx)-2s d fsx} == {0,0},
   Assumptions->s>0 && -1<x<1]];

 (* a=q quadrupole north value, b=h constant north value *)
 Clear[a]; q1 = a LegendreP[2,x]; h1 = b+a (LegendreP[2,x]-1)/3;
 check["weight-one h,q and north values", Simplify[
   {op[0,h1]+2q1,op[2,q1],h1/.x->1,q1/.x->1} == {0,0,b,a}]];
 kap1 = 4a d;
 (* At this order u=s+O(e), w=e s^2 q1, (u-w)^2=s^2+O(e). *)
 check["weight-one integrated kappa", FullSimplify[({
   ks, kx} /. {fss->-8q1/s,fsx->-2D[q1,x],fxx->0})
   == {kap1,s D[kap1,x]},Assumptions->s>0 && -1<x<1]];
 nu0 = 1/2; nu1 = -(h1+q1)/2;
 cminus = Expand[kap1/nu0^2-2nu1/nu0^3];
 check["tortoise residue", Simplify[cminus == 8(a+b)]];
 at = s/2+s^2 (q1-h1)/2;
 residue = Residue[at (4/s^2+cminus/s), {s,0}];
 check["Maxwell radial gauge residue", residue == 2];

 metric = {{-s^2 nu^2,Exp[kap],s^2 nu^2 gx,0},
           {Exp[kap],0,-Exp[kap] gx,0},
           {s^2 nu^2 gx,-Exp[kap] gx,Exp[2kap]/(nu^2 d)-s^2 nu^2 gx^2,0},
           {0,0,0,d/nu^2}};
 check["full ingoing determinant", Factor[Det[metric]] == -Exp[4kap]/nu^4];
 horizon = metric /. {s->0,gx->0,kap->0,nu->nu0};
 check["horizon determinant (v,s,x,phi)", Simplify[Det[horizon]] == -16];
 f1 = SeriesCoefficient[-s^2 (nu0+s nu1)^2 /. s->r-kap1 r^2/2, {r,0,3}];
 check["affine GNC F1 in this normalization", Simplify[f1 == nu0^4 cminus]];
 StringRiffle[Join[{"Wolfram Language " <> $Version},lines,{
   "c[-1] = 8(a2+b0); gauge residue = 2; det(g at s=0) = -16",
   "PASS"}], "\n"]
]
