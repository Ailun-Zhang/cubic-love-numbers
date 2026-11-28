(* Local WolframLanguage MCP: Get the absolute path of this file.
   No file writes, no external dependencies. Geodesic-polar quotient gauge.
   s>0, radius and charge 1, N>0, 1-h b>0. *)
Begin["RNExteriorPolarChecks`"];
ClearAll["RNExteriorPolarChecks`*"];
result = Module[{checks = {}, check, x, y, z, s, ell, amp, fast, cc, lapse, pot,
    grad, lap, norm, k, b, dh, n0, dn, dp, j, lapRad, ricSS, ricSA, ricAB,
    coef, bp, chart, met, inv, ch, ric, scalar, ein, formS, traceS, riem,
    ricError, angular, m, aa, px, aList, qmat, div, sing, den, t, tprime,
    a2, a3, by, fy, vol, lap2, g2, residue, expected, rad1, zz2, zz3,
    primitiveA, primitiveB, prim, source, green, kg, aa1, bb1, ff1, gg1, row, target},
  check[name_, value_] := If[TrueQ[value], AppendTo[checks, name <> "  PASS"],
    Throw[{"FAIL", name, value}]];

  (* At a normal-coordinate point, x,y denote h,b. The Laplacians of h,b
     have already been replaced using the proposed two scalar equations. *)
  norm = {{aa[1], aa[2]}, {aa[2], aa[3]}};
  aList = {x,y};
  grad[f_,g_] := (D[f,#]& /@ aList).norm.(D[g,#]& /@ aList);
  lap[f_] := Sum[D[f,aList[[i]],aList[[j]]] norm[[i,j]],{i,2},{j,2}] -
     2 (y aa[1] D[f,x]+x aa[3] D[f,y])/(1-x y);
  lapse = 1/x-y; pot=1/x+y;
  check["Both electrostatic scalar equations after projective transformation",
    Together[{lap[Log[lapse]]-grad[pot,pot]/lapse^2,
              lap[pot]-2 grad[Log[lapse],pot]}]==={0,0}];
  check["All target stress coefficients, including cross normalization",
    Together[2(grad[lapse,lapse]-grad[pot,pot])/lapse^2-8 aa[2]/(1-x y)^2]===0];
  kg=4/(1-x*y)^2;
  (* Hessian cross terms cancel in the divergence. aa1 and bb1 are
     arbitrary components of dh and db in an orbit-orthonormal frame. *)
  row=kg(ff1 bb1+gg1 aa1)+(D[kg,x]aa[1]+D[kg,y]aa[2])bb1+
      (D[kg,x]aa[2]+D[kg,y]aa[3])aa1-(D[kg,x]aa1+D[kg,y]bb1)aa[2];
  target=kg((ff1+2y aa[1]/(1-x*y))bb1+(gg1+2x aa[3]/(1-x*y))aa1);
  check["Harmonic-map stress is divergence-free when both scalar residuals vanish",
    Together[row-target]===0];

  (* Ricci linearized on ds^2+s^2(1+k Y)dOmega^2; the three independent
     components follow by differentiating the second fundamental form and
     the intrinsic 2D Gaussian curvature; these formulas also fix l=1. *)
  j=ell(ell+1); k=8 amp s^(ell-1)/(ell-1); b=amp s^ell;
  dh=fast s^ell-3 amp s^(ell-2)/(2ell-1); n0=s/(1+cc s);
  dn=-n0^2 dh-b; dp=-n0^2 dh+b;
  lapRad[f_] := D[f,{s,2}]+2D[f,s]/s-j f/s^2;
  ricSS=-D[k,{s,2}]-2 D[k,s]/s;
  ricSA=-D[k,s]/2;
  ricAB=((j-2) k-4s D[k,s]-s^2 D[k,{s,2}])/2;
  check["All scalar and orbit Ricci equations for an arbitrary spherical harmonic",
    FullSimplify[{lapRad[b],lapRad[dh]-D[k,s]/s^2+2b/s^4,
      ricSS+8 D[b,s]/s^2,ricSA+4b/s^2,ricAB},
      Assumptions->s>0&&ell>=2]==={0,0,0,0,0}];
  check["Dipolar Ric_ss would require a logarithm of the sphere radius factor",
    Together[-D[8amp Log[s],{s,2}]-2D[8amp Log[s],s]/s+8amp/s^2]===0];
  check["Polar affine potential equals the independently calculated Weyl/GNC profile",
    FullSimplify[dp/s-s^(ell-1)(amp(1+3/((2ell-1)(1+cc s)^2))-
      fast s^2/(1+cc s)^2),Assumptions->s>0]===0];
  qmat={{-(ell+1)/(2ell-1),(ell+1)/(2ell-1)},
        {1/2-9/(2(2ell-1)),1/2+9/(2(2ell-1))}};
  check["Raw amplitude determinant for full RN c=1",
    Together[Det[qmat]+(ell+1)/(2ell-1)]===0];
  check["Comoving advanced cut: the three lowest modes have smooth time integral",
    Table[(Cancel[2dn/n0^3 /. {ell->l,amp->If[l==1,0,7]}]/.s->0),
      {l,3}]==={-2fast,-28cc,-28/5}];

  (* Extract the cross-term directly from the scalar divergence in the
     first-order 3-metric, then test the entire forced dipolar solution. *)
  zz2=LegendreP[2,x]; zz3=LegendreP[3,x];
  by=a2 s^2 zz2+a3 s^3 zz3; fy=1+8a2 s zz2+4a3 s^2 zz3;
  vol=s^2 fy;
  lap2=(D[vol D[by,s],s]+D[(1-x^2)D[by,x],x])/vol;
  g2=D[by,s]^2+(1-x^2)D[by,x]^2/vol;
  residue=Simplify[D[lap2+2(cc+1/s)g2,a2,a3]/.{a2->0,a3->0}];
  expected=-(12s^4+2cc s^5) (3/2 Integrate[x zz2 zz3,{x,-1,1}]);
  rad1=D[expected,{s,2}]+2D[expected,s]/s-2expected/s^2;
  check["Second-order dipole balance in the full RN buffer, direct flux projection",
    Together[rad1+3/2 Integrate[x residue,{x,-1,1}]]===0];

  (* A nonlinear test metric with genuine s-angular cross derivatives and
     off-diagonal angular shear. Compute all the curvature and divergence
     through Christoffels, independently of the radial field equations. *)
  chart={s,x,y}; angular={{1+s(2+x)+s^2y,s(1+x y)},{s(1+x y),2+s(1+y^2)}};
  met=ArrayFlatten[{{{{1}},{{0,0}}},{{{0},{0}},s^2 angular}}];
  inv=Inverse[met]; sing={s->2/3,x->1/7,y->2/5};
  ch[i_,j_,k_] := ch[i,j,k] = Together[Sum[inv[[i,m]](
    D[met[[m,j]],chart[[k]]] +D[met[[m,k]],chart[[j]]]-
    D[met[[j,k]],chart[[m]]])/2,{m,3}]];
  riem[i_,j_,k_,m_] := (D[ch[i,m,j],chart[[k]]]-D[ch[i,k,j],chart[[m]]] +
     Sum[ch[i,k,t]ch[t,m,j]-ch[i,m,t]ch[t,k,j],{t,3}])/.sing;
  ric=Table[Sum[riem[k,i,k,j],{k,3}],{i,3},{j,3}];
  scalar=Tr[(inv/.sing).ric];
  formS={{2,3,-2},{3,7,1},{-2,1,5}}; traceS=Tr[(inv/.sing).formS];
  ein=ric-formS-(met/.sing)(scalar-traceS)/2;
  angular=met[[2;;,2;;]]; m=Inverse[angular];
  ricError=Table[riem[1,i,1,j]-formS[[i,j]]-
    (met[[i,j]]/.sing)(formS[[1,1]]-traceS/2),{i,2,3},{j,2,3}];
  check["Nonlinear radial curvature defect equals the invertible angular Einstein defect",
    ricError===ein[[2;;,2;;]]-(angular/.sing)Tr[(m/.sing).ein[[2;;,2;;]]]];
  k=Together[m.D[angular,s]/2]; bp=s k-IdentityMatrix[2];
  check["Nonlinear shape operator yields both radial shear and radial expansion",
    Together[(-(s D[bp,s]+bp+bp.bp)/s^2)/.sing]===
     (m/.sing).Table[riem[1,i,1,j],{i,2,3},{j,2,3}]];
  px={s^2+x-y,s x+y^2,s y-x^2}; qmat={{px[[1]],px[[2]],px[[3]]},
    {px[[2]],0,0},{px[[3]],0,0}}; den=Sqrt[Det[angular]];
  div[i_] := (Sum[inv[[j,k]](D[qmat[[k,i]],chart[[j]]]-Sum[
      ch[t,j,k]qmat[[t,i]]+ch[t,j,i]qmat[[k,t]],{t,3}]),{j,3},{k,3}])/.sing;
  check["Both radial Bianchi transport equations from direct covariant divergence",
    Simplify[Table[div[i]-(D[den px[[i]],s]/den/.sing),{i,2,3}]]==={0,0}&&
    Simplify[div[1]-((D[den px[[1]],s]+
      Sum[D[den (m.px[[2;;]])[[i]],chart[[i+1]]],{i,2}])/den/.sing)]===0];

  (* Weight-shifting Euler operators and the advanced coordinate. *)
  check["Shifted Poisson indicial polynomials",
    Expand[(z+1)(z+2)-j-(z+1-ell)(z+2+ell)]===0&&
    Expand[(z-1)z-j-(z-1-ell)(z+ell)]===0];
  prim=(s^ell primitiveA[s]-s^(-ell-1)primitiveB[s])/(2ell+1);
  green=D[prim,{s,2}]+2D[prim,s]/s-j prim/s^2;
  check["Weighted Poisson radial Green primitives for an arbitrary source",
    FullSimplify[(green/.{
      primitiveA''[s]->D[s^(1-ell) source[s],s], primitiveA'[s]->s^(1-ell)source[s],
      primitiveB''[s]->D[s^(ell+2)source[s],s],primitiveB'[s]->s^(ell+2)source[s]})==
      source[s],Assumptions->s>0&&ell>=0]];
  check["Simple-root logarithmic inverses on both towers",
    FullSimplify[lapRad[s^ell Log[s]]==(2ell+1)s^(ell-2),
      Assumptions->s>0&&ell>=0]];
  check["Conformal metric at first weight and angle-independent 1/s eikonal residue",
    Together[Normal[Series[(1/(1/s+cc-amp)-amp s^2)^(-2),
        {s,0,-1}]]-(1/s^2+2cc/s)]===0];
  tprime=1/lapse^2-(coef)/(1+Sqrt[1-lapse^4 coef/s^2])*(lapse/s)^2;
  check["Eikonal of the advanced coordinate (rationalized positive root)",
    FullSimplify[lapse^4(tprime^2+coef/s^2)==1,
      Assumptions->x>0&&s>0&&lapse>0&&0<lapse^4 coef/s^2<1]];
  StringRiffle[checks,"\n"]
];
End[];
RNExteriorPolarChecks`result
