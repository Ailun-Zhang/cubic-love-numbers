(* D2-invariant witness by spectral projection, and full tensor check of neutral shell.
   Run Get[".../balance_check.wl"] with the official Wolfram Language evaluator. *)
Module[{xyz, xx, yy, zz, norm2, sphereLap, project, reduce, q, o, hh2, hh4,
   lam3, lam5, shifts, coord, rr, tt, th, ph, gg, inv, n, f, m, cf, gam,
   rc, ein, prime, rules, simple, residual, source, maxwell, out},
 xyz = {xx, yy, zz};
 norm2 = xyz.xyz;
 (* Angular Laplacian on the restrictions of Cartesian polynomials to the unit sphere. *)
 sphereLap[g_] := Expand[Sum[
     (KroneckerDelta[i,j] - xyz[[i]] xyz[[j]]) D[g,xyz[[i]],xyz[[j]]],
     {i,3},{j,3}] - 2 Sum[xyz[[i]] D[g,xyz[[i]]],{i,3}]];
 project[g_, top_, ell_] := Fold[
    Function[{a,j}, Expand[(sphereLap[a] + j(j+1) a)/(j(j+1)-ell(ell+1))]],
    g, DeleteCases[Range[Mod[top,2],top,2],ell]];
 reduce[g_] := Last[PolynomialReduce[Expand[g],{norm2-1},xyz]];
 q = (xx^2-yy^2)/2; o = xx yy zz;
 hh2 = project[q^2,4,2]; hh4 = project[q^2,4,4];
 lam3 = project[o (15 hh2/28-55 hh4/126),7,3];
 lam5 = project[o (-57 hh2/22+1235 hh4/396),7,5];
 shifts = {DiagonalMatrix[{1,-1,-1}],DiagonalMatrix[{-1,1,-1}],
           DiagonalMatrix[{-1,-1,1}]};
 (* Q and O are invariant, and the fixed vector representation has dimension zero. *)
 out = <|"fixedVectorDimension" -> Length[NullSpace[Join@@(#-IdentityMatrix[3]& /@ shifts)]],
    "invariance" -> And@@(Function[mat, And@@(Expand[(# /. Thread[xyz -> mat.xyz])-#]===0& /@{q,o})] /@ shifts),
    "quadraticDipole" -> reduce[project[q o,5,1]],
    "lambda3Minus_xyzOver63" -> reduce[lam3-o/63],
    "lambda5MinusExpected" -> reduce[lam5+19 o (xx^2+yy^2-2zz^2)/99],
    "scalarAt111OverSqrt3" -> FullSimplify[-20(lam3+lam5) /.
                                              Thread[xyz -> ConstantArray[1/Sqrt[3],3]]]|>;

 (* Spherical neutral anisotropic material plus the central Coulomb field.
    Coordinates t,R,theta,phi. Keep the angular factor through the Ricci calculation. *)
 coord = {tt,rr,th,ph};
 f = 1-2m[rr]/rr+1/rr^2;
 gg = DiagonalMatrix[{-n[rr]^2,1/f,rr^2,rr^2 Sin[th]^2}];
 inv = Inverse[gg];
 gam = Table[Factor[Sum[inv[[a,d]](D[gg[[d,b]],coord[[c]]] +
                   D[gg[[d,c]],coord[[b]]] - D[gg[[b,c]],coord[[d]]])/2,{d,4}]],
             {a,4},{b,4},{c,4}];
 rc = Table[Factor[Sum[D[gam[[d,a,b]],coord[[d]]] - D[gam[[d,a,d]],coord[[b]]]
     + Sum[gam[[d,a,b]]gam[[e,d,e]]-gam[[e,a,d]]gam[[d,b,e]],{e,4}],{d,4}]],
     {a,4},{b,4}];
 ein = inv.rc-IdentityMatrix[4]Tr[inv.rc]/2;
 prime = (m[rr]/rr^2-1/rr^3)/f;
 rules = {n''[rr] -> n[rr](D[prime,rr]+prime^2),n'[rr]->n[rr]prime};
 (* 8 Pi T^mu_nu, electromagnetic and material. *)
 source = DiagonalMatrix[{-1,-1,1,1}]/rr^4+
          DiagonalMatrix[{-2m'[rr]/rr^2,0,m'[rr]prime/rr,m'[rr]prime/rr}];
 residual = Map[FullSimplify[Factor[#]]&, (ein /. rules)-source,{2}];
 (* R^2 sqrt(f) Phi'/N = 1; static Maxwell current of shell background vanishes. *)
 maxwell = FullSimplify[D[(rr^2 Sqrt[f]/n[rr]) (n[rr]/(rr^2 Sqrt[f])),rr]];
 Join[out,<|"shellEinsteinResidual"->residual,"shellMaxwellResidual"->maxwell|>]
]
