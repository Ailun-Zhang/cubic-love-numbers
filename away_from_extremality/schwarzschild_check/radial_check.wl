(* Run Get[".../radial_check.wl"] in Wolfram Language.
   All entries in sources are normalized Einstein forcings F/(x (x^2-1))
   from compute.py --show-fields. This second backend uses integral projection. *)
Module[{x, y, t, z, ph, s, sources, tide, op, moment, makeG, g, tail,
        angularLaplacian, bracket, axialCheck, triQ, triO, triPsi,
        halfQ, halfO, halfPsi, radialRows, universal, axial, k, ck},
  s = x^2-1;
  sources = {
    {"calibration", 3, 32 (8970 y^3+14860 y^2-15667 y+4199)/6435},
    {"triangle", 3, -2 (27445 y^2-38536 y+1827)/825},
    {"triangle", 5, 2 (455 y^2+2590 y-2304)/975},
    {"half", 3, -4 (12760 y^2+97 y-4579)/2475},
    {"half", 5, -4 (1820 y^2+560 y+5329)/2925},
    {"control", 3, -8 (247082 y^2-78785 y-11175)/28875},
    {"control", 5, -16 (910 y^2-700 y+4119)/1365}
  };
  tide[j_] := With[{p = D[LegendreP[j,x], {x,2}]},
    Expand[s p/Coefficient[p, x, j-2]]];
  op[j_, u_] := Together[D[s D[u,x],x]-(j (j+1)+4/s) u];
  moment[f_, j_] := Integrate[Expand[f tide[j]], {x,-1,1}] /
                     Integrate[Expand[tide[j]^2], {x,-1,1}];
  makeG[j_] := Module[{unknown = Array[ck,j], r, u, eq},
    r = (x-1)/(x+1) Sum[unknown[[k+1]] x^k, {k,0,j-1}];
    u = tide[j] Log[x+1]+r;
    eq = CoefficientList[Numerator[Together[op[j,u]-(2 j+1) tide[j]]],x];
    u /. First[Solve[Thread[eq==0],unknown]]
  ];
  g[3] = makeG[3]; g[5] = makeG[5];
  tail[j_] := Module[{r = Together[g[j]-tide[j] Log[x+1]]},
    SeriesCoefficient[(tide[j] /. x->1/t) Log[1+t] + (r /. x->1/t),{t,0,j+1}]
  ];
  radialRows = Table[Module[{name, l, p, f, coeff, u},
    {name,l,p} = row; f = Expand[s x (p /. y->x^2)];
    coeff = moment[f,l]/(2l+1);
    u = coeff g[l]+Total[Table[
      If[j==l, 0, moment[f,j] tide[j]/(j (j+1)-l (l+1))], {j,2,Exponent[f,x]}]];
    {name,l,coeff,Together[op[l,u]-f]}], {row,sources}];
  universal = Table[{j, Together[op[j,g[j]]-(2j+1) tide[j]], tail[j]}, {j,{3,5}}];

  angularLaplacian[u_] := D[(1-z^2) D[u,z],z]+D[u,{ph,2}]/(1-z^2);
  bracket[a_,b_] := D[a,z] D[b,ph]-D[a,ph] D[b,z];
  axialCheck[a_,b_,psi_] := FullSimplify[
    angularLaplacian[angularLaplacian[psi]+2psi]+4 bracket[a,b],
    Assumptions -> -1<z<1 && Element[ph,Reals]];
  triQ = (3z^2-1)/2; triO = (1-z^2)^(3/2) Cos[3ph];
  triPsi = z (1-z^2)^(3/2) Sin[3ph]/10;
  halfQ = (1-z^2) Cos[2ph]/2; halfO = z (1-z^2) Sin[2ph]/2;
  halfPsi = (z^2-1/3)/14-(z^4-6z^2/7+3/35)/72+(1-z^2)^2 Cos[4ph]/360;
  axial = {axialCheck[triQ,triO,triPsi], axialCheck[halfQ,halfO,halfPsi],
           axialCheck[triQ,LegendreP[3,z],0]};
  <|"case, l, L, radial residual" -> radialRows,
    "l, unit-log radial residual, decay ratio" -> universal,
    "mixed axial curl residuals in case order" -> axial|>
]
