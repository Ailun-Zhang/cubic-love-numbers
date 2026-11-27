(* Run Get[".../verify_4d.wl"] or wolframscript -file verify_4d.wl.
   The only input from the Frobenius solver is its candidate fields.
   This file builds Christoffel symbols, Ricci, F^2, div(f F) and Box(psi)
   directly from the four-dimensional metric. All coefficients are exact. *)

BeginPackage["TensorCheck`"];
Begin["`Private`"];
ClearAll["TensorCheck`Private`*"];
workDir = DirectoryName[$InputFileName];
raw = Get[FileNameJoin[{workDir, "series.wl"}]];

(* A jet is a list of coefficients of R^0,...,R^order. A coefficient may
   contain tau=log(R). The radial derivative below is d/dy, y=log(R). *)
unit[z_] := Prepend[ConstantArray[0, order], z];
rad[z_] := MapIndexed[(First[#2] - 1) #1 + D[#1, tau] &, z];
dx[z_] := D[z, x];
canonical[e_] := Cancel[Together[Expand[e]]];
norm[z_] := canonical /@ z;
times[u_, v_] := If[u === unit[0] || v === unit[0], unit[0],
   Table[canonical[Sum[u[[i+1]] v[[n-i+1]], {i, 0, n}]], {n, 0, order}]];
times[u_, v_, rest__] := times[times[u, v], rest];
inverse[u_] := Module[{v = unit[1/u[[1]]]},
   Do[v[[n+1]] = canonical[-Sum[u[[i+1]] v[[n-i+1]], {i, 1, n}]/u[[1]]],
      {n, 1, order}]; v];
unitPower[u_, p_] := Module[{z = unit[1], term = unit[1], delta = u-unit[1]},
   If[u[[1]] =!= 1, Throw["Invalid unit series"]];
   Do[term = times[term, delta]; z += Binomial[p, n] term, {n, order}]; norm[z]];
expZero[u_] := Module[{z = unit[1], term = unit[1]},
   If[u[[1]] =!= 0, Throw["Invalid exponential series"]];
   Do[term = times[term, u]/n; z += term, {n, order}]; norm[z]];
readField[rows_] := Module[{z = unit[0]},
   Do[With[{n = row[[1]], l = row[[2]]},
      z[[n+1]] += LegendreP[l, x] (row[[3]] + tau row[[4]])], {row, rows}];
   norm[z]];

(* In coordinates (t,y,x,phi), remove the explicit factor R for every
   lower t index, and its inverse for an upper t index. The resulting
   regular frame has weight-zero equations at the throat. When taking
   partial_y of an unfactored component, restore its explicit power w. *)
covariant[data_, max_] := Block[{order = max}, Module[
   {h = readField[data["H"]], v = readField[data["V"]],
    scalar = readField[data["psi"]], k = readField[data["k"]],
    weight = {1, 0, 0, 0}, q = 1-x^2, invH2, plane, g, gi, vol, z,
    derivative, dg, gamma, ri, em, fup, f2, grad, coupling, slope,
    ein, maxwell, kg, scalarFlux, residuals, ij, names, potential},
   z = unit[0];
   invH2 = unitPower[h, -2];
   plane = times[expZero[2 k], invH2];
   g = {-times[h, h], plane, norm[plane/q], norm[q invH2]};
   gi = inverse /@ g;
   vol = unitPower[-Apply[times, g], 1/2]; (* sqrt(-g)/R *)
   derivative[u_, dir_, w_] := Switch[dir, 2, norm[rad[u]+w u], 3, dx[u], _, z];
   dg[i_, j_, dir_] := If[i == j, derivative[g[[i]], dir, 2 weight[[i]]], z];
   gamma[i_, j_, m_] := gamma[i,j,m] =
      times[gi[[i]], dg[i,j,m]+dg[i,m,j]-dg[j,m,i]]/2;
   ri[i_, j_] := ri[i,j] = norm[
      Sum[derivative[gamma[m,i,j], m, weight[[i]]+weight[[j]]-weight[[m]]]
         -derivative[gamma[m,i,m], j, weight[[i]]], {m, 4}]
      + Sum[times[gamma[m,m,n], gamma[n,i,j]]
           -times[gamma[m,j,n], gamma[n,i,m]], {m, 4}, {n, 4}]];
   potential = {v, z, z, z};
   em[i_, j_] := em[i,j] = derivative[potential[[j]], i, weight[[j]]]
                            - derivative[potential[[i]], j, weight[[i]]];
   fup[i_, j_] := fup[i,j] = times[gi[[i]], gi[[j]], em[i,j]];
   f2 = norm[Sum[times[em[i,j], fup[i,j]], {i, 4}, {j, 4}]];
   grad[i_] := derivative[scalar, i, 0];
   coupling = unit[1] - 2 times[scalar, scalar] + g3 times[scalar, scalar, scalar]
              + g4 times[scalar, scalar, scalar, scalar];
   slope = -4 scalar + 3 g3 times[scalar, scalar] + 4 g4 times[scalar, scalar, scalar];
   ein[i_, j_] := norm[ri[i,j] - 2 times[grad[i], grad[j]]
      - 2 times[coupling, Sum[times[em[i,m], gi[[m]], em[j,m]], {m, 4}]
                          - If[i == j, times[g[[i]], f2]/4, z]]];
   maxwell[j_] := times[inverse[vol],
      Sum[derivative[times[vol, coupling, fup[i,j]], i,
                     1-weight[[i]]-weight[[j]]], {i, 4}]];
   scalarFlux[i_] := times[vol, gi[[i]], grad[i]];
   kg = norm[times[inverse[vol],
         Sum[derivative[scalarFlux[i], i, 1-weight[[i]]], {i, 4}]]
         - times[slope, f2]/4];
   ij = Flatten[Table[{i,j}, {i,4}, {j,i,4}], 1];
   names = {"t", "y", "x", "phi"};
   residuals = AssociationThread[
      ("Einstein " <> names[[First[#]]] <> "," <> names[[Last[#]]] & /@ ij),
      (ein @@ # & /@ ij)];
   residuals = Join[residuals,
      AssociationThread[("Maxwell " <> # & /@ names), Table[maxwell[j], {j,4}]],
      <|"scalar" -> kg|>];
   <|"residuals" -> residuals, "F2" -> f2, "H" -> h, "k" -> k,
     "psi" -> scalar|>
]];

(* Unit-energy ingoing GNC, v_null=t+T, with a round horizon cut.
   Y=R^2 T_R. The eikonal is Y^2+R^2(1-x^2)T_x^2=exp(2k)/H^4.
   The affine tangent is grad(v_null); dx/dR=q T_x/Y,
   dr/dR=exp(2k)/(H^2 Y) on that ray. *)
affine[data_] := Block[{order = 3}, Module[
   {h = data["H"], k = data["k"], f2 = data["F2"], q = 1-x^2,
    y, alpha, t1, t2, t2log, tx, eik, radial, angular, r2, r3, x2, mapped},
   y = times[expZero[k], unitPower[h, -2]];
   alpha = y[[2]]; t1 = y[[3]]; t2log = Coefficient[y[[4]], tau]/2;
   t2 = ((y[[4]] /. tau->0)-t2log)/2;
   If[D[alpha,x] =!= 0, Throw["Angle-dependent first optical coefficient"]];
   tx = {0, D[t1,x], D[t2+t2log tau,x], 0};
   eik = norm[times[y,y] + q times[{0,0,1,0},tx,tx]
        - times[expZero[2 k], unitPower[h,-4]]];
   radial = times[expZero[2 k], unitPower[h,-2], inverse[y]];
   angular = norm[q times[tx, inverse[y]]];
   If[First[angular] =!= 0, Throw["Round-cut geodesic boundary failed"]];
   (* r=R+r2 R^2+r3 R^3; x=X+x2 R^2+O(R^3 logR) on the ray.
      F0=-2 is constant, so x through R^2 suffices for the cubic pullback. *)
   {r2, r3, x2} = {radial[[2]]/2, radial[[3]]/3, angular[[2]]/2};
   If[!FreeQ[{r2,r3,x2},tau] || f2[[1]] =!= -2, Throw["Affine lower orders"]];
   mapped = norm[{f2[[1]], f2[[2]], f2[[3]]-r2 f2[[2]],
      f2[[4]]+x2 D[f2[[2]],x]-2 r2 f2[[3]]+(2 r2^2-r3) f2[[2]]}];
   <|"F2" -> mapped, "eikonal" -> eik, "optical1" -> alpha,
     "r2" -> r2, "r3" -> r3, "x2" -> x2|>
]];

project[p_, l_] := Factor[(2 l+1) Integrate[Expand[p LegendreP[l,x]], {x,-1,1}]/2];
fmt[p_] := ToString[InputForm[p]];
result = Catch[Module[
   {full, aff, res, slope2, log, log2, log4, cases, test, omitted, drop, lines, txt},
   full = covariant[raw, 3]; res = full["residuals"];
   If[!AllTrue[Values[res], # === {0,0,0,0} &],
      Throw[<|"nonzero equations" -> Keys[Select[res,# =!= {0,0,0,0}&]]|>]];
   aff = affine[full];
   If[aff["eikonal"] =!= {0,0,0,0}, Throw[<|"eikonal residual" -> aff["eikonal"]|>]];
   slope2 = project[aff["F2"][[2]], 2];
   log = Coefficient[aff["F2"][[4]], tau];
   {log2, log4} = project[log, #] & /@ {2,4};
   If[Expand[log-log2 LegendreP[2,x]-log4 LegendreP[4,x]] =!= 0 ||
      full["psi"][[2]] =!= s || !FreeQ[Take[aff["F2"],3],tau],
      Throw["Affine projection failed"]];
   (* A fourth-order witness uses an exact coupling and the cubic truncation.
      The omitted fifth Taylor coefficient of f is set to zero only here. *)
   cases = {a->1,b->-2,s->1,g3->0,g4->0};
   test = covariant[raw /. cases, 4] /. cases;
   omitted = Factor[test["residuals"]["Einstein t,t"][[5]] /. x->0];
   If[omitted === 0 || !AllTrue[Values[test["residuals"]],Take[#,4] === {0,0,0,0}&],
      Throw["Fourth-order witness failed"]];
   drop = Map[(ReplacePart[#,4->0]& /@ #)&, raw /. cases];
   drop = covariant[drop, 3] /. cases;
   drop = project[drop["residuals"]["Einstein t,t"][[4]],2];
   If[drop === 0, Throw["Removing logarithms left no cubic defect"]];
   lines = Join[{
      "Independent four-dimensional substitution in (t,y=log R,x,phi).",
      "Pure electric field, R>0, -1<x<1; identities extend to the regular axes.",
      "Exact symbols a,b,s,g3,g4. The t-index powers of R are factored out.",
      "Each row gives residual coefficients at R^{0,1,2,3}, including all log powers."},
      KeyValueMap[(#1 <> "   " <> fmt[#2])&, res],
      {"round-cut null eikonal   " <> fmt[aff["eikonal"]],
       "Y at R^1 = " <> fmt[Factor[aff["optical1"]]],
       "r=R+r2 R^2+r3 R^3+... ; x=X+x2 R^2+O(R^3 log R).",
       "{r2,r3,x2} = " <> fmt[Factor /@ Lookup[aff,{"r2","r3","x2"}]],
       "F^2 at affine r^1, P2 = " <> fmt[slope2],
       "F^2 at affine r^3 log r, {P2,P4} = " <> fmt[{log2,log4}],
       "all remaining log harmonics = 0",
       "ratios against P2 slope times s^2 = " <> fmt[Cancel /@ ({log2,log4}/(slope2 s^2))],
       "Sample a=s=1, b=-2, f=1-2 psi^2: with logs removed, normalized tt residual at R^3 P2 = " <> fmt[drop],
       "With logs included, first omitted normalized tt residual at x=0, R^4 = " <> fmt[omitted],
       "PASS"}];
   txt = StringRiffle[lines,"\n"] <> "\n";
   If[Export[FileNameJoin[{workDir,"four_dimensional_check.txt"}], txt, "Text",
             CharacterEncoding->"UTF-8"] === $Failed, Throw["Output write failed"]];
   Print[txt];
   "PASS"
]];
If[result =!= "PASS",
   Print["Verification failed: ", result];
   If[Length[$ScriptCommandLine] > 0 &&
      ExpandFileName[First[$ScriptCommandLine]] === ExpandFileName[$InputFileName],
      Exit[1]]];
End[];
EndPackage[];
TensorCheck`Private`result
