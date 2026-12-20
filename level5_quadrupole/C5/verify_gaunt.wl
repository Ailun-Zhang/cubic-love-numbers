(* Exact sphere-integral verification of the cubic formulas in cubic.json.
   e_lm = exp(i m phi) (1-z^2)^(abs(m)/2) LegendreP[l,z]^(abs(m)),
   where the superscript on the polynomial denotes ordinary differentiation.
   No angular ladders, Wigner recoupling or field-equation code are imported. *)
Begin["LevelFiveCubicGaunt`"];
Clear["LevelFiveCubicGaunt`*"];
dir = DirectoryName[$InputFileName];
coupling = Import[FileNameJoin[{dir, "cubic.json"}], "RawJSON"]["cubic"];
fresh = FileNameJoin[{DirectoryName[dir], "A5", "full_logs.json"}];
archived = FileNameJoin[{DirectoryName[dir, 2], "non_axisymmetric", "implementation_a", "exact_logs.json"}];
logs = Import[If[FileExistsQ[fresh], fresh, archived], "RawJSON"]["5"];
species = <|"U" -> {1,0}, "Q" -> {1,2}, "D" -> {2,1}, "O" -> {2,3},
            "S" -> {3,2}, "T" -> {3,4}|>;
Do[With[{w=First[species[s]], j=Last[species[s]]}, letter[w,j] = s], {s, Keys[species]}];
tag[mon_] := StringJoin@Sort@Flatten[(ConstantArray[letter[#[[1]], #[[2]]], #[[4]]]& /@ mon)];
jl[s_] := Last[species[s]];
conv[l_,m_] := l!/(l+Abs[m])! If[m<0, (-1)^m, 1];
pd[l_, k_] := pd[l,k] = D[LegendreP[l,z], {z, k}];
moment[poly_] := Total[MapIndexed[If[OddQ[First[#2]], 2 #1/First[#2], 0] &,
                                  CoefficientList[poly, z]]];
gaunt[l_,m_,j_,h_,L_] := gaunt[l,m,j,h,L] = With[{v = Abs[m+h]},
  If[v>L, 0, (2L+1)/2 (L-v)!/(L+v)! moment[
    (1-z^2)^((Abs[m]+Abs[h]+v)/2) pd[l,Abs[m]] pd[j,Abs[h]] pd[L,v]]]];
product[l_, f_, j_, g_, L_] := Table[Sum[
    If[Abs[M-m] <= j, f[[l+m+1]] g[[j+M-m+1]] gaunt[l,m,j,M-m,L], 0],
    {m,-l,l}], {M,-L,L}];
coupledTerm[row_, L_, fields_] := Module[{a,b,last,j,c},
  {a,b} = Characters[row["pair"]]; last = row["last"]; j = row["j"]; c = ToExpression[row["c"]];
  c product[j, product[jl[a],fields[a],jl[b],fields[b],j], jl[last],fields[last],L]];
rebuild[L_, group_, fields_] := ConstantArray[0, 2L+1] +
  Total[coupledTerm[#,L,fields]& /@ coupling[ToString[L]][group]["coefficients"]];

(* Independent exact samples in the complexified amplitude space. The
   generic polynomial identity for every amplitude is also tested by cubic.py.
   conv follows from the coefficient of tan(theta/2)^|m| at the north pole. *)
BlockRandom[SeedRandom[812543]; Do[
  With[{w = First[species[s]], j = jl[s]},
    Do[aval[w,j,m] = RandomInteger[{-19,19}]/RandomInteger[{1,11}], {m,-j,j}]],
  {s, Keys[species]}]];
randomField[s_] := With[{w = First[species[s]], j = jl[s]},
                         Table[conv[j,m] aval[w,j,m],{m,-j,j}]];
raw[L_,group_,m_] := With[{row = logs[ToString[L]]["1"][ToString[m]],
                         ordered = StringJoin[Sort[Characters[group]]]},
  conv[L,m] Total[(First[#] (Times@@((aval[#[[1]],#[[2]],#[[3]]]^Last[#])& /@ Last[#])))& /@
             Select[row["terms"], tag[Last[#]] === ordered &]] / row["denominator"]];
groups = {"QQS", "QQT", "QDD", "QDO", "QOO"};
checks = Table[rebuild[L,g,randomField] === Table[raw[L,g,m], {m,-L,L}],
               {L,{4,6}},{g,groups}];
If[!And@@Flatten[checks], Print[checks]; Abort[]];

(* Independent B witness in that code's e_lm normalization. *)
bdata["Q"] = {1/12,0,-1,0,1/12};  (* X^2-Z^2 *)
bdata["S"] = {0,0,0,0,1/3};         (* (X+iY)^2 *)
bdata["T"] = UnitVector[9,5];       (* P4(Z) *)
bdata["D"] = UnitVector[3,2];       (* Z *)
bdata["O"] = {0,0,0,1,0,1/15,0};   (* P3(Z)+Z (X+iY)^2 *)
wmodes[L_,g_] := With[{v = rebuild[L,g,bdata]},
  Association@Table[ToString[m] -> ToString[v[[m+L+1]],InputForm], {m,-L,L}]];
witness = Association@Table[ToString[L] -> Association@Table[
   g -> wmodes[L,g], {g,groups}], {L,{4,6}}];
result = <|"basis" -> "exp(i m phi) (1-z^2)^(abs(m)/2) d^abs(m) P_l(z)",
  "exact_integral_tests" -> checks, "components_compared" -> (9+13)Length[groups],
  "seed" -> 812543, "B_witness_predicted_coefficients" -> witness|>;
Export[FileNameJoin[{dir,"gaunt_check.json"}],result,"RawJSON"];
End[];
LevelFiveCubicGaunt`result
