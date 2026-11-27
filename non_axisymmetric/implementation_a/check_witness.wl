(* Exact S^2 integral for the RN monopole plus (X^2-Y^2)/2 and P_3(Z).
   Input is only the ordinary level-four E_rr, E_vr and Maxwell_r sources
   from the cubic truncation, with the active species retained.
   Run with Get[".../check_witness.wl"] or wolframscript -file check_witness.wl. *)
ClearAll["HorizonTideWitness`Private`*"];
BeginPackage["HorizonTideWitness`"];
Begin["`Private`"];
started = AbsoluteTime[];
root = DirectoryName[$InputFileName];
source = Import[FileNameJoin[{root, "witness_source.json"}], "RawJSON"];
active[w_, l_, m_] := Boole[MemberQ[{{1, 2, 2}, {1, 2, -2}, {2, 3, 0}}, {w, l, m}]] -
  Boole[{w,l,m}==={1,0,0}];
rot[w_, l_, m_] := rot[w, l, m] = Sum[
  Binomial[l-m, i] Binomial[l+m, k] (-1)^k s^(i+k) phase^(i-k) active[w,l,m+i-k],
  {i,0,l-m}, {k,0,l+m}];
term[{num_, factors_}] := num (1+s^2)^(8-Total[(#[[2]] #[[4]])& /@ factors]) *
  (Times@@((rot[#[[1]],#[[2]],#[[3]]]^#[[4]])& /@ factors));
zonal[row_] := Module[{fourier, numerator},
  fourier = Expand[phase^8 Total[term /@ row["terms"]]];
  numerator = Coefficient[fourier,phase,8]/row["denominator"];
  If[Expand[numerator-(numerator/.s->-s)] =!= 0, Abort[]];
  Expand[Sum[Coefficient[numerator,s,2k] ((1-u)/2)^k ((1+u)/2)^(8-k),{k,0,8}]]
];
averages = zonal /@ Lookup[source,{"E11","E01","M1"}];
project[l_Integer] := ((2l+1)/2 Integrate[LegendreP[l,u] #,{u,-1,1}] &) /@ averages;
matrix = {{0,0,-t(t-1)/2,0},{(t+1)(t+2)/2,2(t+1),-t/2,(t+1)/2},
          {0,H-t(t+1),-t/2,1},{H,0,0,t-1}};
det = Factor[Det[matrix]];
adj = Factor /@ ((det Inverse[matrix])[[2]]);
lambda[l_Integer] := Together[-(adj . Append[project[l],0])/D[det,t] /. {t->4,H->l(l+1)}];
amplitudes = lambda /@ {3,5};
invariant = -4(4+1) Total[amplitudes];
If[amplitudes =!= {-1/63,95/693} || invariant =!= -80/33, Abort[]];
result = <|"angular_average_RR_VR_Mr"->(ToString[#,InputForm]& /@ averages),
  "source_L3"->(ToString[#,InputForm]& /@ project[3]),
  "source_L5"->(ToString[#,InputForm]& /@ project[5]),
  "a_log_L3_L5"->(ToString[#,InputForm]& /@ amplitudes),
  "F_squared_at_north"->ToString[invariant,InputForm],
  "seconds"->N[AbsoluteTime[]-started]|>;
Export[FileNameJoin[{root,"wolfram_witness.json"}],result,"RawJSON"];
Print[result];
End[];
EndPackage[];
HorizonTideWitness`Private`result
