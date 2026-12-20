(* Independent input from Parra-Martinez and Podo, arXiv:2612.04246v1, Table I
   and Appendix D. Geometrized mass M=1. Real static gravitational tides.
   The STF test tensor uses the positive fifth derivative; applied tides
   use the negative derivatives of the growing lapse. Repeated indices
   are contracted with the three-dimensional Euclidean metric. *)
BeginPackage["RNOperatorCheck`"];
Begin["`Private`"];
ClearAll["RNOperatorCheck`Private`*"];
v={x,y,u};r2=v.v;
q=(3u^2-r2)/2;
x3=x(15u^2-3r2)/2;
x5=x(315u^4-210u^2 r2+15r2^2)/8;
o=x^3-3 x y^2;o5=o(r2-9u^2);
nm[n_]:=If[EvenQ[n],(n-1)!!,0];
av[p_]:=Total[Function[rule,rule[[2]]Times@@(nm/@rule[[1]])/(Total[rule[[1]]]+1)!!]/@CoefficientRules[Expand[p],v]];
op[qq_,oo_,test5_]:=Module[{a,b,t,j1,j2,contract,d5,log5},
 a=-D[qq,{v,2}];b=-D[oo,{v,3}];t=D[test5,{v,5}];
 If[!And@@(TrueQ[#==0]&/@Flatten[{Tr[a],Sum[b[[i,i]],{i,3}],Sum[t[[i,i]],{i,3}]}]),Return[$Failed]];
 j1=Sum[(a.a)[[i,j]]Flatten[t[[i,j]]].Flatten[b],{i,3},{j,3}];
 j2=Sum[a[[i,j]]a[[k,l]]Flatten[t[[i,j,k]]].Flatten[b[[l]]],{i,3},{j,3},{k,3},{l,3}];
 contract=128(-4j1+5j2)/1290056625;
 d5=-contract/(11av[test5^2]);
 log5=1833975/448 d5;
 {j1,j2,contract,av[test5^2],d5,log5}];
tri=op[q,o,o5];slope=op[q,x3,x5];
out=<|"Triangle"->tri,"Tilt"->slope,"Checks"->{tri[[-1]]-76/11,slope[[-1]]+304/231,slope[[-2]]+1024/3185325}|>;
End[];
EndPackage[];
RNOperatorCheck`Private`out
