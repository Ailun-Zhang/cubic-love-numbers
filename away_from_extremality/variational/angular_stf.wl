(* Angular identities and STF normalizations. Exact symbolic testing with
   a diagonal real quadrupole (two arbitrary parameters) and a fully
   general octupole (seven). Orthogonal covariance covers all real data. *)
Begin["RNAngleAudit`"];
RNScopeStore`RNAngleAudit=$ContextPath;
$ContextPath={"System`"};
ClearAll["RNAngleAudit`*"];
result=Catch[
passes={};
test[res_,tag_] := If[And@@(TrueQ[Expand[#]===0]&/@Flatten[{res}]),AppendTo[passes,tag],Throw[{"FAILED",tag,res}]];
vars={x,y,z}; rr=vars.vars; grad[p_]:=D[p,{vars}];
lap[p_]:=Total[Table[D[p,{i,2}],{i,vars}]];
br[p_,r_]:=Expand[vars.Cross[grad[p],grad[r]]];
j[l_]:=l(l+1);
proj[p_,n_,l_] := Expand[Cancel[Fold[
  Expand[(rr lap[#1]-(j[n]-j[#2])#1)/(j[#2]-j[l])]&,Expand[p],
  DeleteCases[Range[Mod[n,2],n,2],l]]/rr^((n-l)/2)]];
av[p_] := Total[Map[Function[r,If[AllTrue[First[r],EvenQ],
    Last[r] Times@@(Factorial2[First[r]-1])/Factorial2[Total[First[r]]+1],0]],CoefficientRules[Expand[p],vars]]];
q=a(x^2-z^2)+b(y^2-z^2);
basis={x(x^2-3y^2),x(x^2-3z^2),y(y^2-3z^2),y(y^2-3x^2),z(z^2-3x^2),z(z^2-3y^2),x y z};
o={o1,o2,o3,o4,o5,o6,o7}.basis;
test[{lap[q],lap[o]},"input harmonics"];
{h0,h2,h4}=Table[proj[q^2,4,l],{l,0,4,2}];
{m0,m2,m4}=Table[proj[o proj[q^2,4,l],3+l,3],{l,0,4,2}];
{p2,p4}=Table[proj[o proj[q^2,4,l],3+l,5],{l,2,4,2}];
lob=br[q,o]; s2=proj[lob,4,2];s4=proj[lob,4,4];
test[{lob-s4-rr s2,s2-lap[lob]/14},"Poisson bracket harmonic split"];
r2=-proj[br[q,s2],3,3];r4=-proj[br[q,s4],5,3];r5=proj[br[q,s4],5,5];
test[{r2-(72 m0+54 m2-198 m4)/7,r4-(360m0-675m2-220m4)/14,
      r5+54p2-65p4},"complete operator conversion"];
lam5=-57p2/22+1235p4/396;
test[r5-396lam5/19,"obstruction normalization"];
j2sq=Expand[av[s2^2]]; j4sq=Expand[av[s4^2]];
test[{av[o r2]-j2sq,av[o r4]-j4sq},"positive pairings"];
a2=16 v^2(4+v^2)/11025;a4=8(2744+1541 v^2+170 v^4)/1091475;
d3=Expand[a2 r2+a4 r4];d2=Expand[-7/5 (a2 proj[br[o,-s2],4,2]+a4 proj[br[o,-s4],6,2])];
action=Expand[7/2(a2 j2sq+a4 j4sq)];
test[Table[D[action,par]-7av[d3 D[o,par]],{par,{o1,o2,o3,o4,o5,o6,o7}}],"all octupole variations"];
test[Table[D[action,par]-5av[d2 D[q,par]],{par,{a,b}}],"quadrupole variations"];
test[{5av[q d2]-2action,7av[o d3]-2action},"reciprocity"];
tensor[p_,l_]:=Nest[D[#,{vars}]&,p,l];
norm2[x_]:=Flatten[x].Flatten[x];
eq=-tensor[q,2];eo=-tensor[o,3];
eps=Normal[LeviCivitaTensor[3]];
raw2=Table[Sum[eps[[i,k,l]] eq[[k,m]] eo[[l,m,n]],{k,3},{l,3},{m,3}],{i,3},{n,3}];
b2=Expand[(raw2+Transpose[raw2])/2-IdentityMatrix[3] Tr[raw2]/3];
raw4=Sum[eps[[i,jj,kk]] eq[[jj,aa]] eo[[kk,bb,cc]] vars[[i]] vars[[aa]] vars[[bb]] vars[[cc]],
   {i,3},{jj,3},{kk,3},{aa,3},{bb,3},{cc,3}];
b4=tensor[proj[raw4,4,4],4]/24;
test[{s2-vars.b2.vars/7,s4-proj[raw4,4,4]/2},"STF tensors"];
test[{j2sq-2norm2[b2]/735,j4sq-2norm2[b4]/315},"STF norms"];
test[action-a2 norm2[b2]/105-a4 norm2[b4]/45,"charged mixed STF action"];
op1=norm2[eq] norm2[eo];
op2=Sum[eq[[i,jj]] eq[[jj,k]] eo[[i,l,m]] eo[[k,l,m]],{i,3},{jj,3},{k,3},{l,3},{m,3}];
op3=Sum[eq[[i,jj]] eq[[k,l]] eo[[i,k,m]] eo[[jj,l,m]],{i,3},{jj,3},{k,3},{l,3},{m,3}];
op4=Sum[eq[[i,jj]] eq[[k,l]] eo[[i,jj,m]] eo[[k,l,m]],{i,3},{jj,3},{k,3},{l,3},{m,3}];
test[op4+op1/2-2op2-op3,"STF basis identity"];
test[{(action/.v->0)-16/1002375 (18op1-35op2-10op3),
      (action/.v->0)-16/1002375 (13op1-15op2-10op4),
      (action/.v->0)-448/1002375 norm2[b4]},"Letter Eq.7 and PMP Eqs.32,34"];
(* Independent pure octupole calibration of L_G3 with the worldline scalar. *)
octLog[f_]:=Expand[3136/2145 proj[f proj[f^2,6,0],3,3]-588/143 proj[f proj[f^2,6,2],5,3]];
test[octLog[(x+I y)(5z^2-rr)]-1792(x+I y)^3/1287,"Bucciotti mode"];
oact=Expand[7/4 8/105 av[o octLog[o]]];
otetr=Sum[eo[[i,jj,k]]eo[[i,l,m]]eo[[jj,l,n]]eo[[k,m,n]],{i,3},{jj,3},{k,3},{l,3},{m,3},{n,3}];
test[oact-(-16/2413125 norm2[eo]^2+32/289575 otetr)/24,"Bucciotti couplings"];
(* Direct normalized harmonics of PMP Table II. *)
y21=-Sqrt[15/(8Pi)] (x+I y) z;
y31=-Sqrt[21/(64Pi)] (x+I y)(5z^2-rr);
y33=-Sqrt[35/(64Pi)](x+I y)^3;
response21=-448/22275 proj[br[y21,proj[br[y21,y31],4,4]],5,3];
test[response21-16Sqrt[15] y33/(1485Pi),"PMP Eq.19"];
<|"passed"->Length[passes],"checks"->passes|>
];
$ContextPath=RNScopeStore`RNAngleAudit;
End[];
RNAngleAudit`result
