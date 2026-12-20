(* Independent action check: two nonaligned degree-two inputs, electric
   and gravitational. Compare against the public seed kernel separately.
   The axial J=1 shift is a Killing frame. Its source must vanish. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"quartic_action.wl"}]];
Begin["RNActionAudit`"];
RNScopeStore`RNActionAudit=$ContextPath;
$ContextPath={"System`"};
catchTwo=Catch[
check[AssociationQ[catchResult],"base action tests"];
gQuad=jet[{d,-2t,0,0}];
eQuad=jet[{0,0,t,0}];
egFields=X gQuad+Y eQuad;
egSrc=Expand[(D[l3,#]& /@ vars)/.Thread[vars->egFields]];
egPair[j_,m_,n_] := angular[egSrc,m,n]/.gg->(12-jj[j])/2;
diagonal=Table[polar[4,j,{egPair[j,2,0],egPair[j,0,2]}],{j,0,4,2}];
off=Table[polar[4,j,{egPair[j,1,1]}],{j,0,4,2}];
egCurl=Expand[2(d wedge[egFields[[5]],egFields[[2]]]-wedge[2 egFields[[2]]+d egFields[[4]],egFields[[1]]]+
       d wedge[t egFields[[3]]+d egFields[[6]],egFields[[3]]])];
check[zero[egCurl],"zero source for Killing-frame shift"];
egPlain=ri[angular[l4/.Thread[vars->egFields],2,2]];
egContact=Table[egPlain+ri[d (6-jj[j]/2) gQuad[[1]]^2 eQuad[[3]]^2],{j,0,4,2}];
esq[m_]:=(1-t^2)^m D[LegendreP[2,t],{t,m}]^2;
egproj[m_,j_]:=If[m>j,0,ri[(1-t^2)^m D[LegendreP[2,t],{t,m}]
      D[LegendreP[j,t],{t,m}] LegendreP[2,t]]^2/
      (ri[esq[m]] ri[(1-t^2)^m D[LegendreP[j,t],{t,m}]^2])];
ep1=Table[ri[esq[m] LegendreP[j,t]](2j+1)ri[LegendreP[2,t]^2 LegendreP[j,t]]/(2ri[esq[m]]),{m,0,2},{j,0,4,2}];
ep2=Table[egproj[m,j],{m,0,2},{j,0,4,2}];
eb=Table[9 m^2 {(4-m^2)/15,(9-m^2)/35},{m,0,2}];
check[MatrixRank[ep1]==3&&zero[(ep1-ep2).{1,1,1}],"complete diagonal tests"];
egAction=Expand[ep1.(diagonal+egContact)+ep2.off];
de2=egAction/10;
check[de2[[1]]==0,"same axis"];
two=LinearSolve[eb[[2;;3]],-de2[[2;;3]]];
check[zero[eb.two+de2],"two bracket channels"];
(* For physical q,e, the charging map gives {g2,e2}=k^4 {q,e}.
   Thus the stationary interaction is k^9 5/2 two.{C1,C3}.
   Examples q=P2(z), e=P2(x) and q=x^2-y^2, e=2xy. *)
examples=5/2 {{0,27/35},{64/75,64/175}}.two;
<|"electricTailPerMode"->de2,"coefficients"->two,"actionExamples"->examples,
  "q2Projection"->DiagonalMatrix[{5,15/4}].examples 2/5|>
];
$ContextPath=RNScopeStore`RNActionAudit;
End[];
RNActionAudit`catchTwo
