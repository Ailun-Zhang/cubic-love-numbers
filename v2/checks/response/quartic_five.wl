(* Variational projection of 2,2,3 on a degree-five test. Uses the
   action density and variational solver in quartic_action.wl.
   No numerical data imported. The third harmonic is an independent test. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"quartic_action.wl"}]];
Begin["RNActionAudit`"];
RNScopeStore`RNActionAudit=$ContextPath;
$ContextPath={"System`"};
catchFive=Catch[
check[AssociationQ[catchResult],"base action tests"];
p5=jet[{d D[LegendreP[5,t],{t,2}]/(20*63/8),-2 D[LegendreP[5,t],t]/(20*63/8),
         y5 D[LegendreP[5,t],t]/(5*63/8),0}];
three=X quad+Y oct+Z5 p5;
crossSource=Expand[(D[l3,#]& /@ vars)/.Thread[vars->three]];
pair5[h_,tag1_,tag2_,l1_,l2_] := atpow[atpow[crossSource,tag1,1],tag2,1]/.
    gg->(jj[l1]+jj[l2]-jj[h])/2;
even5=Table[polar[8,j,{gradPair[j,2,0,2,2],pair5[j,Y,Z5,3,5]}],{j,2,4,2}];
odd5=Table[polar[7,j,{gradPair[j,1,1,2,3],pair5[j,X,Z5,2,5]}],{j,3,5,2}];
newField=X quad+Y p5;
curl5=Expand[2(d wedge[newField[[5]],newField[[2]]]-wedge[2 newField[[2]]+d newField[[4]],newField[[1]]]+
       d wedge[t newField[[3]]+d newField[[6]],newField[[3]]])];
axial5=ri[2curl curl5/(d jj[4] (jj[4]-2))];
plain5=ri[angular[atpow[l4/.Thread[vars->three],Z5,1],2,1]];
contact5=Table[plain5+ri[d ((jj[3]+jj[5]-jj[j]) quad[[3]]^2 oct[[1]] p5[[1]]+
     (12-jj[j]) quad[[1]]^2 oct[[3]] p5[[3]]+
     (jj[j]+jj[5]-jj[3]) quad[[3]] oct[[3]] quad[[1]] p5[[1]]+
     (jj[j]+jj[3]-jj[5]) quad[[3]] p5[[3]] quad[[1]] oct[[1]])],{j,2,4,2}];
(* Associated harmonics of degrees 3,5. Use -(2/7) P5''' for m=3
   so the output angular function is o(1-9cos^2 theta). *)
ass[l_,m_]:=If[{l,m}=={5,3},-2/7,1] D[LegendreP[l,t],{t,m}];
ip[f_,m_]:=ri[(1-t^2)^m f];
norm[m_]:=ip[ass[5,m]^2,m];
he5=Table[ip[ass[3,m] ass[5,m] LegendreP[j,t],m] (2j+1) ri[LegendreP[2,t]^2 LegendreP[j,t]]/
     (2norm[m]),{m,0,3},{j,2,4,2}];
ho5=Table[ip[ass[3,m] ass[j,m] LegendreP[2,t],m] ip[ass[5,m] ass[j,m] LegendreP[2,t],m]/
     (norm[m] ip[ass[j,m]^2,m]),{m,0,3},{j,3,5,2}];
ha5=Table[9 m^2 ip[t^2 ass[3,m] ass[5,m],m]/norm[m],{m,0,3}];
check[zero[(he5-ho5).{1,1}],"angular completeness l=5"];
check[MatrixRank[he5]==2&&Last[ha5]==-9,"angular rank and sign l=5"];
onshell5=Expand[he5.(even5+contact5)+ho5.odd5+ha5 axial5];
dg5=Expand[-(onshell5/.y5->0)/44];
de5=Expand[D[onshell5,y5]/44];
ng5=Factor[(dg5+q de5)/.{x->-q,y->-q}];
ne5=Factor[(q dg5+de5)/.{x->-q,y->-q}];
cg5=Factor[Last[ng5]/9];ce5=Factor[Last[ne5]/9];
check[zero[ng5+ha5 cg5]&&zero[ne5+ha5 ce5],"l=5 projection"];
mapG5=Expand[LinearSolve[he5[[1;;2]],dg5[[1;;2]]]];
mapE5=Expand[LinearSolve[he5[[1;;2]],de5[[1;;2]]]];
check[zero[he5.mapG5-dg5]&&zero[he5.mapE5-de5],"two-operator reconstruction"];
six5=Table[Expand[r],{r,{mapG5/.{x->0,y->0},Coefficient[mapG5,x,2],Coefficient[mapG5,y,1]/x,
    Coefficient[mapE5,y,1]/.x->0,Coefficient[mapE5,x,1],Coefficient[mapE5,x,2]/y}}];
<|"neutralN5"->cg5,"neutralPhi5"->ce5,"modesN5"->ng5,"modesPhi5"->ne5,"sixSeedMaps5"->six5|>
];
$ContextPath=RNScopeStore`RNActionAudit;
End[];
RNActionAudit`catchFive
