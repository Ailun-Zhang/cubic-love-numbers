(* Static throat, positive unit charge. t>1 and d=t^2-1. The small
   parameter w is only for linearizing the fields. Angular derivative
   identities are used off the polar axes. A prime is d/dt. *)
BeginPackage["RNThroatChecks`"];
Begin["`Private`"];
ClearAll["RNThroatChecks`Private`*"];
res=<||>;
test[key_,v_]:=AssociateTo[res,key->AllTrue[Flatten[{v}],(Together[#]===0)&]];
coords={t,th,ph};d=t^2-1;j=l(l+1);
metric=DiagonalMatrix[{1,d(1+2w h[t] y[th]),d(1+2w h[t] y[th]) Sin[th]^2}];
inv=Inverse[metric];ln=Log[d]/2+w u[t]y[th];pot=t+w p[t]y[th];
der[f_,a_]:=D[f,coords[[a]]];
lin0[f_]:=Together[(f/.w->0)+w(D[f,w]/.w->0)];
christ=Table[lin0[Sum[inv[[a,c]](der[metric[[c,k]],b]+der[metric[[c,b]],k]-der[metric[[b,k]],c])/2,{c,3}]],{a,3},{b,3},{k,3}];
ric[a_,b_]:=Sum[der[christ[[k,a,b]],k]-der[christ[[k,k,a]],b]+Sum[christ[[m,a,b]]christ[[k,k,m]]-christ[[m,a,k]]christ[[k,b,m]],{m,3}],{k,3}];
ein[a_,b_]:=ric[a,b]-2 der[ln,a]der[ln,b]+2Exp[-2ln]der[pot,a]der[pot,b];
dg=d(1+2w h[t] y[th]) Sin[th];
lap[f_]:=Sum[der[dg inv[[k,k]] der[f,k],k],{k,3}]/dg;
ip[f_,g_]:=Sum[inv[[k,k]]der[f,k]der[g,k],{k,3}];
(* Keep rational trigonometric functions in the same basis after differentiation. *)
first[f_]:=Together[TrigToExp[(D[f,w]/.w->0)/.y''[th]->-Cos[th]/Sin[th] y'[th]-j y[th]]];
trace1=d D[u[t],{t,2}]-j u[t]-d h''[t];
constraint=p[t]-t u[t]-d h'[t]/2;
maxeq=d p''[t]-j p[t]-2d(u'[t]-h'[t]);
heq=D[d h[t],{t,2}]-j h[t];
test["Angular and mixed Ricci",{first[ein[2,2]]/y[th]+heq,first[ein[1,2]]/y'[th]-2constraint/d}];
test["Linear static equations",{d first[lap[ln]-Exp[-2ln]ip[pot,pot]]/y[th]-trace1+2 D[constraint,t],d first[lap[pot]-2ip[ln,pot]]/y[th]-maxeq,first[-2ip[pot,pot]]/y[th]+4 p'[t]}];
test["Radial Ricci",d first[ein[1,1]]/y[th]-4 D[constraint,t]];
vec={p'[t],u[t]-h[t]};mat={{j+4,2(j-2)},{2,j-2}};
dif=D[d D[vec,t],t]-mat.vec;
test["Casimir reduction",dif-{D[maxeq,t]+2(trace1-2D[constraint,t]-heq),trace1-2D[constraint,t]-heq}];
test["Eigenvalues",Det[mat-mu IdentityMatrix[2]]-(mu-l(l-1))(mu-(l+1)(l+2))];
test["Explicit degree 5 regular mode",({trace1,constraint,maxeq,heq,p'[t]-60LegendreP[4,t]}/.l->5)/.{h->Function[{r},15(1-14r^2+21r^4)/8],u->Function[{r},-15(r^2-1)(7r^2-1)/4],p->Function[{r},15(r^2-1)r(7r^2-3)/2]}];
test["Exterior transfer",{(Cancel[-4 t^5 D[1/(t^4 (1+t)^2),t]/(1+t)^2]/.t->0)-16,(Cancel[(t^6/(t^4(1+t)^2))/. t->1/yv]/.yv->0)-1}];
test["Throat residues",Table[D[Tan[Pi v]Gamma[v+1]^2/(2^(2v+1)Gamma[v+1/2]Gamma[v+3/2]),v]/.v->k,{k,{2,4}}]-{4/45,64/11025}];
test["Overlap coefficient",64/11025/16-4/11025];
out=<|"AllPassed"->And@@Values[res],"Groups"->Length[res],"Failed"->Keys[Select[res,Not]],"DegreeFiveEigenvalues"->Sort[Eigenvalues[mat/.l->5]]|>;
End[];
EndPackage[];
RNThroatChecks`Private`out
