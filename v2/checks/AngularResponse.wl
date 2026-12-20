(* Static tides of a charged, nonrotating hole. All algebra is exact.
   Load with Get. The final association lists the checks and physical normalizations.
   q is diagonal in a real principal frame. The seven coefficients of o are free.
   e=Q/M is real with |e|<1. Endpoint values refer to rescaled limits.
   m>|q0| in the dimensional bridge. The Legendre solution has t>1.
   The complex cone and spectral variable are auxiliary. Rational identities are
   checked off their poles and then continued wherever the functions are regular. *)
BeginPackage["RNTidalChecks`"];
Begin["`Private`"];
ClearAll["RNTidalChecks`Private`*"];
results=<||>;
zeroTest[key_,v_]:=AssociateTo[results,key->AllTrue[Flatten[{v}],(Together[#]===0)&]];
xyz={x,y,z};r2=xyz.xyz;
lap[f_]:=Total[Table[D[f,{v,2}],{v,xyz}]]//Expand;
top[f_,d_]:=Expand@Sum[(-1)^j ((2d-2j-1)!!)/((2d-1)!! 2^j j!) r2^j Nest[lap,f,j],{j,0,Floor[d/2]}];
pr[f_,d_,l_]:=With[{j=(d-l)/2},Expand[top[Nest[lap,f,j],l]/(2^j j! Product[2l+2v+1,{v,1,j}])]];
br[f_,g_]:=Expand[xyz.Cross[Map[D[f,#]&,xyz],Map[D[g,#]&,xyz]]];
q=aa (x^2-z^2)+bb(y^2-z^2);
o=Sum[oo[j] top[{x^3,y^3,z^3,x y^2,y z^2,z x^2,x y z}[[j]],3],{j,7}];
dip=d1 x+d2 y+d3 z;
hh[j_]:=hh[j]=pr[q^2,4,j];
bk[j_]:=bk[j]=pr[br[q,o],4,j];
u2=pr[br[q,bk[2]],3,3];u4=pr[br[q,bk[4]],5,3];u5=pr[br[q,bk[4]],5,5];
p3d=pr[br[q,br[q,dip]],3,3];
map3[vec_]:=pr[o (vec.{hh[0]r2^2,hh[2]r2,hh[4]}),7,3];
v5=pr[o (-57/22 hh[2]r2+1235/396 hh[4]),7,5];v3=map3[{0,15/28,-55/126}];
v3d=pr[dip (-20/21 hh[2]r2+5/7 hh[4]),5,3];
weights[p_]:=Solve[Thread[DeleteDuplicates[CoefficientRules[Expand[p-c2 u2-c4 u4],Join[xyz,{aa,bb},Array[oo,7]]][[All,2]]]==0],{c2,c4}];
cone={ (1-t^2)/2, I (1+t^2)/2,t};
zeroTest["Input harmonics and cone",{lap[q],lap[o],cone.cone,Cross[cone,D[cone,t]]-I cone}];
zeroTest["Bracket split",Expand[br[q,o]-bk[2]r2-bk[4]]];
zeroTest["Horizon maps",Expand[{v5-19/396 u5,v3d-5/63 p3d,v3+5/252 u2-2/252 u4}]];
zeroTest["Recouplings",Expand[{-u2-map3[{72,54,-198}/7],-u4-map3[{360,-675,-220}/14],u5-396/19 v5}]];
(* Released projections are inputs to this recoupling check. A separate
   variational calculation and direct field-equation solves test them independently. *)
seed3={{256/495,-32/33,-128/405},{416/3465,-428/1617,-272/6615},{128/8085,1136/8085,-2944/19845},{-24064/121275,20864/40425,128/33075},{-128/8085,-1136/8085,2944/19845},{-5696/121275,1976/40425,6016/99225}};
seed5={7168/1833975,-6464/4279275,256/197505,-17408/5990985,256/628425,34816/89864775};
c3s=map3/@seed3;
ab3=-({c2,c4}/.First[weights[#]]&/@c3s);
verify3=MapThread[Expand[#1+#2.{u2,u4}]&,{c3s,ab3}];
reassemble[data_]:=With[{grav=data[[1]]+e^2(data[[2]]+data[[3]]),elec=-e(data[[4]]+data[[5]]+e^2 data[[6]])},Map[Factor,{grav+e elec,elec+e grav},{-1}]//Simplify];
r3=Together[reassemble[ab3]];r5=Together[reassemble[seed5]];
zeroTest["Six seed maps",verify3];
pred3={{16e^2(4+e^2)/11025,8(2744+1541e^2+170e^4)/1091475},{16e(2+13e^2)/33075,8e(116+19e^2)/33075}};
pred5=(16/468242775){5488+3207e^2-544e^4,13e(692-65e^2)};
zeroTest["Two charged responses",{r3-pred3,r5 19/396-pred5}];
weight[mm_]:=2 (3-mm)!/(3+mm)! (1-x^2)^mm D[LegendreP[3,x],{x,mm}]^2;
tilts=Factor/@Total[Table[9 mm^2 weight[mm] {(9-mm^2)/35,(16-mm^2)/63},{mm,1,3}]];
tiltN=Factor[r3[[1]].tilts/7];
zeroTest["Rotation and calibration",{tilts/7-{27(1-x^2)(1+15x^2)/245,45(1-x^4)/49},(tiltN/.e->0)-64(1-x^4)/3465}];
throatN=Together[r5[[1]]/16];throatE=Together[r5[[2]]/16];
tt=Factor[(tiltN/(tiltN/.x->0))];eta=1188 e^2(4+e^2)/(9800+5843e^2+692e^4);
d3op=Expand[-r3[[1]].{u2,u4}];
subsT={aa->-1/2,bb->-1/2,oo[1]->1,oo[2]->0,oo[3]->0,oo[4]->-3,oo[5]->0,oo[6]->0,oo[7]->0};

nn=Factor[(Together[(d3op/.subsT)/(o/.subsT)])];
unitR[ell_,mi_]:=(-1)^mi(ell+mi)! (ell-mi)!/((ell!)^2 (2ell+1)(2^(-ell) Binomial[2ell,ell])^2);
zeroTest["Exterior to horizon",{throatN-4/11025(1-(2119(1-e^2)+544(1-e^2)^2)/8151),(throatN/.e->1)-4/11025,(throatE/.e->1)-4/11025}];
zeroTest["Angular maximum",tt-(1-x^4+eta x^2 (1-x^2))];
zeroTest["Stationary angle",Together[(D[1-u^2+eta u(1-u),u] /. u->eta/(2(1+eta)))]];
zeroTest["Triangle",{nn-9 pred3[[1,2]],Expand[(v5/.subsT)-19/44 (x^2-3y^2)x(r2-9z^2)]}];
zeroTest["Radial residues",{unitR[3,2]-8/105,unitR[3,1]+16/525,unitR[5,2]-32/10395,unitR[4,0]-64/11025}];
neutral2={{198 x (4+x),2744+1541x+170x^2},{2(2+13x),116+19x}};
l3id=Factor[(2m+5q0)(m 8/105 g-q0 16/525 f) - (5m+2q0)(q0 8/105 g-m 16/525 f)];
f0[x_]:= (1-x)^(7/2) x^0 (2744+1541 x+170 x^2);
f5[x_]:= (1-x)^(9/2) (5488+3207 x-544 x^2);
zeroTest["Charged inversion",{Det[neutral2]+14(1-x)(784-242x-47x^2),l3id-16(f+g)(m^2-q0^2)/105}];
low[l_]:=4(l-1)l(l+1)/(4l^2-1);up[l_]:=4l(l+1)(l+2)/((2l+1)(2l+3));
detune=Together@{2low[2]+low[3]-low[5],2low[2]+low[3]-up[3],2low[2]+up[1]-up[3]};
ef[l_]:=-6(l+2)(4(l^2+l-1)c1+(6l^2+6l-5)c2)/((2l+1)(2l+3));
w3=t(t^2-1)Log[1+t]-(t-1)(15t^2+24t+8)/(15(t+1));
zeroTest["EFT tests",{detune-{1264/1155,32/15,104/105},ef[2]+24(20c1+31c2)/35,ef[3]+10(44c1+67c2)/21,ef[4]+4(76c1+115c2)/11}];
zeroTest["Legendre forcing and tail",{FullSimplify[(t^2-1)D[w3,{t,2}]+2 t D[w3,t]-(12+4/(t^2-1))w3-7t(t^2-1),t>1],SeriesCoefficient[w3,{t,Infinity,4}]-8/105,Limit[w3,t->1,Direction->"FromAbove"]}];
mj=l(l+1);
pencil={{(n+1)/2(n+2-mj/(n-1)),2(n+1)},{-mj/(n-1),mj-n(n+1)}};
zeroTest["Affine pencil",Det[pencil]+(n+1)/(2(n-1))(n-l-1)(n-l+1)(n+l)(n+l+2)];
zeroTest["Discriminant weights",-158(610168/56600775)+13(535696/3893175)-1600/18711];
sym[h_,qv_]:={{1+h qv,-2h},{-2qv,1+h qv}}/(1-h qv);
id=IdentityMatrix[2];nil={{0,-2},{0,0}};
om=x+(1+x)/(2p)-(1-x)p/2; jm=(1-x)(1+p)/2;
yy=id+nil p/(1+p);xx=id+nil (1-x)p/(1+x-(1-x)p);
jump=2/(1-a om(1+b om)){{a om(b om-1+2 jm),-b+a((1-2jm)^2+b om)},{-a om^2,a om(1+b om-2jm)}};
zeroTest["Moving pole removed",{yy.xx-id-nil/om,Inverse[yy].sym[1/om+b,a om^2].Inverse[xx]-id-jump}];
ans=<|"AllPassed"->And@@Values[results],"Groups"->Length[results],"Failed"->Keys[Select[results,Not]],"SchwarzschildTilt"->Factor[tiltN/.e->0],"BridgeLimit"->(throatN/.e->1),"AngleLimitCos2"->(eta/(2(1+eta))/.e->1)|>;
End[];
EndPackage[];
RNTidalChecks`Private`ans
