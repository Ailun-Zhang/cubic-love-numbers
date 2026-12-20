(* Independent Rayleigh-Ritz check of the 2,2,3,3 sector from the reduced action.
   No imports or seed tables. Run with Get[".../quartic_action.wl"].
   Real modes. Static Schwarzschild seed in target Fermi variables
   N_s=Exp[sigma] Sec[chi], Phi_s=Exp[sigma] Tan[chi],
   sigma=ArcTanh[-1/t]+u, chi=Sqrt[t^2-1] w.
   The analytic radial integral of polynomial expressions over (-1,1)
   implements Legendre projection, not a physical inner-horizon condition. *)
Begin["RNActionAudit`"];
RNScopeStore`RNActionAudit=$ContextPath;
$ContextPath={"System`"};
ClearAll["RNActionAudit`*"];
catchResult = Catch[
check[ok_,name_] := If[!TrueQ[ok],Throw[{"FAILED",name}]];
zero[v_] := And@@(TrueQ[Factor[#]===0]& /@ Flatten[{v}]);
d=t^2-1; jj[j_]:=j (j+1);
ri[p_] := Module[{cs=CoefficientList[Expand[Cancel[p]],t]},
  Total[MapIndexed[If[OddQ[First[#2]],2 #1/First[#2],0]&,cs]]];
vars={u,b,w,ut,bt,wt,a};
z=t w+d wt;
kk=d (bt^2-ut^2)+w^2+z^2;
(* Split density after subtracting the endpoint derivative (t Exp[2b])'.
   The sources use a(first)=0. Gradients of the two angular functions
   in an angular product of degree j are contracted with weight gg. *)
l2=a^2+a ((jval-2)b-2t bt+2ut)-4b ut+kk-jval u^2+d jval w^2;
l3=-4b^2 ut+2b kk+2d w^2 ut+
    a (gg (-u^2+d w^2)-2 b^2-4t b bt+4b ut-kk);
l4=-(8/3)b^3 ut+2 b^2 kk+4 d b w^2 ut+d^2 w^2 ut^2-d w^4/3;
jet[{uu_,bb_,ww_,aa_}]:={uu,bb,ww,D[uu,t],D[bb,t],D[ww,t],aa};
(* Angular powers X and Y tag quadrupole and octupole. Their seed
   electric/gravitational amplitude ratios are x and y. *)
quad=jet[{d,-2t,x t,0}];
oct=jet[{d t,-(5t^2-1)/5,y (t^2-1/5),0}];
fields=X quad+Y oct;
hess=Table[D[l2,i,k],{i,vars},{k,vars}];
grad3=Expand[(D[l3,#]& /@ vars)/.Thread[vars->fields]];
atpow[p_,v_,n_] := Coefficient[Expand[p],v,n];
angular[s_,p_,q_] := atpow[atpow[s,X,p],Y,q];
gradPair[h_,a1_,a2_,l1_,l2_] := angular[grad3,a1,a2]/.
    gg->(jj[l1]+jj[l2]-jj[h])/2;
basis[n_] := Map[jet,Flatten[Table[
    With[{e=If[MemberQ[{1,4},i],2,0],degree={n-1,n,n-2,n}[[i]]},
      Table[UnitVector[4,i] t^p If[e==2,d,1],{p,Mod[degree-e,2],degree-e,2}]],{i,4}],1]];
eulerResidual[v_] := Expand[Join[v[[1;;3]]-D[v[[4;;6]],t],{v[[7]]}]];
(* Extremize the finite integrated quadratic form. Unfixed gauge
   directions are discarded by a principal minor of the Hessian.
   Check the full differential equations, including untested powers. *)
polar[n_,j_,sources_] := Module[{bs=basis[n],hh=hess/.jval->jj[j],h,g,ix,sol,prof,i},
  h=Map[ri,bs.hh.Transpose[bs],{2}];
  g=Map[ri,sources.Transpose[bs],{2}];
  ix=Flatten[FirstPosition[#,1]&/@Select[RowReduce[h],!zero[#]&]];
  check[Length[ix]==MatrixRank[h]&&Det[h[[ix,ix]]]!=0,{"rank",n,j}];
  sol=Expand[-g[[All,ix]].Inverse[h[[ix,ix]]]];
  prof=Expand[sol.bs[[ix]]];
  Do[check[zero[eulerResidual[hh.prof[[i]]+sources[[i]]]],{"bulk",n,j,i,eulerResidual[hh.prof[[i]]+sources[[i]]]}],{i,Length[sources]}];
  If[Length[sources]==2,check[zero[g[[1,ix]].sol[[2]]-g[[2,ix]].sol[[1]]],{"symmetric",j}]];
  Expand[g[[1,ix]].Last[sol]/If[Length[sources]==2,1,2]]];
even=Table[polar[6,j,{gradPair[j,2,0,2,2],gradPair[j,0,2,3,3]}],{j,0,4,2}];
odd=Table[polar[5,j,{gradPair[j,1,1,2,3]}],{j,1,5,2}];
(* The divergence-free shift enters as c pi - d J(J-2) pi^2/4
   per angular stream pi, up to the overall sign of the bracket. *)
wedge[f_,g_]:=atpow[f,X,1] atpow[g,Y,1]-atpow[f,Y,1] atpow[g,X,1];
curl=Expand[2(d wedge[fields[[5]],fields[[2]]]-wedge[2 fields[[2]]+d fields[[4]],fields[[1]]]+
       d wedge[t fields[[3]]+d fields[[6]],fields[[3]]])];
axial=Table[ri[curl^2/(d jj[j] (jj[j]-2))],{j,2,4,2}];
plain=ri[angular[l4/.Thread[vars->fields],2,2]];
contact=Table[plain+ri[d ((6-jj[j]/2) quad[[1]]^2 oct[[3]]^2+
     (12-jj[j]/2) oct[[1]]^2 quad[[3]]^2+jj[j] Times@@{quad[[1]],oct[[1]],quad[[3]],oct[[3]]})],{j,0,4,2}];
(* q=P_2 and a real o of order m. All angular integrals divided by <o^2>.
   Rows m=0,1,2,3 are redundant by rotational covariance. *)
sq[m_]:=(1-t^2)^m D[LegendreP[3,t],{t,m}]^2;
oe[m_,j_]:=If[m>j,0,ri[(1-t^2)^m D[LegendreP[3,t],{t,m}]
      D[LegendreP[j,t],{t,m}] LegendreP[2,t]]^2/
      (ri[sq[m]] ri[(1-t^2)^m D[LegendreP[j,t],{t,m}]^2])];
he=Table[ri[sq[m] LegendreP[j,t]] (2j+1) ri[LegendreP[2,t]^2 LegendreP[j,t]]/(2ri[sq[m]]),{m,0,3},{j,0,4,2}];
ho=Table[oe[m,j],{m,0,3},{j,1,5,2}];
ha=Table[9 m^2 {(9-m^2)/35,(16-m^2)/63},{m,0,3}];
check[zero[he.ConstantArray[1,3]-ho.ConstantArray[1,3]],"angular completeness"];
check[MatrixRank[he]==3&&MatrixRank[ha]==2,"angular ranks"];
onshell=Expand[he.(even+contact)+ho.odd+ha.axial];
(* Relative sign follows from the target metric. For a homogeneous
   quartic S(g2,e2,g3,e3), dG=-S_g3/28, dE=S_e3/28 at g2=g3=1. *)
dg=Expand[-(2onshell-y D[onshell,y])/28];
de=Expand[D[onshell,y]/28];
ng=Factor[(dg+q de)/.{x->-q,y->-q}];
ne=Factor[(q dg+de)/.{x->-q,y->-q}];
project[v_]:=Module[{v2=Factor[LinearSolve[ha[[{3,4}]],v[[{3,4}]]]]},
 check[zero[v-ha.v2],"all four m projections"];v2];
{ng2,ng4}=project[ng];{ne2,ne4}=project[ne];
mapG=Expand[LinearSolve[he[[1;;3]],dg[[1;;3]]]];
mapE=Expand[LinearSolve[he[[1;;3]],de[[1;;3]]]];
check[zero[he.mapG-dg]&&zero[he.mapE-de],"three-operator reconstruction"];
six=Table[Expand[r],{r,{mapG/.{x->0,y->0},Coefficient[mapG,x,2],Coefficient[mapG,y,1]/x,
    Coefficient[mapE,y,1]/.x->0,Coefficient[mapE,x,1],Coefficient[mapE,x,2]/y}}];
<|"neutralN"->{ng2,ng4},"neutralPhi"->{ne2,ne4},"modesN"->ng,"modesPhi"->ne,"sixSeedMaps"->six|>
];
$ContextPath=RNScopeStore`RNActionAudit;
End[];
RNActionAudit`catchResult
