(* Run with Get in the official WolframLanguage evaluator. *)
ClearAll["Global\`*"];
d=t^2-1; ns=Sqrt[(t-1)/(t+1)]; mob[z_]:=(z-v)/(1-v z);
mass=k(1+v^2)/(1-v^2); charge=2 k v/(1-v^2);
n=(mob[ns]-mob[-ns])/2; phi=(mob[ns]+mob[-ns])/2;
background=FullSimplify[{n-k Sqrt[d]/(k t+mass),phi+charge/(k t+mass)},
  t>1 && k>0 && 0<v<1];
fermiN=Exp[s] Sec[c]; fermiPhi=Exp[s] Tan[c];
curves={s,c};
target=FullSimplify[Table[(D[fermiN,i] D[fermiN,j]-D[fermiPhi,i] D[fermiPhi,j])/fermiN^2,
 {i,curves},{j,curves}]-DiagonalMatrix[{Cos[c]^2,-1}],Element[{s,c},Reals]&&Abs[c]<Pi/2];
op[f_,m_,l_]:=D[d D[f,t],t]-(l(l+1)+m^2/d) f;
range=Flatten[Table[{m,l},{l,1,9},{m,1,Min[l,2]}],1];
hom=Table[With[{m=p[[1]],l=p[[2]]},
 FullSimplify[op[d^(m/2) D[LegendreP[l,t],{t,m}],m,l],t>1]],{p,range}];
(* Use the derivative of Bonnet recurrence. Its part with opposite Laurent
   parity is the real exterior Legendre Q, handled as an elementary function. *)
q[0]=ArcTanh[1/t]; q[1]=t q[0]-1;
q[l_]:=q[l]=Expand[((2l-1)t q[l-1]-(l-1)q[l-2])/l];
ratios=Table[With[{m=p[[1]],l=p[[2]]},
  With[{lead=Coefficient[LegendreP[l,t],t,l],
   tail=SeriesCoefficient[d^(m/2) D[q[l],{t,m}],{t,Infinity,l+1},
                         Assumptions->t>1]},
   {l,m,FullSimplify[tail/((l!/(l-m)!)lead)],
    FullSimplify[tail/((l!/(l-m)!)lead)-
     (-1)^m (l+m)!(l-m)!/(l!^2(2l+1)lead^2)]}]],{p,range}];
H2[z_]:=2 LegendreP[2,z]/7; H4[z_]:=18 LegendreP[4,z]/35;
tri3=Integrate[(1-z^2)^3(15 H2[z]/28-55 H4[z]/126),{z,-1,1}]/
 Integrate[(1-z^2)^3,{z,-1,1}];
tri5=Integrate[(1-z^2)^3(1-9z^2)(-57 H2[z]/22+1235 H4[z]/396),{z,-1,1}]/
 Integrate[(1-z^2)^3(1-9z^2)^2,{z,-1,1}];
If[!(background=={0,0} && target==ConstantArray[0,{2,2}] &&
 And@@Thread[hom==0] && And@@Thread[ratios[[All,4]]==0] &&
 {tri3,tri5}=={-1/14,19/44}),Abort[]];
<|"RN residual"->background,"Fermi metric residual"->target,
 "regular radial equations"->hom,"{degree,order,tail/log,residual}"->ratios,
 "triangle F3 projections"->{tri3,tri5}|>
