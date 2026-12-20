(* Independent checks of radial matching, charge boost and Fig. 3.
   Exterior t=rho/k>1, real logarithms and positive background lapse.
   In the projection integral, d^j=(t^2-1)^j is continued polynomially.
   The Legendre function Q_l is real for t>1. No branch-dependent built-in Q. *)
Begin["RNRadialAudit`"];
RNScopeStore`RNRadialAudit=$ContextPath;
$ContextPath={"System`"};
ClearAll["RNRadialAudit`*"];
result=Catch[
passes={};
test[v_,tag_]:=If[And@@(TrueQ[Factor[Together[#]]===0]&/@Flatten[{v}]),AppendTo[passes,tag],Throw[{"FAILED",tag,v}]];
d=t^2-1;
p[l_]:=Binomial[2l,l]/2^l;
c[l_,m_]:=p[l] l!/(l-m)!;
r[l_,m_]:=(-1)^m (l+m)!(l-m)!/((l!)^2 (2l+1) p[l]^2);
ri[x_]:=Total[MapIndexed[If[OddQ[First[#2]],2 #1/First[#2],0]&,CoefficientList[Expand[x],t]]];
poly[l_]:=LegendreP[l,t];
(* Bonnet recursion, differentiated in degree. *)
dd[0]=Log[(1+t)/2];
dd[1]=t Log[(1+t)/2]+t-1;
dd[l_Integer]/;l>=2:=dd[l]=Expand[((2l-1)t dd[l-1]+2t poly[l-1]-(l-1)dd[l-2]-poly[l-2]-poly[l])/l];
qq[0]=Log[(t+1)/(t-1)]/2;
qq[1]=t qq[0]-1;
qq[l_Integer]/;l>=2:=qq[l]=Expand[((2l-1)t qq[l-1]-(l-1)qq[l-2])/l];
(* Real Laurent parity flips t while holding log|t| fixed.
   The odd part of log(1+1/t) is Q_0. *)
opp[l_]:=Expand[(dd[l]-(-1)^l ((dd[l]/.Log[(1+t)/2]->ll)/.t->-t)/.ll->Log[(1+t)/2]-2qq[0])/2];
delta[l_,m_]:=2HarmonicNumber[2l]-HarmonicNumber[l]-HarmonicNumber[l-m]-Log[2];
unit[l_,m_]:=D[poly[l],{t,m}]/c[l,m];
wave[l_,m_]:=D[dd[l]-delta[l,m]poly[l],{t,m}]/c[l,m];
op[f_,l_,m_]:=d D[f,{t,2}]+2(m+1)t D[f,t]+(m(m+1)-l(l+1))f;
Do[test[opp[l]-qq[l],{"opposite degree parity",l}];
 Do[test[{op[unit[l,m],l,m],op[wave[l,m],l,m]-(2l+1)unit[l,m],
       ri[d^m unit[l,m]^2]-2r[l,m],
       (-1)^m (l+m)!/(l! c[l,m] (2l+1)p[l])-r[l,m]}, {"ODE, norm, tail",l,m}],
    {m,0,Min[2,l]}],{l,0,9}];
test[{r[3,2]-8/105,r[3,1]+16/525,r[5,2]-32/10395,r[5,1]+128/72765,
      r[4,0]-64/11025,r[2,0]-4/45},"special radial factors"];
w3=t d Log[t+1]-(t-1)(15t^2+24t+8)/(15(t+1));
wo=d D[qq[3],{t,2}]/c[3,2];
test[{FullSimplify[d wave[3,2]-w3,t>1],wo-(t d Log[(t+1)/(t-1)]/2+(-8+25t^2-15t^4)/(15d)),
      (Cancel[(t-1)(wo/.Log[_]->0)]/.t->1)-1/15,
      Limit[w3,t->1,Direction->"FromAbove"],SeriesCoefficient[w3,{t,Infinity,4}]-8/105},"Fig.3 regularity and residue"];
test[{SeriesCoefficient[Sqrt[(t-1)/(t+1)] w3,{t,Infinity,4}]-(59+35 Log[t])/560,
      SeriesCoefficient[(t-1)wave[3,1],{t,Infinity,4}]+33/700},"raw powers contain forced terms"];
test[{SeriesCoefficient[qq[2]/p[2],{t,Infinity,5}]-8/105,
      SeriesCoefficient[qq[4]/p[4],{t,Infinity,5}]-64/11025},"two overlap contributions"];
(* Positive k and |v|<1 parameterize M>|Q|. N_s is positive in the exterior. *)
fm[x_,v_]:=(x-v)/(1-v x);
test[fm[1/x,1/v]-fm[x,v],"signed continuation, v!=0"];
mass=k (1+v^2)/(1-v^2);charge=2 k v/(1-v^2);
bb={{mass,charge},{charge,mass}}/k; eta=DiagonalMatrix[{1,-1}];
test[{Transpose[bb].eta.bb-eta,mass^2-charge^2-k^2},"boost preserves target pairing"];
map={(fm[ph+n,v]-fm[ph-n,v])/2,(fm[ph+n,v]+fm[ph-n,v])/2};
test[(D[map,{{n,ph}}]/.{n->1,ph->0})-bb,"boost Jacobian"];
rho=k (1+n^2)/(1-n^2);
test[(map/.ph->0)-{2k n/(1-n^2)/(rho+mass),-charge/(rho+mass)},"RN background"];
test[{(map[[2]]/.{ph->0,n->0})+v,v-charge/(mass+k)},"constant potential shift"];
(* Numerical differentiation with respect to degree, away from boundaries.
   The symmetric difference step 10^-28 at 180 digits should retain >45 digits. *)
tn[nu_,s_]:=(s^2-1)(nu+1)(nu+2) Hypergeometric2F1[2-nu,nu+3,3,(1-s)/2]/
    (8 (2^-nu Gamma[2nu+1]/Gamma[nu+1]^2));
errs=Table[With[{h=10^-28},Abs[(tn[N[3+h,180],N[s,180]]-tn[N[3-h,180],N[s,180]])/(2h)-N[w3/.t->s,180]]],{s,{101/100,3/2,7,31}}];
If[!TrueQ[Max[errs]<10^-45],Throw[{"FAILED","degree derivative",errs}]];
<|"passed"->Length[passes],"numericalAbsoluteError"->N[errs,5],"rawElectric"->-33/700,
 "independentElectric"->r[3,1],"rawLapse"->(59+35Log[t])/560,"independentGravity"->r[3,2]|>
];
$ContextPath=RNScopeStore`RNRadialAudit;
End[];
RNRadialAudit`result
