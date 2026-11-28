(* Affine scalar, divided-power response, and logarithmic slopes.
   x>0 is the dimensionless transverse affine radius. The linear
   contractions below are local in the horizon angle. *)
Begin["DiagInvariant`"];
ClearAll["DiagInvariant`*"];
(* Coordinates (v,r,theta,phi), g_vr=1, g_rr=g_rA=0 exactly.
   The slice angular frame diagonalizes the background sphere metric. *)
g0={{-ff,1,0,0},{1,0,0,0},{0,0,q1,0},{0,0,0,q2}};
dg={{hv,0,h1,h2},{0,0,0,0},{h1,0,q11,q12},{h2,0,q12,q22}};
f0={{0,-ee,0,0},{ee,0,0,0},{0,0,0,0},{0,0,0,0}};
df={{0,-de,v1,v2},{de,0,r1,r2},{-v1,-r1,0,b},{-v2,-r2,-b,0}};
gi=Inverse[g0]; di=-gi.dg.gi;
gncScalar=Simplify[-Tr[gi.f0.gi.f0]];
gncLinear=Simplify[-2 Tr[di.f0.gi.f0+gi.df.gi.f0]];
staticMetric=DiagonalMatrix[{-Exp[2 u],Exp[-2 u],Exp[-2 u] q1,Exp[-2 u] q2}];
staticF={{0,-ee,-fa,-fb},{ee,0,0,0},{fa,0,0,0},{fb,0,0,0}};
statScalar=Simplify[-Tr[Inverse[staticMetric].staticF.Inverse[staticMetric].staticF]];
fall[n_]:=n(n-1)(n-2)(n-3);
(* g_vr=1 and the static orbit-space geodesic gauge agree at linear
   order. By either contraction d(F^2)=-4 e background d F_rv. *)
twoDerivative=D[-4 D[x q x,x],{x,4}];
cubic=Expand[D[-4 D[x l x^4 Log[x],x],{x,4}]];
levelThree=Expand[D[-4 D[x k x^3 Log[x],x],{x,4}]];
conditionalShift=FullSimplify[x^(3-d)D[x^(1+d),{x,4}],x>0];
conditionalRes=x^(4+w)(x^s-1)/s;
residue=FullSimplify[x D[conditionalRes,x]-(4+w) conditionalRes-x^(4+w+s),x>0];
(* x^s = exp(s log x) is single-valued on the positive exterior.
   This divided difference limit is the derivative at zero. *)
equalLim=x^(4+w) (D[Exp[s Log[x]],s]/.s->0);
firstShift=Cancel[conditionalShift/d]/.d->0;
(* Fast l=2 homogeneous eigenvector in the coordinates of the Letter,
   from its exact linear exterior.  Unit x^3 coefficient in A_v/x.
   The highest logarithm of the resonant inhomogeneous solution must
   have these same tensor partners. Gaussian-null cut at x=0. *)
nn=x/(1+x); pp=nn^2*x^2;
tprime=2 pp/nn^3;
tau=Integrate[tprime,x]; tau=tau-(tau/.x->0);
zprime=-tau/(1+x)^2;
zlead=SeriesCoefficient[zprime,{x,0,2}]/3;
tensorData={SeriesCoefficient[-2(1+x)^2 pp/nn,{x,0,3}],
  2 zlead,SeriesCoefficient[D[nn,x]tau+pp/nn^2,{x,0,2}]};
(* The derivative of the log inside A_v adds a smooth piece to F^2,
   and hence a scheme-dependent constant to its fourth derivative. *)
checks={
 gncScalar==-2 ee^2,gncLinear==-4 ee de,
 statScalar==-2(ee^2+fa^2/q1+fb^2/q2),
 twoDerivative==0,Coefficient[cubic,Log[x]]==-480 l,
 levelThree==-96 k/x,firstShift==2,residue==0,
 equalLim==x^(4+w)Log[x],tensorData=={-2,-2/3,2}};
result=<|"GNC background and all first metric/field variations"->{gncScalar,gncLinear},
 "static orbit metric route"->statScalar,"hypothetical fourth derivative factor"->conditionalShift,
 "conditional factor at first order in delta"->firstShift,
 "fourth derivative for potential/r = l x^4 log x"->cubic,
 "fourth derivative for potential/r = k x^3 log x"->levelThree,
 "fast quadrupole metric angular trace term, Hessian term, F_rA gradient"->tensorData,
 "detuned forcing residual"->residue,"resonant limit"->equalLim,
 "all identities"->FullSimplify[And@@checks,x>0&&q1>0&&q2>0]|>;
End[];
DiagInvariant`result
