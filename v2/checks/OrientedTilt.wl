(* Small tilt about the n2 axis. Cartesian variables on the unit two-sphere.
   Applied shapes q=P2(n3), o=P3(cos(al) n3+sin(al) n1).
   No electric tide. Charge-to-mass ratio z0 is real with |z0|<1 for the exterior moment.
   The positive extreme coefficient is defined by identical applied moments, not by setting k=0 in D5.
   The real m=1 coefficient is in X_l = n1 times the ordinary derivative of P_l(n3).
   Traceless solid-harmonic projection and a sphere integral are distinct extractions. *)
BeginPackage["RNOrientedTilt`"];
Begin["`Private`"];
ClearAll["RNOrientedTilt`Private`*"];
vars={x,y,z};r2=vars.vars;
lap[f_]:=Expand[Total[Table[D[f,{v,2}],{v,vars}]]];
harm[f_,d_]:=Expand[Sum[(-1)^j(2d-2j-1)!! r2^j Nest[lap,f,j]/(2^j j! (2d-1)!!),{j,0,Floor[d/2]}]];
br[f_,g_]:=Expand[vars.Cross[D[f,{vars}],D[g,{vars}]]];
q=(3z^2-r2)/2;
o=(5(c z+s x)^3-3r2(c z+s x))/2;
x5=x(315z^4-210z^2 r2+15r2^2)/8;
x3=x(15z^2-3r2)/2;
b4=harm[br[q,o],4];
u5=harm[br[q,b4],5];
h5=76/99 u5;
slope=Expand[D[h5,s]/.{s->0,c->1}];
calcA=Expand[slope+304/231 x5];
(* SO(2) projection by direct azimuthal integration on the sphere. *)
rot5=Expand[h5/.{x->v Cos[ph],y->v Sin[ph]}];
extract1[f_]:=Expand[Coefficient[TrigReduce[Expand[f]],Cos[ph]]];
m1=extract1[rot5];
calcB=Factor[PolynomialRemainder[Expand[m1+76/231 s(5c^2-1)(x5/.{x->v,y->0})],c^2+s^2-1,s]];
calcB=Factor[PolynomialRemainder[calcB,v^2+z^2-1,v]];
intpow[n_]:=If[EvenQ[n],(n-1)!!,0];
av[f_]:=Total[Function[rule,rule[[2]] Times@@(intpow/@rule[[1]])/(Total[rule[[1]]]+1)!!]/@CoefficientRules[Expand[f],vars]];
norm5=av[x5^2];norm3=av[x3^2];
ratio=Factor[PolynomialRemainder[Expand[av[x5 h5]/norm5],s^2+c^2-1,s]];
inputRatio=Factor[PolynomialRemainder[Expand[av[x3 o]/norm3],s^2+c^2-1,s]];
(* Independent highest-harmonic projection uses the product formula for U_5
   in the original affine level-four basis for the extremal horizon. *)
hh2=harm[lap[q^2],2]/14;hh4=harm[q^2,4];
p7=Expand[o(-54r2 hh2+65 hh4)];
u5rec=harm[lap[p7],5]/26;
(* The two axes are unit vectors, hence c^2+s^2=1. *)
calcC=Factor[PolynomialRemainder[Expand[u5rec-u5],s^2+c^2-1,s]];
ext[z0_]:=4(1-z0^2)^(9/2)/11025 (1-(2119(1-z0^2)+544(1-z0^2)^2)/8151);
f1=Factor[ext[0](-304/231)];full=Simplify[ratio/.{s->Sin[al],c->Cos[al]}];
lhs={lap[x5],lap[h5],calcA,calcB,calcC,Factor[norm5-15/11],Factor[norm3-6/7],Factor[ratio+76s(5c^2-1)/231],Factor[inputRatio-s(5c^2-1)/4],D[full,al]/.al->0 // Function[f,Simplify[f+304/231]],Simplify[full+(full/.al->-al)],FullSimplify[ext[z0]-(1-z0^2)^(9/2)16(5488+3207z0^2-544z0^4)/468242775*99/76,Assumptions->-1<z0<1]};
out=<|"Pass"->(And@@(TrueQ[#===0]&/@lhs)),"Checks"->lhs,"H5_m1"->ratio,"o_m1"->inputRatio,"X5NormSquared"->norm5,"D5SlopeSchwarzschild"->f1,"D5SlopeNumerical"->N[f1,12],"D5overH5Schwarzschild"->ext[0]|>;
End[];
EndPackage[];
RNOrientedTilt`Private`out
