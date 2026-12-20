(* Exact change of the angular order of the mixed cubic response.
   Real mass-type fields in the static problem. e denotes the shape
   deformation, a the charge ratio. Homogeneous polynomials on S^2.
   Direct azimuthal integrals are checked separately from trace algebra. *)
BeginPackage["RNShapeTest`"];
Begin["`Private`"];
ClearAll["RNShapeTest`Private`*"];
vars={x,y,z};r2=vars.vars;
lap[f_]:=Expand[Total[Table[D[f,{v,2}],{v,vars}]]];
harm[f_,d_]:=Expand[Sum[(-1)^j(2d-2j-1)!!r2^j Nest[lap,f,j]/(2^j j!(2d-1)!!),{j,0,Floor[d/2]}]];
proj[f_,d_,l_]:=With[{k=(d-l)/2},Expand[harm[Nest[lap,f,k],l]/(2^k k! Product[2l+2p+1,{p,1,k}])]];
br[f_,g_]:=Expand[vars.Cross[D[f,{vars}],D[g,{vars}]]];
nmon[n_]:=If[EvenQ[n],(n-1)!!,0];
av[f_]:=Total[Function[rule,rule[[2]]Times@@(nmon/@rule[[1]])/(Total[rule[[1]]]+1)!!]/@CoefficientRules[Expand[f],vars]];
q=(3z^2-r2+e(x^2-y^2))/2;
og=(5z^3-3z r2)/2+b e z(x^2-y^2);
o=og/.b->5/4;
bj[j_]:=proj[br[q,o],4,j];
b2=bj[2];b4=bj[4];
lin=Coefficient[proj[br[q,og],4,4],e,1];
q2=3e x y;q4=-5e^2 x y(x^2-y^2)/2;
c2=16a^2(4+a^2)/11025;c4=8(2744+1541a^2+170a^4)/1091475;
k2=-proj[br[q,b2],3,3];k4=-proj[br[q,b4],5,3];
u5=proj[br[q,b4],5,5];
grav=Expand[c2 k2+c4 k4];
result=Factor[av[o grav]];
cross=Factor[(3/5)c2/((5/63)c4)];
integrateSphere[f_]:=Integrate[Expand[TrigReduce[Expand[f/.{x->Sqrt[1-v^2]Cos[ph],y->Sqrt[1-v^2]Sin[ph],z->v}]]],{ph,0,2Pi},{v,-1,1},GenerateConditions->False]/(4Pi);
checks=Together/@{lap[q],lap[o],Expand[lin/.b->5/4],b2-q2,b4-q4,br[q,o]-q2 r2-q4,av[b2^2]-3e^2/5,av[b4^2]-5e^4/63,integrateSphere[b2^2]-3e^2/5,integrateSphere[b4^2]-5e^4/63,av[o k2]-av[b2^2],av[o k4]-av[b4^2],result-3 c2 e^2/5-5 c4 e^4/63};
out=<|"Pass"->AllTrue[checks,TrueQ[#===0]&],"Residuals"->checks,"LinearB4Generic"->Factor[lin],"B2"->b2,"B4"->Factor[b4],"K2"->Factor[k2],"K4"->Factor[k4],"U5"->Factor[u5],"PoverK7"->result,"Neutral"->Factor[result/.a->0],"CrossSquared"->cross,"CrossSmallCharge"->Limit[cross/a^2,a->0],"Relative"->Factor[av[b4^2]/av[b2^2]]|>;
End[];
EndPackage[];
RNShapeTest`Private`out
