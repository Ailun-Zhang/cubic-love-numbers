(* Closed-form charge and matching tests. Loads only local variational
   solvers. k>0, M>0, Q^2=M^2-k^2, g=e formulas refer to the horizon
   seed. q=Q/M below. Unit-normalized angular shapes can be arbitrary. *)
Get[FileNameJoin[{DirectoryName[$InputFileName],"quartic_five.wl"}]];
Begin["RNChargeAudit`"];
RNScopeStore`RNChargeAudit=$ContextPath;
$ContextPath={"System`"};
ClearAll["RNChargeAudit`*"];
result=Catch[
pass={};test[v_,tag_]:=If[And@@(TrueQ[Factor[Together[#]]===0]&/@Flatten[{v}]),AppendTo[pass,tag],Throw[{"FAILED",tag,v}]];
a3=RNActionAudit`six;a5=RNActionAudit`six5;
r[l_,m_]:=(-1)^m (l+m)!(l-m)!/((l!)^2(2l+1)(Binomial[2l,l]/2^l)^2);
u3={{72/7,180/7},{54/7,-675/14},{-198/7,-110/7}};
u5={-54,65};
l3={0,15/28,-55/126};l5={-57/22,1235/396};
test[{l3-u3.{5,-2}/252,l5-19u5/396},"both angular obstruction maps"];
(* Common quadrupole shapes in the two sectors. Ratios x=e2/g2 and
   y=e3/g3 are formal variables. Clear by g2^2 g3 for all polarizations. *)
amp3={{1,x^2,x y},{y,x,x^2y}};
seed[tab_]:={amp3[[1]].tab[[1;;3]],amp3[[2]].tab[[4;;6]]};
s3=seed[a3];s5=seed[a5];
c32={-32x(10x-43y)/218295,-16(430x-364y+99x^2 y)/1091475};
c34={8(2744+717x^2-260x y)/1091475,-16(-130x+672y+85x^2 y)/1091475};
c54={16(784-303x^2+260x y)/66891825,64(143x-1020y+136x^2 y)/468242775};
test[{s3-Transpose[{c32,c34}].Transpose[u3],s5-Outer[Times,c54,u5]},"full seed-operator conversion"];
test[{a3[[1]]/r[3,2]-{224/33,-140/11,-112/27},
      a5[[1]]/r[5,2]-1568l5/1235},"Logarithmic amplitudes"];
test[{a5[[1;;3]]/r[5,2]-Outer[Times,{1568,-606,520}/1235,l5],
      a5[[4;;6]]/r[5,1]-Outer[Times,{2040,-286,-272}/1235,l5]},"Six inputs"];
test[Det[Transpose[{c54/.y->0,D[c54,y]}]468242775/16]+672(17x^2-56)(101x^2-595),"degree-five determinant"];
(* Slow data satisfy e_i=-g_i and g2^2g3=-(5/32)k^4(M+Q)^3
   after factoring the two quadrupole and one octupole amplitudes. *)
boost={{m,b},{b,m}};
slow[seedmap_,l_]:=-5/32 k^(l+4)(m+b)^3 boost.(seedmap/.{x->-1,y->-1});
v3=slow[s3,3];v5=slow[s5,5];
b3[mm_,bb_]:={-(5mm+2bb)/49,(67mm+26bb)/392,11(19mm+8bb)/2646};
test[v3-k^7(m+b)^3{b3[m,b],b3[b,m]},"Both charge sectors"];
test[v5+2k^9(m+b)^3 Outer[Times,{7m+4b,4m+7b},l5]/24255,"Letter Eq.6"];
bridge3={2m+5b,-5m-2b}.v3;
test[bridge3-2/105 (m^2-b^2) k^7 (m+b)^3 l3,"exact finite-charge lambda3 bridge"];
test[(-5/32 {1/r[3,2],1/r[3,1]}.(s3/.{x->-1,y->-1}))-l3/8,"sum of degree-three seed logs"];
near3=Normal[Series[v3/.{b->1,m->Sqrt[1+k^2]},{k,0,9}]];
d7=Coefficient[near3[[1]],k,7];
test[{d7-{-8/7,93/49,44/49},d7-Coefficient[near3[[2]],k,7],
 Coefficient[near3[[2]]-near3[[1]],k,9]+3d7/14+16l3/735},"Near-extremal lambda3"];
test[Coefficient[Normal[Series[v5/.{b->1,m->Sqrt[1+k^2]},{k,0,9}]],k,9]+16{l5,l5}/2205,"Near-extremal lambda5"];
mNeutral={{1,q},{q,1}};
coeff3=Factor[mNeutral.(Transpose[{c32,c34}]/.{x->-q,y->-q})];
coeff5=Factor[mNeutral.(c54/.{x->-q,y->-q})];
mat={{198s(4+s),2744+1541s+170s^2},{2(2+13s),116+19s}};
test[coeff3-DiagonalMatrix[{8/1091475,8q/33075}].(mat/.s->q^2),"neutral QQO response"];
test[Det[mat]+14(1-s)(784-242s-47s^2),"neutral response invertibility"];
test[coeff5-{16(5488+3207q^2-544q^4)/468242775,16q(692-65q^2)/36018675},"neutral degree five"];
(* Triangle has K2=0, K4=9o, K54=9o(1-9z^2). *)
tri3=9coeff3[[All,2]];tri5=9coeff5;
test[{tri3-{8(2744+1541q^2+170q^4)/121275,8q(116+19q^2)/3675},
      tri5-{16(5488+3207q^2-544q^4)/52026975,16q(692-65q^2)/4002075}},"Triangle response"];
curves={tri3 (1-q^2)^(7/2)/(tri3[[1]]/.q->0),tri5 (1-q^2)^(9/2)/(tri5[[1]]/.q->0)};
peaks=Table[With[{fn=curves[[i,1]],fe=curves[[i,2]]},
  If[!TrueQ[Reduce[D[fn,q]>=0&&0<q<1,q,Reals]===False],Throw[{"FAILED","monotonicity",i}]];
  With[{roots=SolveValues[{D[fe,q]==0,0<q<1},q,Reals]},
    If[Length[roots]!=1,Throw[{"FAILED","electrical maxima",i}]];
    {First[roots],fe/.q->First[roots]}]],{i,2}];
<|"passed"->Length[pass],"checks"->pass,"electricPeaks"->N[peaks,13]|>
];
$ContextPath=RNScopeStore`RNChargeAudit;
End[];
RNChargeAudit`result
