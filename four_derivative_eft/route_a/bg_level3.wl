(* Static axisymmetric R-F^2+a(F^2)^2 in units of fixed electric flux q=1.
   Exact angular-polynomial calculation. x=log rho, z=cos(theta).
   U = sqrt(v1) exp(x+A), h_xx=v1 exp(2B), h_AB=v2 exp(2C) Omega_AB,
   V=exp(x)(1+P), v1=1+2a, v2=1-2a to first order. Off-diagonal spatial
   metric and sphere shear vanish in the scalar harmonic gauge.
   Reproduction: Get[this file]. Output is written next to this script. *)
Begin["RNLevelThreeEH`"];
ClearAll["RNLevelThreeEH`*"];
outDir=DirectoryName[$InputFileName];
lines={};
log[label_,res_] := AppendTo[lines,label<>" = "<>ToString[res,InputForm]];
assert[check_, label_] := If[!TrueQ[check], Print["FAILED ",label]; Abort[]];

(* A jet stores a^i rho^n for i=0,1 and n=0,...,3. Its entries are polynomials in z. *)
nil=ConstantArray[0,{2,4}];
mon[i_,n_,p_] := ReplacePart[nil,{i+1,n+1}->p];
one=mon[0,0,1]; aa=mon[1,0,1];
product[f_,g_] := Table[Expand[Sum[f[[k+1,m+1]] g[[i-k+1,n-m+1]],
   {k,0,i},{m,0,n}]],{i,0,1},{n,0,3}];
prod[fs__] := Fold[product,{fs}];
expJet[u_] := With[{u2=product[u,u]},one+u+u2/2+product[u2,u]/6];
dx[u_] := (# Range[0,3]& /@ u) + D[u,lg]; (* lg=log rho for log branches *)
dz[u_] := D[u,z];
js=1-z^2;

(* Divide the static action by 2 e^x sqrt(Omega) and discard boundaries.
   With T,Z,J as below the resulting function is G T + R Z + E J + K J^2.
   The reduced curvature follows by the Gauss relation on x=constant S^2,
   and X=h^ij d_i V d_j V contributes 2X/U+4a X^2/U^3 to the action.
   The expressions below are its ordinary and momentum derivatives.
   The weight e^x gives -1-d/dx in the Euler derivative. *)
eoms[fields_] := Module[{u,b,c,p,g,rr,ee,kk,beta,chi,ur,cr,uz,bz,cz,pz,
   w,jr,ja,j,gg,zz,ej,kj2,qeff,part0,partX,partZ,ep},
  {u,b,c,p}=fields; ur=dx[u]; cr=dx[c];
  {uz,bz,cz,pz}=dz /@ fields;
  g=prod[one+2aa,expJet[u+b]];
  rr=prod[one-2aa,expJet[2c-b+u]];
  ee=prod[one-2aa,expJet[b+2c-u]];
  kk=prod[2aa,expJet[b+2c-3u]];
  beta=prod[one-2aa,expJet[-2b]];
  chi=prod[one+2aa,expJet[-2c]];
  w=one+p+dx[p]; jr=prod[beta,w,w]; ja=js prod[chi,pz,pz]; j=jr+ja;
  gg=prod[g,one+js (prod[bz+uz,cz]+prod[uz,bz])];
  zz=prod[rr,prod[cr,cr]+2prod[one+ur,cr]];
  ej=prod[ee,j]; kj2=prod[kk,j,j]; qeff=ee+2prod[kk,j];
  ep=2prod[qeff,beta,w];
  part0={gg+zz-ej-3kj2, gg-zz+ej+kj2-2prod[qeff,jr],
       2zz+2ej+2kj2-2prod[qeff,ja], ep};
  partX={2prod[rr,cr],nil,2prod[rr,one+cr+ur],ep};
  partZ={js prod[g,cz+bz],js prod[g,cz+uz],js prod[g,bz+uz],2js prod[qeff,chi,pz]};
  Expand[part0-partX-(dx /@ partX)-(dz /@ partZ)]
];

(* Extract Legendre coefficients by exact monomial integration. *)
project[p_,l_] := (2l+1) Total[MapIndexed[If[OddQ[First[#2]],#1/First[#2],0]&,
    CoefficientList[Expand[p LegendreP[l,z]],z]]];
empty=ConstantArray[nil,4];
mode[i_,n_,l_,amps_]:= mon[i,n,# LegendreP[l,z]]& /@ amps;
component[eq_,i_,n_,l_]:= project[#,l]& /@ eq[[All,i+1,n+1]];
matrix[n_,l_] := matrix[n,l]=Transpose[Table[
  component[eoms[mode[0,n,l,UnitVector[4,k]]],0,n,l],{k,4}]];
(* Linear equations at arbitrary indicial power. The n=1,2,3 values
   are checked directly against the exact-action radial coefficients. *)
symbolicMat[nu_,l_]:=Module[{k=l(l+1),u,b,c,p,w},
 w=(1+nu)p;
 CoefficientArrays[{2u+2b-2c-2nu^2 c-2w+k(c+b),
   2u+2b-2c-2nu c-2w+k(c+u),
   4nu c+2(-b+2c-u+2w)-2(1+nu)(2c-b+u+nu c+nu u)+k(b+u),
   2nu(b-2c+u-w)+2k p},{u,b,c,p}][[2]]//Normal];
assert[Union[Flatten[eoms[empty]]]==={0},"throat background"];
log["n=1 physical and gauge null spaces (A,B,C,P); ell=0,2", NullSpace[matrix[1,#]]& /@ {0,2}];

(* The spherical radial-coordinate freedom at n=1,2 is fixed by B0=0.
   Parameterize the physical spherical coefficient by C0, the quadrupole by P2.
   Set both amplitudes' O(a) normalization corrections to zero. *)
solveLevel[mat_,s_,constraints_] := Module[{vars=Array[var,4], rules},
  rules=Solve[Join[Thread[mat.vars==-s],constraints /. v[k_]:>vars[[k]]],vars];
  assert[Length[rules]===1 && FreeQ[vars /. First[rules],var],"unique forced solution"];
  vars /. First[rules]
];
compute[sph_, quad_, returnFields_:False] := Module[{fields=empty,eq,sol,cc,source,tests,
    projections,lowResidual,kern,pairings,mult},
  Do[
    eq=eoms[fields];
    Do[
      cc=Switch[{n,ell},
        {1,0},{v[2]==0,v[3]==If[i==0,sph,0]},
        {1,2},{v[4]==If[i==0,quad,0]},
        {2,0},{v[2]==0}, _,{}];
      source=component[eq,i,n,ell];
      sol=solveLevel[matrix[n,ell],source,cc];
      fields=fields+mode[i,n,ell,sol],{ell,0,2n,2}],
    {n,1,2},{i,0,1}];
  eq=eoms[fields];
  lowResidual=Union[Flatten[eq[[All,All,1;;3]]]];
  assert[lowResidual==={0},"all lower weights vanish pointwise"];
  (* The classical n=3 solution, including its nonresonant modes, is
     needed before projecting the O(a) residual. At a resonance choose
     the unperturbed free n=3 tidal datum to have P=0. *)
  Do[
    cc=Switch[ell,0,{v[2]==0},2|4,{v[4]==0},_,{}];
    sol=solveLevel[matrix[3,ell],component[eq,0,3,ell],cc];
    fields=fields+mode[0,3,ell,sol],{ell,0,6,2}];
  eq=eoms[fields];
  assert[Union[Flatten[eq[[All,1,All]]]]==={0},"complete two-derivative cubic solution"];
  (* First-order solvability projections with exact left null vectors. *)
  tests=Table[First[NullSpace[Transpose[matrix[3,l]]]],{l,{2,4}}];
  projections=MapThread[Dot,{tests,component[eq,1,3,#]& /@ {2,4}}];
  If[returnFields,
    kern=First[NullSpace[matrix[3,#]]]& /@ {2,4};
    pairings=Table[tests[[k]].(D[symbolicMat[nu,{2,4}[[k]]],nu]/.nu->3).kern[[k]],{k,2}];
    mult=-projections/pairings;
    Do[fields=fields+mode[1,3,{2,4}[[k]],lg mult[[k]] kern[[k]]],{k,2}];
    eq=eoms[fields];
    Do[cc=Switch[ell,0,{v[2]==0},2|4,{v[4]==0},_,{}];
       sol=solveLevel[matrix[3,ell],component[eq,1,3,ell],cc];
       fields=fields+mode[1,3,ell,sol],{ell,0,6,2}];
    assert[Union[Flatten[eoms[fields]]]==={0},"full reduced equations with log solution"];
    Return[fields]];
  {projections,tests}
];
samples=Table[compute[ss,1],{ss,{-1,0,1,2}}];
poly=Expand[InterpolatingPolynomial[Transpose[{{-1,0,1,2},#}],ss]]& /@ Transpose[samples[[All,1]]];
log["Left tests on radial Euler equations for ell 2,4",samples[[1,2]]];
log["Projected EFT n=3 residuals for (spherical datum, quadrupole)=(s,1)",poly];
log["Check at two independent amplitudes",{compute[0,2][[1]],compute[1,0][[1]]}];
assert[And@@Flatten[Table[symbolicMat[n,l]==matrix[n,l],{n,1,3},{l,{2,4}}]],"indicial matrix polynomial"];
right=First[NullSpace[matrix[3,#]]]& /@ {2,4};
denom=Table[samples[[1,2,k]].(D[symbolicMat[nu,{2,4}[[k]]],nu]/.nu->3).right[[k]],{k,2}];
amp=MapThread[Expand[-#1/#2]&,{poly,denom}];
scalar=MapThread[Expand[#1({4,4,0,-16}.#2)]&,{amp,right}];
log["Right vectors at n=3 and indicial derivative pairings",{right,denom}];
log["F^2 coefficients of a rho^3 log(rho), ell=2,4 for Q=1",scalar];
(* Lift the tested axisymmetric maps by SO(3). Each output V2,V4 occurs
   with multiplicity one in Sym^2 V2 and Sym^3 V2. Here T=-8Q denotes
   the angular coefficient of the leading rho term in F^2. *)
y2=LegendreP[2,z];
log["Legendre calibration of projector maps (Pi2(T^2),Pi2(T^3),Pi4(T^3))",
   {project[y2^2,2],project[y2^3,2],project[y2^3,4]}];
weightMultiplicity[p_,ell_] := Count[Total /@ Select[Tuples[Range[-2,2],p],OrderedQ],ell];
outputMultiplicity=Table[weightMultiplicity[p,l]-weightMultiplicity[p,l+1],{p,{2,3}},{l,{2,4}}];
assert[outputMultiplicity==={{1,1},{1,1}},"angular equivariant map uniqueness"];
log["Sym^2 and Sym^3 copies of (V2,V4)",outputMultiplicity];
lifted={Coefficient[scalar[[1]],ss,2]/(-8),
   Coefficient[scalar[[1]],ss,1]/((-8)^2 project[y2^2,2]),
   Coefficient[scalar[[1]],ss,0]/((-8)^3 project[y2^3,2]),
   Coefficient[scalar[[2]],ss,0]/((-8)^3 project[y2^3,4])};
log["SO(3) F^2 coefficients of s^2 T, s Pi2(T^2), Pi2(T^3), Pi4(T^3)",lifted];

(* Second route: reconstruct the full Ricci tensor from the 3D spatial
   Christoffels and the 4D static lapse identity. Check the time, radial,
   mixed, polar-angle, and azimuthal Einstein equations and Maxwell directly.
   The x-z and tracefree-sphere equations were absent from the gauge-fixed
   action. The calculation keeps z and log rho symbolic. *)
fullResidual[fields_] := Module[{u,b,c,p,g,ig,dcoord,pair,christ,ric,logGrad,hess,
    el,el2,hat,cl,spatial,eqT,eqA,measure,normalize,div,dim=3,indexPairs},
 {u,b,c,p}=fields;
 g={prod[one+2aa,expJet[2b]],prod[one-2aa,expJet[2c]]/js,
       js prod[one-2aa,expJet[2c]]};
 ig={prod[one-2aa,expJet[-2b]],js prod[one+2aa,expJet[-2c]],
       prod[one+2aa,expJet[-2c]]/js};
 dcoord[i_,v_]:=Switch[i,1,dx[v],2,dz[v],3,nil];
 pair[i_,j_]:=If[i==j,g[[i]],nil];
 normalize[x_] := Map[Factor,x,{2}];
 christ[k_,i_,j_]:=christ[k,i,j]=normalize[prod[ig[[k]],
   dcoord[i,pair[k,j]]+dcoord[j,pair[k,i]]-dcoord[k,pair[i,j]]]/2];
 ric[i_,j_]:=normalize[Sum[dcoord[k,christ[k,i,j]]-dcoord[j,christ[k,i,k]]
   +Sum[prod[christ[k,i,j],christ[m,k,m]]-prod[christ[m,i,k],christ[k,j,m]],{m,dim}],{k,dim}]];
 logGrad={one+dx[u],dz[u],nil};
 hess[i_,j_]:=normalize[dcoord[i,logGrad[[j]]]+prod[logGrad[[i]],logGrad[[j]]]
   -Sum[prod[christ[k,i,j],logGrad[[k]]],{k,dim}]];
 el=prod[one-aa,expJet[-u],#]& /@ {one+p+dx[p],dz[p],nil};
 el2=normalize[Sum[prod[ig[[k]],el[[k]],el[[k]]],{k,dim}]];
 hat=one+4prod[aa,el2]; cl=el2+6prod[aa,el2,el2];
 indexPairs={{1,1},{1,2},{2,2},{3,3}};
 spatial=Map[Function[ij,With[{i=ij[[1]],j=ij[[2]]},normalize[
     ric[i,j]-hess[i,j]+2prod[hat,el[[i]],el[[j]]]-prod[pair[i,j],cl]]]],indexPairs];
 eqT=normalize[Sum[prod[ig[[k]],hess[k,k]],{k,dim}]-el2-2prod[aa,el2,el2]];
 measure=expJet[b+2c];
 eqA=normalize[Sum[dcoord[k,prod[measure,hat,ig[[k]],el[[k]]]],{k,dim}]];
 Join[{eqT},spatial,{eqA}]
];
(* Independent full tensor check for enough independent cubic amplitude
   pairs to span s^3,s^2 Q,s Q^2,Q^3; the resulting level-three source
   is homogeneous because every nonlinear product has total radial weight. *)
Do[With[{fields=compute[ssample,1,True]},
   full=fullResidual[fields];
   log["Independent full E_tt,E_xx,E_xz,E_zz,E_phiphi,Maxwell; (s,Q)="<>
      ToString[{ssample,1},InputForm],Union[Flatten[#]]& /@ full];
   assert[Union[Flatten[full]]==={0},"covariant EOM including shear/shift"]],{ssample,{-1,0,1,2}}];
Export[FileNameJoin[{outDir,"bg_level3_results.txt"}],StringRiffle[lines,"\n"]<>"\n","Text"];
Print[StringRiffle[lines,"\n"]];
End[];
