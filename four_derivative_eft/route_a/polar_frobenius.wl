(* Subleading linear quadrupole and octupole on the full extremal background.
   Variational Frobenius recurrence, including the fast root at relative n=2.
   Basis and variables as in polar_indicial.wl, but z=R-Rh and x=Log[z].
   q=1 and A_t=V0(R)+z p. eta counts the Wilson coefficients a, d. *)
Begin["PolarFrobenius`"];
ClearAll["PolarFrobenius`*"];
(* Write N=z n Exp[u], B=b Exp[v], S=s Exp[w], Phi=Phi0+z p.
   Dilation derivatives of Log[N0], Log[B0], Log[S0] are h, bv, j.
   ee= d Phi0/dz. R_titj=N Hess_ij[N] in the stated static convention. *)
left={ul,vl,wl,pl}; right={ur,vr,wr,pr};
wave[h_] := sf cc^h left + tf cg^h right;
{u,v,w,p}=wave[0]; {ux,vx,wx,px}=wave[1]; uxx=wave[2][[1]];
prad=p+px; gr=u+2w-v; er=2w-u-v; ar=2w-3u-3v; dr=2w-u-3v;
g2=n s^2/b; em=2 s^2/(n b); aa=eta a 4 s^2/(n^3 b^3);
dd=eta d 4 s^2/(n b^3); hessian=h^2+hx-bv h;
(* Each pair gives a radial factor and a homogeneous quadratic field factor.
   The sum uses the static 3D Ricci reduction (boundary terms integrated by
   parts), F^2=-2 Grad[Phi]^2/N^2, and R_titj=N Hess_ij[N]. *)
terms={
  {2 n b,(u+v)^2/2+k ((u+v)w+u v)},
  {g2(4h j+2j^2),gr^2/2},{4g2(h+j),gr wx},{4g2 j,gr ux},
  {g2,4ux wx+2wx^2},
  {em ee^2,er^2/2},{em ee,2prad er},{em,prad^2},{2b/n,k p^2},
  {aa ee^4,ar^2/2},{aa ee^3,4prad ar},{aa ee^2,6prad^2},
  {8eta a ee^2/(n^3 b),k p^2},
  {dd ee^2 hessian,dr^2/2},{dd ee hessian,2prad dr},{dd hessian,prad^2},
  {dd ee^2 (2h-bv),dr ux},{dd ee^2,dr uxx},{-dd ee^2 h,dr vx},
  {dd ee (2h-bv),2prad ux},{dd ee,2prad uxx},{-dd ee h,2prad vx},
  {dd ee^2,ux^2-vx ux},{4eta d ee^2/(n b),k v u},
  {8eta d ee (h-j)/(n b),k p u},{8eta d ee/(n b),k p ux},
  {-8eta d ee h/(n b),k p v},{4eta d h j/(n b),k p^2}};

(* Corrected areal-coordinate exterior at fixed charge and infinity time. *)
rh=1-eta a; mass=1-eta (2a+d)/10; rr=rh+z;
fr=(1-2mass/rr+1/rr^2+eta(-4d/rr^4+7d mass/rr^5-(16d+2a)/(5rr^6)));
fb0=1/(1+z)^2; fb1=Factor[(D[fr,eta] /. eta->0)/z^2];
nHat=Factor[3d/(2(1+z)^4)+fb1/(2fb0)]; bHat=Factor[-fb1/(2fb0)];
sHat=-a/(1+z); ee0=1/(1+z)^2;
e1=2a/(1+z)^3+4d/(1+z)^5-(8a+9d)/(2(1+z)^6);
dz[x_]:=z D[x,z]; h0=1/(1+z); j0=z/(1+z);
rules={n->(1+eta nHat)/(1+z),b->(1+eta bHat)(1+z),s->1+z-eta a,
 ee->ee0+eta e1,h->h0+eta dz[nHat],hx->dz[h0]+eta dz[dz[nHat]],
 bv->j0+eta dz[bHat],j->j0+eta dz[sHat]};
radial=terms[[All,1]] /. rules;
radCoeff=Table[Map[Function[ww,With[{expr=Factor[If[ei==0,ww,D[ww,eta]] /. eta->0]},
  Table[SeriesCoefficient[expr,{z,0,zi}],{zi,0,2}]]],radial],{ei,0,1}];
fieldMatrix[q_]:=With[{hh=Expand[D[q,sf,tf]]},
 Table[Coefficient[Coefficient[hh,right[[i]]],left[[j]]],{i,4},{j,4}]];
field=fieldMatrix /@ terms[[All,2]];
mat[zi_,cp_,ei_]:=Map[Factor,radCoeff[[1+ei,All,1+zi]].(field /. {cc->cp,cg->-1-cp-zi,k->ell(ell+1)}),{2}];
solveGauge[mm_,ss_,pv_]:= Module[{xs=Array[g,4]},
 xs /. First[Solve[Join[Thread[mm.xs+ss==0],{Last[xs]==pv}],xs]]];
normalize[v_]:=v/Last[v];
invar[x_,ex_]:=-4((1+ex)x[[4]]-x[[1]]-x[[2]]);
checkMode[l_]:=Block[{ell=l,lo=l-1,hi=l+1,slow,fast,slowShift,mid,midShift,src0,
                      fastPart,src1,adjoint,logVec,logCoef,fastPartShift,checks},
slow=normalize[First[NullSpace[mat[0,lo,0]]]];
fast=normalize[First[NullSpace[mat[0,hi,0]]]];
slowShift=solveGauge[mat[0,lo,0],mat[0,lo,1].slow,0];
mid=LinearSolve[mat[0,l,0],-mat[1,lo,0].slow];
midShift=LinearSolve[mat[0,l,0],-mat[0,l,1].mid-mat[1,lo,0].slowShift-mat[1,lo,1].slow];
src0=mat[1,l,0].mid+mat[2,lo,0].slow;
fastPart=solveGauge[mat[0,hi,0],src0,0];
src1=Expand[mat[0,hi,1].fastPart+mat[1,l,0].midShift+mat[1,l,1].mid+
             mat[2,lo,0].slowShift+mat[2,lo,1].slow];
adjoint=First[NullSpace[Transpose[mat[0,hi,0]]]];
logVec=(D[mat[0,c,0],c] /. c->hi).fast;
logCoef=Factor[-adjoint.src1/(adjoint.logVec)];
fastPartShift=solveGauge[mat[0,hi,0],src1+logCoef logVec,0];
checks=Map[Factor,{
 mat[0,lo,0].slow,
 mat[0,lo,0].slowShift+mat[0,lo,1].slow,
 mat[0,l,0].mid+mat[1,lo,0].slow,
 mat[0,l,0].midShift+mat[0,l,1].mid+mat[1,lo,0].slowShift+mat[1,lo,1].slow,
 mat[0,hi,0].fastPart+src0, mat[0,hi,0].fast,
 mat[0,hi,0].fastPartShift+src1+logCoef logVec},{2}];
(* Scalar coefficient along the background exterior in these coordinates.
   For the logarithmic eigenmode and seed the gauge-invariant leading
   coefficients coincide with those in an affine Gaussian null radius
   normalized as z at zeroth derivative order. *)
{"ell"->l,"fixed charge q=1; z=R-Rh; variables u,v,w,p; p_slow=1, p_fast=1",
 "slow and fast GR eigenvectors"->{slow,fast},
 "O(eta) slow correction"->slowShift,"subleading GR coefficient"->mid,
 "subleading EFT correction"->midShift,"adjoint fast nullvector"->adjoint,
 "classical projected source"->(adjoint.src0),"EFT projected source"->Factor[adjoint.src1],
 "logarithmic derivative projection"->(adjoint.logVec),
 "coefficient fast z^(ell+1) log z (p_slow=1)"->logCoef,
 "coefficient z^(ell+1) log z of F^2 / slow z^(ell-1) coefficient of F^2"->
  Factor[invar[fast,hi]/invar[slow,lo] logCoef],
 "four EL residuals for each Frobenius equation"->checks}];
output=Join[checkMode[2],checkMode[3]];
result=StringRiffle[ToString[#,InputForm]& /@ output,"\n"];
If[StringQ[$InputFileName] && $InputFileName!="",
 Export[FileNameJoin[{DirectoryName[$InputFileName],"polar_frobenius_output.txt"}],result,"Text"]];
End[];
PolarFrobenius`result
