(* Independent linear exterior check.  M=Q=1, r>0; x=cos(theta) in (-1,1).
   Mode l is projected in ALL tensor components before checking the equations.
   Returns a printable short report and throws a labelled failure on any error.
   From a kernel: Get["absolute/path/linear_weyl_check.wl"]. *)
Catch[Module[{lines={}, check, r,x,z,l,n,rad,f,b,R0,lap,deltaH,deltaQ,p,k,
  shift,shear,aW,aG,gN,gE,upper,lower,cut,dv,leading,coFast,trace,tf,
  kW,y,pt,kt,groups,rec,metric,inverse,met1,pot0,pot1,vars,coords,
  gamma0,gamma1,ric0,ric1,f0,f1,fi0,fi1,inv1,ems0,ems1,scalar0,scalar1,
  sqrt0,dsqrt,ein,max,res,calc,pp,grad,yy,norm,j,yxx,deg},
 check[label_, expr_]:=If[TrueQ[expr],AppendTo[lines,label<>"  PASS"],
     Throw["FAILED: "<>label<>"  "<>ToString[expr,InputForm]]];
 R0=1+r; n=r/R0;
 lap[v_,ll_]:=D[r^2 D[v,r],r]/r^2-ll(ll+1)v/r^2;
 deltaH=f r^l+b r^(l-2)/(2l-1); deltaQ=b r^l;
 check["Flat harmonic difference and sourced potential, all integer l>=2",
   FullSimplify[{lap[deltaQ,l],lap[deltaH,l]+2 deltaQ/r^4}=={0,0},
      Assumptions->r>0&&Element[l,Integers]&&l>=2]];
 p=-n deltaH-deltaQ/n;
 aW=-n^2 deltaH+deltaQ;
 gN=-b-f; gE=b-f;
 k=-4l b r^(l-1)/(2l-1);
 shift=4 b r^l/(2l-1);
 shear=8 b r^(l-1)/((l-1)(2l-1));
 aG=r^(l-1)(b(1+3/((2l-1)R0^2))-f r^2/R0^2);
 dv=-2f r^(l-1)R0-2b r^(l-2)R0(2(l-1)+(2l-1)r)/(2l-1);
 leading=2(l+1)b/(2l-1); coFast=9b/(2l-1)-f;
 check["Gaussian null radial transformation, analytic V' and full electric profile",
  FullSimplify[{D[shift,r]+k,(2p-k)/n^2-dv,aG-(aW+D[n,r]shift)/r}=={0,0,0},
              Assumptions->r>0&&Element[l,Integers]&&l>=2]];
 check["Tidal moments, raw leading slow and fast amplitudes",
  {Limit[n p/r^l,r->Infinity,Assumptions->Element[l,Integers]&&l>=2],
   Limit[aW/r^l,r->Infinity,Assumptions->Element[l,Integers]&&l>=2],
   Normal[Series[PowerExpand[aG/r^(l-1)],{r,0,2}]]}//
    Function[v,FullSimplify[v=={gN,gE,leading-6b r/(2l-1)+coFast r^2},
    Assumptions->Element[l,Integers]&&l>=2]]];
 check["Moment determinant is nonzero on l>=2",
  FullSimplify[Det[D[{leading,coFast}/.{b->(upper-lower)/2,
     f->-(upper+lower)/2},{{lower,upper}}]]==-(l+1)/(2l-1),
   Assumptions->l>=2]];
 check["Two-axis elementary flatness requires zero independent dipole",
   With[{kap=pt-4 b x},{D[kap,x],(kap/.x->1)-(kap/.x->-1)}=={-4b,-8b}]];
 (* Tensor harmonics on the axis seed: compare both Weyl quadratures and
    project the theta-theta shear onto P_l^2 by its orthogonality. *)
 Do[
  y=LegendreP[deg,x];
  kW=4deg b r^(deg-1)(LegendreP[deg-2,x]-y)/(2deg-1);
  rec={r D[kW,r]-4b r^(deg-1)(1-x^2)(x D[y,x]-deg y),
       D[kW,x]+4b r^(deg-1)(deg x y+(1-x^2)D[y,x])};
  check["Weyl radial and angular quadratures, l="<>ToString[deg],
    Expand[rec]=={0,0}];
  norm=Integrate[y^2,{x,-1,1}];
  trace=Integrate[kW y,{x,-1,1}]/norm;
  tf=(1-x^2)D[y,{x,2}]/2;
  check["Scalar and spin-two tensor projections, l="<>ToString[deg],
   Simplify[{trace,Integrate[kW tf,{x,-1,1}]/Integrate[tf^2,{x,-1,1}]}==
    ({k,shear}/.l->deg)]],{deg,2,5}];

 (* Build the variations of all four-dimensional Einstein and Maxwell
    components directly, in static coordinates (t,r,x,phi). No use of
    the scalar or quadrature equations in this independent residual. *)
 vars={Unique["time"],r,x,Unique["phi"]};
 metric=DiagonalMatrix[{-n^2,1/n^2,R0^2/(1-x^2),R0^2(1-x^2)}];
 inverse=Simplify[Inverse[metric]];
 sqrt0=R0^2; pot0=n;
 gamma0=Table[Factor[Sum[inverse[[i,m]] (D[metric[[m,j]],vars[[h]]]+
   D[metric[[m,h]],vars[[j]]]-D[metric[[j,h]],vars[[m]]])/2,{m,4}]],
   {i,4},{j,4},{h,4}];
 f0=Table[KroneckerDelta[j,1]D[pot0,vars[[i]]]-
       KroneckerDelta[i,1]D[pot0,vars[[j]]],{i,4},{j,4}];
 fi0=inverse.f0.inverse;
 scalar0=Total[Flatten[f0 fi0]];
 calc[ll_,fa_,ba_]:=Module[{subs={l->ll,b->ba,f->fa},q,jj,tss,ph,n1,
    fac=Factor,nonzero},
   q=LegendreP[ll,x]; jj=ll(ll+1);
   tss=If[ll==1,0,shear/.subs];
   pp=p/.subs; kt=k/.subs;
   pot1=(aW/.subs)q;
   (* D_theta D_theta q + j(j+1)q/2 = (1-x^2) q''/2. *)
   yy=(1-x^2)D[q,{x,2}]/2;
   met1=DiagonalMatrix[{-2n^2 pp q,2(kt-pp)q/n^2,
    R0^2((kt-2pp)q+tss yy)/(1-x^2),
    R0^2(1-x^2)((kt-2pp)q-tss yy)}];
   inv1=-inverse.met1.inverse;
   dsqrt=sqrt0 Tr[inverse.met1]/2;
   gamma1=Table[fac[Sum[
       inv1[[i,m]](D[metric[[m,j]],vars[[h]]]+D[metric[[m,h]],vars[[j]]]-
             D[metric[[j,h]],vars[[m]]])+
       inverse[[i,m]](D[met1[[m,j]],vars[[h]]]+D[met1[[m,h]],vars[[j]]]-
             D[met1[[j,h]],vars[[m]]]),{m,4}]/2],{i,4},{j,4},{h,4}];
   ric1=Table[fac[Sum[D[gamma1[[m,i,j]],vars[[m]]]-
      D[gamma1[[m,i,m]],vars[[j]]]+Sum[
       gamma1[[m,i,j]]gamma0[[o,m,o]]+gamma0[[m,i,j]]gamma1[[o,m,o]]-
       gamma1[[o,i,m]]gamma0[[m,j,o]]-gamma0[[o,i,m]]gamma1[[m,j,o]],
       {o,4}],{m,4}]],{i,4},{j,4}];
   f1=Table[KroneckerDelta[j,1]D[pot1,vars[[i]]]-
        KroneckerDelta[i,1]D[pot1,vars[[j]]],{i,4},{j,4}];
   fi1=inv1.f0.inverse+inverse.f1.inverse+inverse.f0.inv1;
   scalar1=Total[Flatten[f0 fi1+f1 fi0]];
   ems1=2(f1.inverse.Transpose[f0]+f0.inv1.Transpose[f0]+
    f0.inverse.Transpose[f1]-(met1 scalar0+metric scalar1)/4);
   ein=Map[fac,ric1-ems1,{2}];
   max=Table[fac[Sum[D[dsqrt fi0[[i,j]]+sqrt0 fi1[[i,j]],vars[[i]]],
            {i,4}]],{j,4}];
   nonzero=DeleteCases[Flatten[{ein,max}],0];
   check["4D Einstein (10), Maxwell (4), l="<>ToString[ll]<>
     If[ll==1,", balanced fast",", arbitrary mixture"],nonzero=={}]];
 calc[1,1,0]; calc[2,f,b]; calc[3,f,b]; calc[4,f,b];
 StringRiffle[lines,"\n"]
]]
