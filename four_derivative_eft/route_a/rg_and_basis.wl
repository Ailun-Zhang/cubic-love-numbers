(* General two-scale response, holographic source convention and basis change. *)
Begin["RNRGCheck`"];
ClearAll["RNRGCheck`*"];
assume=Element[{t,u,v,lam},Reals] && u!=v;
amp=lam (Exp[(4+u)t]-Exp[(4+v)t])/(u-v);
stripped=amp Exp[-4t];
checks={
  FullSimplify[D[amp,t]-(4+v)amp-lam Exp[(4+u)t],assume],
  FullSimplify[D[stripped,t]-v stripped-lam Exp[u t],assume],
  lam Exp[(4+v)t](SeriesCoefficient[Exp[h t],{h,0,1}]-t),
  FullSimplify[(amp/.t->0),assume],
  (* A change of coordinate on source space shifts the beta coefficient by kappa (u-v). *)
  FullSimplify[D[stripped+kap Exp[u t],t]-v(stripped+kap Exp[u t])-
               (lam+kap(u-v))Exp[u t],assume]};
eta=DiagonalMatrix[{-1,1,1,1}];
(* An electric field along axis 1, magnetic field in the 1,3 plane. *)
field={{0,-e,0,0},{e,0,b2,0},{0,-b2,0,b1},{0,0,-b1,0}};
xinv=Tr[Transpose[field].eta.field.eta];
y2=(4 e b1)^2;
stress=field.eta.Transpose[field];
ric=2(stress-xinv eta/4);
basisChecks={Expand[Tr[MatrixPower[eta.field,4]]-xinv^2/2-y2/4],
  Expand[2 Tr[eta.ric.eta.stress]-xinv^2-y2]};
checks=Join[checks,basisChecks];
If[checks=!=ConstantArray[0,7],Print[checks];Abort[]];
ans={"full radial equation, stripped beta, resonant limit, matching, finite scheme change, and two 4D field identities"->checks,
  "common small-shift series after division by lambda exp(4t)"->
    Factor[Normal[Series[Exp[h u t]-Exp[h v t],{h,0,3}]]/(h(u-v))]};
If[StringQ[$InputFileName] && $InputFileName!="",
  Export[FileNameJoin[{DirectoryName[$InputFileName],"rg_and_basis_output.txt"}],
    StringRiffle[ToString[#,InputForm]&/@ans,"\n"],"Text"]];
End[];
RNRGCheck`ans
