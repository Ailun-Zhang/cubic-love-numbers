(* Full 4-D static polar quadrupole for R-X+a X^2, X=F_ab F^ab.
   Geometrized electric flux, horizon areal radius 1, x=R-1 > 0.
   Sign conventions R_ab=R^c_acb, F_rt=+E. See result for the
   coefficient at first order in both a and the tidal quadrupole. *)
Begin["DiagF4`"];
ClearAll["DiagF4`*"];
coords = {t, R, z, ph};
y = (3 z^2 - 1)/2;
gb = DiagonalMatrix[{-f[R], 1/f[R], R^2/(1-z^2), R^2 (1-z^2)}];
dg = DiagonalMatrix[Diagonal[gb] {h[R], -h[R], k[R], k[R]} y];
gi = DiagonalMatrix[1/Diagonal[gb]];
di = -gi.dg.gi;
field = ConstantArray[0,{4,4}]; field[[2,1]] = e[R]; field[[1,2]] = -e[R];
pert = ConstantArray[0,{4,4}]; pert[[2,1]] = p'[R] y; pert[[1,2]] = -p'[R] y;
pert[[3,1]] = p[R] D[y,z]; pert[[1,3]] = -pert[[3,1]];
connectionParts[mat_] := Table[
 D[mat[[j,m]],coords[[i]]]+D[mat[[i,m]],coords[[j]]]-D[mat[[i,j]],coords[[m]]],
 {m,4},{i,4},{j,4}];
baseGamma = Simplify[gi.connectionParts[gb]/2];
deltaGamma = Simplify[(di.connectionParts[gb]+gi.connectionParts[dg])/2];
dRic[i_,j_] := Sum[
 D[deltaGamma[[m,i,j]],coords[[m]]] - D[deltaGamma[[m,i,m]],coords[[j]]] +
 Sum[deltaGamma[[m,m,n]] baseGamma[[n,i,j]]+baseGamma[[m,m,n]] deltaGamma[[n,i,j]]-
     deltaGamma[[m,j,n]] baseGamma[[n,i,m]]-baseGamma[[m,j,n]] deltaGamma[[n,i,m]],
     {n,4}],{m,4}];
ub = -Tr[gi.field.gi.field];
du = Simplify[-2 Tr[gi.field.gi.pert+di.field.gi.field]];
ff = field.gi.Transpose[field];
df = pert.gi.Transpose[field]+field.gi.Transpose[pert]+field.di.Transpose[field];
dMatter = 2 (1-2 a ub) df-4 a du ff+(-ub/2+3 a ub^2/2) dg+
          (-du/2+3 a ub du) gb;
atPoint[expr_] := Factor[expr /. z->1/2];
rows = {
 atPoint[(dRic[2,3]-dMatter[[2,3]])/D[y,z]],
 atPoint[(dRic[1,1]-dMatter[[1,1]])/(f[R] y)],
 atPoint[(dRic[2,2]-dMatter[[2,2]]) f[R]/y],
 atPoint[((dRic[3,3]-dMatter[[3,3]])(1-z^2)+(dRic[4,4]-dMatter[[4,4]])/(1-z^2))/(2 R^2 y)],
 atPoint[((dRic[3,3]-dMatter[[3,3]])(1-z^2)-(dRic[4,4]-dMatter[[4,4]])/(1-z^2))],
 D[R^2 ((1+12 a e[R]^2)p'[R]+(1+4 a e[R]^2)e[R]k[R]),R]-
     6 (1+4 a e[R]^2)p[R]/f[R]
};
(* Classical exact slow tide, a(R)=A_t/(R-1) = Q x+... in the
   normalization of the Letter, Q=1 for the calculation. *)
classicalH[x_] := x (1/(1+x)-(1+x));
classicalK[x_] := 4 x-classicalH[x];
classicalP[x_] := x^2 (1+1/(1+x)^2)/2;
(* Change of variables applied to functions and their derivatives. *)
subRad[sy_,ex_] := Table[Derivative[j][sy][R]-> D[ex,{x,j}],{j,0,2}];
replaceRows[fr_,er_,hr_,kr_,pr_] := rows /. Flatten[{
  subRad[f,fr],subRad[e,er],subRad[h,hr],subRad[k,kr],subRad[p,pr]}] /. R->1+x;
f0 = x^2/(1+x)^2;
f1 = -8/(5(1+x))+2/(1+x)^2-2/(5(1+x)^6);
e0 = 1/(1+x)^2;
e1 = e0-4/(1+x)^6;
baseCheck = FullSimplify[replaceRows[f0,e0,classicalH[x],classicalK[x],classicalP[x]] /. a->0];
(* The angular index of the slow tide is an l=2 spherical harmonic.
   Both radial boundary conditions and the t normalization fix x.
   Fix the electric normalization of Q by setting its first-order
   change at x^2 in p equal to zero. A free fast coefficient remains.
   Let x^n log x be independent from x^n at each radial weight. *)
ans[sym_,power_] := Sum[cc[sym,i] x^(power+i),{i,0,2}]+
           ll[sym] x^(power+2) Log[x];
h1 = ans[h,1]; k1 = ans[k,1]; p1 = ans[p,2];
(* Perturb backgrounds and fields without generating symbolic
   denominators at finite a; the equations are truncated at O(a). *)
Clear[expandFirst];
expandFirst[row_] := Together[D[row,a] /. a->0];
rows1 = expandFirst /@ replaceRows[f0+a f1,e0+a e1,
    classicalH[x]+a h1,classicalK[x]+a k1,classicalP[x]+a p1];
(* For level n the rr,tt,angular equations are x^n, rA and Maxwell x^(n-1). *)
rWeights={0,1,1,1,1,0};
jets=MapThread[Function[{expr,start},Table[
  Together[SeriesCoefficient[expr /. Log[x]->log,{x,0,m}]],{m,start,start+2}]],
 {rows1,rWeights}];
vars=Join[Flatten[Table[cc[j,i],{j,{h,k,p}},{i,0,2}]],ll/@{h,k,p}];
eq=DeleteCases[DeleteDuplicates[Flatten[(CoefficientList[#,log]& /@ Flatten[jets])]],0];
fits=Solve[Join[Thread[eq==0],{cc[p,0]==0,cc[p,2]==0}],vars];
If[Length[fits]=!=1,Print["Fit failure ",fits]; Abort[]];
fit=First[fits];
leadingLog=({ll[h],ll[k],ll[p]}/.fit);
verification=FullSimplify[eq/.fit];
noLogFit=Solve[Join[Thread[eq==0],Thread[(ll /@ {h,k,p})==0]],vars];
(* At first order g_tt*g_RR=-1 guarantees R-1 is affine to O(tide).
   Orthogonal angular velocity is first order. Its effect on dR/dlambda
   and on a background scalar via the angular relabelling is quadratic. *)
scalarLog = -16 Last[leadingLog];
result=<|"two derivative six residuals"->baseCheck,
 "four derivative number of coefficients checked"->Length[eq],
 "max absolute retained equation residual"->Max[Abs[verification]],
 "solutions with all logs forbidden"->Length[noLogFit],
 "O(a) normalized solution coefficients"->fit,
 "x^3 Log[x] relative metric h,k and x^4 Log[x] potential"->leadingLog,
 "x^3 Log[x] F^2 coefficient per a Q"->scalarLog|>;
End[];
DiagF4`result
