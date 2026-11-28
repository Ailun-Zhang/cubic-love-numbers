(* Static even electric spherical perturbations of geometric RN. Radius unit q.
   Metric -N^2 dt^2 + B^2 dx^2 + S^2 dOmega^2, x=log rho,
   N=sqrt(v1) Exp[x+u], B=sqrt(v1) Exp[v], S=sqrt(v2) Exp[w],
   A_t=Exp[x](1+p). v1=1+2(a+d), v2=1-2a. Dimensionless a,d
   multiply (F^2)^2 and Riemann_{ijkl} F^{ij} F^{kl} respectively.
   The electrostatic sector is time-reversal invariant with purely electric F.
   Quadratic action pairs modes rho^c and rho^(-1-c). Terms integrated
   against unit normalized Y^2 or Grad Y . Grad Y = K. *)
Begin["PolarIndicial`"];
ClearAll["PolarIndicial`*"];
left = {ul, vl, wl, pl}; right = {ur, vr, wr, pr};
wave[n_] := sf c^n left + tf (-1-c)^n right;
{u,v,w,p} = wave[0]; {ux,vx,wx,px}=wave[1]; uxx=wave[2][[1]];
ee=1+p+px;

(* The common density e^x and unit-sphere measure have been stripped off.
   Here the projected action is needed only to quadratic order in sf,tf. *)
grav = (2 v1 Exp[u+v] (1+k ((u+v)w+u v))
       +v2 Exp[u+2w-v] (4(1+ux)wx+2wx^2));
em = 2 v2/v1 Exp[2w-u-v] ee^2 + 2 k p^2;
quartic = 4 a v2/v1^3 Exp[2w-3u-3v] ee^4 + 8 a/v1^2 k p^2;
mixed = (4 d v2/v1^2 Exp[2w-u-3v] ee^2
          ((1+ux)^2+uxx-vx (1+ux)+v1/v2 k v u)
        + 8 d/v1 k p (u+ux-v));
(* Wedge-square invariant F*F is zero for the entire ansatz. *)
getMatrix[lag_] := Module[{bilinear},
   bilinear=Expand[D[lag,sf,tf] /. {sf->0,tf->0}];
   Table[Coefficient[Coefficient[bilinear,right[[i]]],left[[j]]],{i,4},{j,4}]
];
background={v1->1+2 e (a+d),v2->1-2 e a};
m0=getMatrix[grav+em] /. {v1->1,v2->1};
m1=(Map[Factor, D[getMatrix[grav+em] /. background,e] /. e->0,{2}]
       + (getMatrix[quartic+mixed] /. {v1->1,v2->1}));
(* The first variation of det is a column multilinear expression, also at roots. *)
detPair[x_,y_] := {Factor[Det[x]],Factor[Sum[
    Det[ReplacePart[x,i->y[[i]]]], {i,Length[x]}]]};
{p0,p1}=detPair[m0,m1];
(* At l=1 h_AB^TF is absent and the residual angular gauge sets w=0.
   Varying the three remaining fields gives the physical dipole determinant. *)
dipoleIndices={1,2,4};
{p0dip,p1dip}=detPair[m0[[dipoleIndices,dipoleIndices]] /. k->2,
                       m1[[dipoleIndices,dipoleIndices]] /. k->2];
f0=((c-ell+1)(c+ell)) ((c-ell-1)(c+ell+2));
casimir=c(c+1);
physical=casimir^2-2 (k+1)casimir+k(k-2);
shift[det0_,det1_,root_] := Factor[-det1/D[det0,c] /. root];
computed = {"basis q=1, a=(F^2)^2, d=Riemann FF; k=l(l+1)",
  "GR determinant" -> p0,
  "O(Wilson) determinant (includes corrected radii)"->p1,
  "GR determinant/physical Casimir polynomial" -> Factor[p0/physical],
  "O(Wilson) determinant/GR determinant" -> Factor[p1/p0],
  "GR physical polynomial factorization check" ->
      Factor[(physical /. k->ell(ell+1))-f0],
  "lower tower shift, ell>=2" -> shift[p0 /. k->ell(ell+1),p1 /. k->ell(ell+1),c->ell-1],
  "upper tower shift, ell>=2" -> shift[p0 /. k->ell(ell+1),p1 /. k->ell(ell+1),c->ell+1],
  "dipole gauge w=0; GR and O(Wilson) determinants"->{p0dip,p1dip},
  "physical dipole c=2 shift" -> shift[p0dip,p1dip,c->2],
  "five shifts (Q,D,O,3+,5-)"-> {
    shift[p0 /. k->6, p1 /. k->6, c->1],shift[p0dip,p1dip,c->2],
    shift[p0 /. k->12, p1 /. k->12,c->2],shift[p0 /. k->12,p1 /. k->12,c->4],
    shift[p0 /. k->30,p1 /. k->30,c->4]}};
result=StringRiffle[ToString[#,InputForm]& /@ computed,"\n"];
If[StringQ[$InputFileName] && $InputFileName!="",
 Export[FileNameJoin[{DirectoryName[$InputFileName],"polar_indicial_output.txt"}],result,"Text"]];
End[];
PolarIndicial`result
