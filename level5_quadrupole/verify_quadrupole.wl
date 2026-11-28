(* Run inside the delivery folder with Get["verify_quadrupole.wl"].
   The input consists only of three nonlinear source rows from orders 0--4.
   All integrals, source components, and the indicial division are exact. *)
Begin["LevelFiveQuad`Private`"];
ClearAll["LevelFiveQuad`Private`*"];
root = DirectoryName[$InputFileName];
check[condition_, label_] := If[!TrueQ[condition], Print["Failed ", label]; Abort[]];
source = Import[FileNameJoin[{root, "A5", "pure_sources.json"}], "RawJSON"];
(* q=1. p and w are conjugate stereographic variables on the real section.
   Restore q^5 at the end by homogeneity. *)
active[0] = -1-t;
active[2] = active[-2] = 1-t;
active[_Integer] = 0;
rot[m_] := rot[m] = Expand[Sum[Binomial[2-m,i] Binomial[2+m,k] (-1)^k *
   p^i w^k active[m+i-k], {i,0,2-m}, {k,0,2+m}]];
check[Expand[rot[0] - ((p+w)^2 - t (p-w)^2 - (1+t)(1-p w)^2)] === 0,
   "Cartesian input fixes frame and Wigner normalization"];
term[{v_, factors_}] := Module[{},
   check[Total[factors[[All,4]]] == 5 &&
         And@@((#[[1;;2]] === {1,2})& /@ factors), "source homogeneity"];
   v Times@@((rot[#[[3]]]^#[[4]])& /@ factors)];
numerator[row_] := Expand[Total[term /@ row["terms"]]/row["denominator"]];
polys = numerator /@ Lookup[source, {"E11","E01","M1"}];
check[And@@((Expand[#-(# /. {p->w,w->p})] === 0)& /@ polys), "reality/reflection"];
check[And@@((Expand[#-(# /. {p->-p,w->-w})] === 0)& /@ polys), "even m"];

(* For the m-th Fourier component, p^(h+m) w^h/(1+pw)^10 times
   (1-u^2)^(m/2) becomes (1-u)^(h+m)(1+u)^(10-h)/2^10.
   Integration against d^m P_l(u)/du^m gives the coefficient of
   (X+iY)^m P_l^(m)(Z). Integrate the polynomial exactly on [-1,1]. *)
integral[f_] := CoefficientList[Expand[f],u] .
   Table[(1-(-1)^(j+1))/(j+1), {j,0,Exponent[Expand[f],u]}];
moment[l_,m_,h_] := moment[l,m,h] = (2l+1)/2 * (l-m)!/(l+m)! *
   integral[(1-u)^(h+m) (1+u)^(10-h) D[LegendreP[l,u],{u,m}]]/2^10;
project[f_,l_,m_] := Factor[Sum[moment[l,m,h] *
   Coefficient[Coefficient[f,p,h+m],w,h],{h,0,10-m}]];

mat = {{0,0,-s(s-1)/2,0},
   {(s+1)(s+2)/2,2(s+1),-s/2,(s+1)/2},
   {0,J-s(s+1),-s/2,1},{J,0,0,s-1}};
det = Factor[Det[mat]];
adj = Factor /@ ((det Inverse[mat])[[2]]);
check[Simplify[adj.mat-{0,det,0,0}] === {0,0,0,0}, "adjugate scalar row"];
slope[l_] := D[det,s] /. {s->5,J->l(l+1)};
lambda[l_,m_] := lambda[l,m] = Factor[
   -(adj . Append[project[#,l,m]& /@ polys,0])/D[det,s] /. {s->5,J->l(l+1)}];
(* Solve a second set of two-by-two systems independently here. Project
   Q^5 and Q [Pi_2(Q^2)]^2 by the same integrals as the nonlinear sources.
   The quadratic projection gives (4/7) n.(S^2 - Tr[S^2]/3).n. *)
eig = {1,t,-1-t};
inv2 = eig.eig;
cart = {p+w, (p-w)/I, 1-p w};
b = Expand[(eig^2 - inv2/3).(cart^2)];
basis = Expand /@ {rot[0]^5, (4/7)^2 rot[0] b^2 (1+p w)^4};
coeffs[l_] := coeffs[l] = Module[{poles, design, rhs, sol},
   poles = project[#,l,0]& /@ basis;
   design = Table[poles /. t->shape, {shape,{0,1}}];
   rhs = Table[lambda[l,0] /. t->shape, {shape,{0,1}}];
   check[Det[design] != 0, "independent covariants"];
   sol = LinearSolve[design,rhs];
   Do[check[Expand[lambda[l,m]-sol.(project[#,l,m]& /@ basis)] === 0,
      {"covariant projection",l,m}],{m,0,l,2}];
   sol];
degrees = {4,6};
asText[f_] := ToString[f,InputForm];
(* Parenthesize before multiplication when parsing these polynomial strings. *)
result = <|
   "input" -> "A5/pure_sources.json (lower levels only)",
   "kernel_version" -> $Version,
   "determinant" -> asText[det],
   "raw_determinant_slopes" -> (slope /@ degrees),
   "angular_basis" -> "(X+iY)^m d^m P_l(Z)/dZ^m, equal negative m amplitude",
   "q" -> 1,
   "a" -> Association[Table[ToString[l]->Association[
      Table[ToString[m]->asText[lambda[l,m]],{m,0,l,2}]],{l,degrees}]],
   "projection_coefficients" -> Association[Table[ToString[l]->(asText /@ coeffs[l]),{l,degrees}]],
   "axis_all_components_zero" -> And@@Flatten[Table[
      (lambda[l,m] /. t->ax)===0,{l,degrees},{m,0,l,2},{ax,{-2,-1/2,1}}]]
   |>;
check[result["axis_all_components_zero"],"axisymmetric controls"];
Export[FileNameJoin[{root,"wolfram_quadrupole.json"}],result,"RawJSON"];
End[];
LevelFiveQuad`Private`result
