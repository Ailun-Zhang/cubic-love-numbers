(* Run with Get[absolutePathToThisFile] or wolframscript -file bg_verify.wl.
   Length units, q>0, r>0, tensor signature (-+++). eta counts a and d.
   The metric is -n^2 f dt^2 + dr^2/f + s^2 dOmega^2, and A=u dt.
   All variations are taken before setting s=r. The b operator vanishes
   identically on every electric spherical field used in the variation. *)
Begin["RNBackgroundCheck`"];
ClearAll["RNBackgroundCheck`*"];
outDir = DirectoryName[$InputFileName];
logLines = {};
record[label_, value_] := AppendTo[logLines, label <> " = " <> ToString[value, InputForm]];
zeroCheck[label_, values_] := Module[{vs = Factor /@ Flatten[{values}]},
  record[label, vs]; If[!AllTrue[vs, # === 0 &], Print[label, " failed: ", vs]; Abort[]]];
orders[expr_] := (Factor /@ {expr /. eta -> 0, D[expr, eta] /. eta -> 0});
truncate[expr_] := With[{coeffs = orders[expr]}, coeffs[[1]] + eta coeffs[[2]]];

(* Construct the two curvature scalars directly from a 4D metric. *)
coords = {t, r, theta, phi};
metric = DiagonalMatrix[{-n[r]^2 f[r], 1/f[r], s[r]^2, s[r]^2 Sin[theta]^2}];
invMetric = Inverse[metric];
gamma[i_, j_, k_] := gamma[i, j, k] = Factor[Sum[invMetric[[i,l]]
    (D[metric[[l,k]], coords[[j]]] + D[metric[[l,j]], coords[[k]]]
     - D[metric[[j,k]], coords[[l]]])/2, {l,4}]];
riem[i_, j_, k_, l_] := riem[i,j,k,l] = Factor[
  D[gamma[i,l,j], coords[[k]]] - D[gamma[i,k,j], coords[[l]]]
  + Sum[gamma[i,k,h] gamma[h,l,j] - gamma[i,l,h] gamma[h,k,j], {h,4}]];
ricciScalar = FullSimplify[Sum[invMetric[[j,j]] riem[i,j,i,j], {i,4}, {j,4}]];
electric = u'[r]/n[r];
riemFF = Factor[4 metric[[1,1]] riem[1,2,1,2] (invMetric[[1,1]] invMetric[[2,2]] u'[r])^2];
baseR = -f''[r] - 3 n'[r] f'[r]/n[r] - 2 f[r] n''[r]/n[r];
warpR = (baseR + 2(1-f[r] s'[r]^2)/s[r]^2
   - 4/(s[r] n[r]) D[n[r] f[r] s'[r], r]);
zeroCheck["Warped scalar and Riemann FF versus coordinate curvature",
   {ricciScalar-warpR, riemFF+2 baseR electric^2}];

(* Fixed-flux radial construction. A Legendre transform eliminates u'
   at fixed q=1/4 dL/du'. After integration by parts the areal-gauge
   Routhian is n times a function linear in f and f'. *)
lag = n[r] s[r]^2 (ricciScalar + 2 electric^2 + eta (4 a electric^4+d riemFF));
flux = Factor[D[lag, u'[r]]/4];
zeroCheck["Exact electric displacement identity",
  flux - s[r]^2 electric (1+4 eta a electric^2-eta d baseR)];
routh = n[r] (2(1-f[r]-r f'[r])-2 q^2/r^2 + eta
   (4 a q^4/r^6 - 4 d q^2 f'[r]/r^3 + 24 d q^2 f[r]/r^4));
euler[ll_, h_] := Factor[D[ll,h[r]] - D[D[ll,h'[r]],r] + D[D[ll,h''[r]],{r,2}]];
f0 = 1 - 2 m/r + q^2/r^2;
f1 = -4 d q^2/r^4 + 7 d m q^2/r^5 - (16 d+2 a) q^4/(5 r^6);
n1 = 3 d q^2/(2 r^4);
efield = q/r^2 (1 + eta (4 d m/r^3 - (4 a+6 d) q^2/r^4));
potential = -q/r + eta (-d m q/r^4 + (8 a+9 d) q^3/(10 r^5));
profiles = {n -> Function[{rr}, Evaluate[(1+eta n1) /. r->rr]],
   f -> Function[{rr}, Evaluate[(f0+eta f1) /. r->rr]],
   u -> Function[{rr}, Evaluate[potential /. r->rr]], s -> Identity};
record["f(r), N(r), E(r) and A_t(infinity)=0", {f0+eta f1, 1+eta n1, efield, potential}];
zeroCheck["Areal-gauge fixed-flux Routhian EOM order 0 and 1",
  (orders[# /. profiles] &) /@ (euler[routh,#]& /@ {n,f})];

(* Independent full spherical equations from the curvature-built original
   action with independent n,f,s,u. The angular metric variation retains
   the otherwise redundant angular Einstein equation. Maxwell flux adds an
   independent normalization check. No Routhian is used in this check. *)
fullEquations = euler[lag, #]& /@ {n, f, s, u};
zeroCheck["Independent full spherical n, f, s, A_t EOM order 0 and 1",
   (orders[# /. profiles] &) /@ fullEquations];
zeroCheck["Conserved charge and physical electric field order 0 and 1",
  {orders[(flux /. profiles)-q], orders[(electric /. profiles)-efield]}];

massAns = q + eta massShift; horizonAns = q + eta horizonShift;
horizonSub = {r->horizonAns, m->massAns};
doubleRoot = Last[orders[# /. horizonSub]]& /@ {f0+eta f1, D[f0+eta f1,r]};
extRoots = First[Solve[Thread[doubleRoot==0], {massShift,horizonShift}]];
mExt = massAns /. extRoots; rExt = horizonAns /. extRoots;
extSub = {r->rExt, m->mExt};
adsArea = truncate[2/(D[f0+eta f1,{r,2}] /. extSub)];
sphereArea = truncate[rExt^2];
electricNH = truncate[adsArea (efield /. extSub)];
record["Double root mass and radius", {mExt, rExt}];
record["Throat by limit: AdS2 L^2, sphere r_h^2, F_(rho tau)", {adsArea, sphereArea, electricNH}];
zeroCheck["Double root and first law dM_ext/dq minus voltage order 0 and 1",
  {orders[(f0+eta f1) /. extSub], orders[D[f0+eta f1,r] /. extSub],
    orders[D[mExt,q]+(potential /. extSub)]}];

(* Product-geometry method: vary the two radii and the constant unscaled
   F_(rho tau)=ee before imposing charge. This check does not use the
   exterior EOM. The common factor in the sphere-integrated action drops
   out with q=(1/4)dW/de. *)
throatAction = v1 v2 (-2/v1+2/v2+2 ee^2/v1^2
    +4 eta a ee^4/v1^4 + 4 eta d ee^2/v1^3);
throatEL = {D[throatAction,v1], D[throatAction,v2], D[throatAction,ee]/4-q};
throatTrial = {v1->q^2+eta vv1, v2->q^2+eta vv2, ee->q+eta eCorr};
throatLinear = Last[orders[# /. throatTrial]]& /@ throatEL;
nhRoots = First[Solve[Thread[throatLinear==0], {vv1,vv2,eCorr}]];
directNH = {v1,v2,ee} /. throatTrial /. nhRoots;
record["Independent product-geometry solution", directNH];
zeroCheck["Direct and exterior throat differences", directNH-{adsArea,sphereArea,electricNH}];
zeroCheck["Throat variational and flux equations order 0 and 1",
   (orders[# /. Thread[{v1,v2,ee}->directNH]]&) /@ throatEL];
(* Cheung, Liu and Remmen, arXiv:1801.08546, (27), (42), (61), (68).
   Their f is our N^2 f; their g is our f. D=4 and only d6,7,8 survive.
   With F_geo=kappa F_canonical/Sqrt[2] and Tr F^4=I^2/2+J^2/4: *)
clrBasis={d6->d/4,d7->(a-2 b)/8,d8->b/2};
clrRadial=-q^2/r^6((4/5)d6(16q^2-35m r+20r^2)+(8/5)(2d7+d8)q^2);
clrD0=d6+4d7+2d8;
zeroCheck["CLR radial correction (42) and extremal charge/mass (68)",
   {f1-(clrRadial/.clrBasis),Last[orders[q/mExt]]-(2clrD0/(5q^2)/.clrBasis)}];
AppendTo[logLines, "PASS: all listed residuals vanish through first order."];
report = StringRiffle[logLines, "\n"] <> "\n";
Export[FileNameJoin[{outDir,"bg_results.txt"}], report, "Text"];
Print[report];
End[];
