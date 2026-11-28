(* eft_riemFF_check.wl
   Field-redefinition consistency check of the a3 coefficient in kappa_2.
   Operator  B6 * R_{abcd} F^{ab} F^{cd}  in  (1/16 pi)[R - F^2 + ...]; on shell
     R_{abcd}F^{ab}F^{cd} ~ W_{abcd}F^{ab}F^{cd} + (F^2)^2 + (F Fdual)^2,
   so it must act as a1 = a3 = B6:  kappa_2 = -(24/35)(20 + 11) B6 = -(744/35) B6.
   The script first solves the first-order extremal background for this operator (areal gauge, r_+ = 1),
   then repeats the linear analysis of eft_linear_log_action.wl.
   Result (2026-11-27): background al1 = -2 B6, al2 = 3 B6, be0 = 2 B6, be1 = -10 B6, be2 = 27 B6,
   ff0 = -B6, ff1 = 3 B6, ff2 = -8 B6;  kappa_2 = -744 B6/35.                                       *)
X = {t, r, x, ph}; Rr = 1 + r; ord = 2;
sMul[A_, B_, f_] := Table[Sum[f[A[[i + 1]], B[[k - i + 1]]], {i, 0, k}], {k, 0, ord}];
build[Ab_, Bb_, Phb_, sAB_, ops_] := Module[{g0, g1, zero2, gi0, gS, giS, dgS, GlS, GuS, dGuS, GG, RiemS, RicS, RS, AS, FS, FuS, F2S, RlS, RF, RiemFF, sq, sqS, LEM, La6},
   g0 = DiagonalMatrix[{-Ab, Bb, Rr^2/(1 - x^2), Rr^2 (1 - x^2)}];
   g1 = {{-Ab pt[r, x], 0, 0, 0}, {0, Bb pr[r, x], prx[r, x], 0}, {0, prx[r, x], Rr^2/(1 - x^2) px[r, x], 0}, {0, 0, 0, Rr^2 (1 - x^2) pp[r, x]}};
   zero2 = ConstantArray[0, {4, 4}]; gi0 = Inverse[g0];
   gS = {g0, g1, zero2}; giS = {gi0, -gi0.g1.gi0, gi0.g1.gi0.g1.gi0};
   dgS = Table[D[gS[[k]], X[[c]]], {k, 3}, {c, 4}];
   GlS = Table[1/2 (dgS[[k, b, d, c]] + dgS[[k, c, d, b]] - dgS[[k, d, b, c]]), {k, 3}, {d, 4}, {b, 4}, {c, 4}];
   GuS = sMul[giS, GlS, Dot];
   dGuS = Table[D[GuS[[k]], X[[c]]], {k, 3}, {c, 4}];
   GG = sMul[GuS, GuS, Function[{U, V}, Table[Sum[U[[a, c, ee]] V[[ee, d, b]], {ee, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
   RiemS = Table[dGuS[[k, c, a, d, b]] - dGuS[[k, d, a, c, b]] + GG[[k, a, b, c, d]] - GG[[k, a, b, d, c]], {k, 3}, {a, 4}, {b, 4}, {c, 4}, {d, 4}];
   RicS = Table[Sum[RiemS[[k, a, b, a, d]], {a, 4}], {k, 3}, {b, 4}, {d, 4}];
   RS = sMul[giS, RicS, Function[{U, V}, Total[U V, 2]]];
   AS = {{Phb, 0, 0, 0}, {Phb pa[r, x], 0, 0, 0}, {0, 0, 0, 0}};
   FS = Table[D[AS[[k, nu]], X[[mu]]] - D[AS[[k, mu]], X[[nu]]], {k, 3}, {mu, 4}, {nu, 4}];
   FuS = sMul[sMul[giS, FS, Dot], giS, Dot];
   F2S = sMul[FS, FuS, Function[{U, V}, Total[U V, 2]]];
   sq = Sqrt[(1 + eps pt[r, x]) (1 + eps pp[r, x]) ((1 + eps pr[r, x]) (1 + eps px[r, x]) - eps^2 prx[r, x]^2 (1 - x^2)/(Bb Rr^2))];
   sqS = sAB Rr^2 PadRight[CoefficientList[Normal[Series[sq, {eps, 0, 2}]], eps], 3];
   LEM = sMul[sqS, RS - F2S, Times];
   If[ops,
    RlS = sMul[gS, RiemS, Dot];
    RF = sMul[RlS, FuS, Function[{U, V}, Table[Sum[U[[a, b, c, d]] V[[a, b]], {a, 4}, {b, 4}], {c, 4}, {d, 4}]]];
    RiemFF = sMul[RF, FuS, Function[{U, V}, Total[U V, 2]]];
    La6 = sMul[sqS, RiemFF, Times];
    {LEM, La6}, {LEM}]];
el[L_, f_] := Sum[(-1)^(i + j) D[D[L, Derivative[i, j][f][r, x]], {r, i}, {x, j}], {i, 0, 2}, {j, 0, 2 - i}];
flist = {pt, pr, prx, px, pp, pa};
bgl[L_] := {el[L, pt], el[L, pr], el[L, px] + el[L, pp], el[L, pa]};
nmax = 4;
dAu = Sum[al[n] r^n, {n, 1, nmax}]; dBu = Sum[be[n] r^n, {n, 0, nmax}]; dPu = Sum[ff[n] r^n, {n, 0, nmax}];
{LEMu} = build[r^2/Rr^2 (1 + s dAu), Rr^2/r^2 (1 + s dBu), r/Rr (1 + s dPu), 1 + s (dAu + dBu)/2, False];
{LEMr, La6r} = build[r^2/Rr^2, Rr^2/r^2, r/Rr, 1, True];
bg1 = (D[bgl[LEMu[[2]]], s] /. s -> 0) + B6 bgl[La6r[[2]]];
ser = Table[Normal[Series[bg1[[i]] /. x -> 1/3, {r, 0, 3}]], {i, 4}];
unkb = Join[Table[al[n], {n, 1, nmax}], Table[be[n], {n, 0, nmax}], Table[ff[n], {n, 0, nmax}]];
eqsb = DeleteCases[Flatten[CoefficientList[#, r] & /@ ser], 0];
solb = Quiet[Solve[Thread[eqsb == 0], unkb]][[1]];
rest = Thread[Complement[unkb, solb[[All, 1]]] -> 0];
bgrules = Join[solb /. rest, rest];
L2s1 = D[LEMu[[3]], s] /. s -> 0 /. bgrules;
comb[v_] := {v[[1]], v[[2]], v[[3]], v[[4]] + v[[5]], v[[4]] - v[[5]], v[[6]]};
fld = {H0, H2, KK, af};
mk[expr_] := Function[Evaluate[expr /. {r -> Slot[1], x -> Slot[2]}]];
lval = 2; g = lval - 1; xv = 1/3; PL = LegendreP[lval, x];
modeR = {pt -> mk[H0[r] PL], pr -> mk[H2[r] PL], prx -> mk[0 r], px -> mk[KK[r] PL], pp -> mk[KK[r] PL], pa -> mk[af[r] PL]};
lin0 = comb[(el[LEMr[[3]], #] & /@ flist) /. modeR] /. x -> xv;
lin1 = (comb[(el[L2s1, #] & /@ flist) /. modeR] + B6 comb[(el[La6r[[3]], #] & /@ flist) /. modeR]) /. x -> xv;
cf0 = Table[Together[D[lin0[[i]], Derivative[d][fld[[c]]][r]]], {i, 6}, {c, 4}, {d, 0, 4}];
cf1 = Table[Together[D[lin1[[i]], Derivative[d][fld[[c]]][r]]], {i, 6}, {c, 4}, {d, 0, 4}];
app[cf_, fns_] := Table[Sum[cf[[i, c, d + 1]] D[fns[[c]], {r, d}], {c, 4}, {d, 0, 4}], {i, 6}];
F0 = Table[r^g Sum[u[c, n] r^n, {n, 0, 2}], {c, 4}];
F1 = Table[r^g (Sum[v[c, n] r^n, {n, 0, 2}] + w[c] r^2 Log[r]), {c, 4}];
res0 = app[cf0, F0]; res1 = app[cf1, F0] + app[cf0, F1];
gen = Flatten[Table[u[c, n] -> RandomInteger[{1, 9}], {c, 4}, {n, 0, 2}]];
mlead = Table[Series[res0[[i]] /. gen, {r, 0, 12}][[4]], {i, 6}];
z0 = Flatten[Table[With[{sd = Series[res0[[i]], {r, 0, mlead[[i]] + 2}]}, Table[SeriesCoefficient[sd, k], {k, mlead[[i]], mlead[[i]] + 2}]], {i, 6}]];
uall = Flatten[Table[u[c, n], {n, 2, 0, -1}, {c, 4}]];
sol0 = Quiet[Solve[Thread[DeleteCases[Expand[z0], 0] == 0], uall]][[1]];
z1 = Flatten[Table[With[{sd = Series[res1[[i]] /. sol0, {r, 0, mlead[[i]] + 2}, Assumptions -> r > 0]}, Table[SeriesCoefficient[sd, k], {k, mlead[[i]], mlead[[i]] + 2}]], {i, 6}]];
z1 = DeleteCases[Expand[Flatten[CoefficientList[#, Log[r]] & /@ Expand[z1]]], 0];
vall = Join[Table[w[c], {c, 4}], Flatten[Table[v[c, n], {n, 2, 0, -1}, {c, 4}]]];
sol1 = Quiet[Solve[Thread[z1 == 0], vall]];
wv = If[sol1 === {}, "none", Factor[Table[w[c], {c, 4}] /. sol1[[1]]]];
u0v = Table[u[c, 0], {c, 4}] /. sol0;
{solb, mlead, wv, If[sol1 === {}, "none", Factor[(2 (g + 3) wv[[4]] - wv[[1]] - wv[[2]])/(2 (g + 1) u0v[[4]] - u0v[[1]] - u0v[[2]])]], -744/35}
