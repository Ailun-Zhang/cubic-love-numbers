(* eft_linear_log_action.wl
   Linear static tide (degree lval, lower tower c = lval-1) on the EFT-corrected extremal RN black hole,
     S = (1/16 pi) Int sqrt(-g) [ R - F^2 + s ( A1 (F^2)^2 + A3 W_{abcd}F^{ab}F^{cd} ) ],   G = 1, r_+ = 1,
   to first order in s.  Areal radius R = 1 + r, Regge-Wheeler gauge:
     g_tt = gbar_tt (1 + H0 P_l), g_rr = gbar_rr (1 + H2 P_l), g_AB = gbar_AB (1 + KK P_l), A_t = Abar_t (1 + af P_l).
   Background (extremal, areal gauge, time normalised so that g_tt = -r^2(1+...)):
     A = r^2/(1+r)^2 (1 + s dAf),  B = (1+r)^2/r^2 (1 + s dBf),  A_t = r/(1+r) (1 + s dPf)   (solved separately).
   Ansatz: fields = r^(l-1) [ u0 + u1 r + u2 r^2 + s ( v0 + v1 r + v2 r^2 + w r^2 Log r ) ].
   Output: {leading powers, zeroth-order solution, #equations, w, kappa_l},
     kappa_l = (2(l+2) w_af - w_H0 - w_H2)/(2 l u0_af - u0_H0 - u0_H2)
             = [r^(l+1) Log r]/[r^(l-1)] of the linear perturbation of F_{ab}F^{ab}.
   Results (2026-11-27):  l=2: kappa = -(24/35)(20 A1 + 11 A3),  w = (6(20A1+11A3)u11/35){2,-2,-2,1}
                          l=3: kappa = -(10/21)(44 A1 + 23 A3)
   Set lval below.  ~100 s per l on the MCP evaluator.                                             *)
X = {t, r, x, ph}; Rr = 1 + r; ord = 2;
sMul[A_, B_, f_] := Table[Sum[f[A[[i + 1]], B[[k - i + 1]]], {i, 0, k}], {k, 0, ord}];
build[Ab_, Bb_, Phb_, sAB_, ops_] := Module[{g0, g1, zero2, gi0, gS, giS, dgS, GlS, GuS, dGuS, GG, RiemS, RicS, RS, AS, FS, FuS, F2S, F4S, RlS, RF, RiemFF, MS, RicFF, WFF, sq, sqS, LEM, La1, La3},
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
    F4S = sMul[F2S, F2S, Times];
    RlS = sMul[gS, RiemS, Dot];
    RF = sMul[RlS, FuS, Function[{U, V}, Table[Sum[U[[a, b, c, d]] V[[a, b]], {a, 4}, {b, 4}], {c, 4}, {d, 4}]]];
    RiemFF = sMul[RF, FuS, Function[{U, V}, Total[U V, 2]]];
    MS = sMul[sMul[FuS, gS, Dot], FuS, Function[{U, V}, U.Transpose[V]]];
    RicFF = sMul[RicS, MS, Function[{U, V}, Total[U V, 2]]];
    WFF = RiemFF - 2 RicFF + (1/3) sMul[RS, F2S, Times];
    La1 = sMul[sqS, F4S, Times]; La3 = sMul[sqS, WFF, Times];
    {LEM[[3]], La1[[3]], La3[[3]]}, {LEM[[3]]}]];
el[L_, f_] := Sum[(-1)^(i + j) D[D[L, Derivative[i, j][f][r, x]], {r, i}, {x, j}], {i, 0, 2}, {j, 0, 2 - i}];
flist = {pt, pr, prx, px, pp, pa};
(* first-order background, from the O(eps) Euler-Lagrange equations (see eft_riemFF_check.wl for the solver) *)
dAf = (2 (12 A1 + A3))/3 r + (-14 A1 - 3 A3) r^2;
dBf = 4 A1 - 2 (4 A1 + A3) r + (42 A1 + 19 A3)/3 r^2;
dPf = (-3 A1 - A3)/3 + (24 A1 + 5 A3)/3 r - 16 (3 A1 + A3)/3 r^2;
{L2s} = build[r^2/Rr^2 (1 + s dAf), Rr^2/r^2 (1 + s dBf), r/Rr (1 + s dPf), 1 + s (dAf + dBf)/2, False];
{L2r, L2a1, L2a3} = build[r^2/Rr^2, Rr^2/r^2, r/Rr, 1, True];
L2s1 = D[L2s, s] /. s -> 0;
comb[v_] := {v[[1]], v[[2]], v[[3]], v[[4]] + v[[5]], v[[4]] - v[[5]], v[[6]]};
fld = {H0, H2, KK, af};
(* NB: build pure functions with slots; Function[{r,x},...] inside Module gets its arguments renamed *)
mk[expr_] := Function[Evaluate[expr /. {r -> Slot[1], x -> Slot[2]}]];
lval = 2; g = lval - 1; xv = 1/3; PL = LegendreP[lval, x];
modeR = {pt -> mk[H0[r] PL], pr -> mk[H2[r] PL], prx -> mk[0 r], px -> mk[KK[r] PL], pp -> mk[KK[r] PL], pa -> mk[af[r] PL]};
lin0 = comb[(el[L2r, #] & /@ flist) /. modeR] /. x -> xv;
lin1 = (comb[(el[L2s1, #] & /@ flist) /. modeR] + A1 comb[(el[L2a1, #] & /@ flist) /. modeR] + A3 comb[(el[L2a3, #] & /@ flist) /. modeR]) /. x -> xv;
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
{mlead, sol0, Length[z1], wv, If[sol1 === {}, "none", Factor[(2 (g + 3) wv[[4]] - wv[[1]] - wv[[2]])/(2 (g + 1) u0v[[4]] - u0v[[1]] - u0v[[2]])]]}
