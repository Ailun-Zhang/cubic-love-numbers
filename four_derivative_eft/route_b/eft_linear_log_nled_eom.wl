(* eft_linear_log_nled_eom.wl
   Independent check of the a1 part of kappa_l: closed-form field equations of Einstein + NLED,
     G_ab = 2 H' F_ac F_b^c - (1/2) g_ab H,   d_a( sqrt(-g) H' F^{ab} ) = 0,   H = S - s A1 S^2,  S = F_{ab}F^{ab},
   linearised on the corrected extremal black hole (areal gauge, r_+ = 1), Regge-Wheeler gauge.
   No action, no Euler-Lagrange step.  Results (2026-11-27), kappa_l per unit A1:
     l=2: -96/7   l=3: -440/21   l=4: -304/11   l=5: -4872/143
     = -24 (l+2)(l^2+l-1)/((2l+1)(2l+3)).                                                          *)
X = {t, r, x, ph}; Rr = 1 + r; ord = 1;
dAf = 8 A1 r - 14 A1 r^2; dBf = 4 A1 - 8 A1 r + 14 A1 r^2; dPf = -A1 + 8 A1 r - 16 A1 r^2;
Ab = r^2/Rr^2 (1 + s dAf); Bb = Rr^2/r^2 (1 + s dBf); Phb = r/Rr (1 + s dPf);
sMul[A_, B_, f_] := Table[Sum[f[A[[i + 1]], B[[k - i + 1]]], {i, 0, k}], {k, 0, ord}];
fld = {H0, H2, KK, af};
runl[lval_] := Module[{g = lval - 1, PL, g0, g1, gi0, gS, giS, dgS, GlS, GuS, dGuS, GG, RiemS, RicS, RS, GS, AS, FS, FuS, sS, a1v, HS, HpS, FF, TS, ES, sq0, sqS, HF, MaxS, comps, lin0, lin1, cf0, cf1, app, F0, F1, res0, res1, gen, mlead, z0, uall, sol0, z1, vall, sol1, wv, u0v},
   PL = LegendreP[lval, x];
   g0 = DiagonalMatrix[{-Ab, Bb, Rr^2/(1 - x^2), Rr^2 (1 - x^2)}];
   g1 = DiagonalMatrix[{-Ab H0[r] PL, Bb H2[r] PL, Rr^2/(1 - x^2) KK[r] PL, Rr^2 (1 - x^2) KK[r] PL}];
   gi0 = Inverse[g0]; gS = {g0, g1}; giS = {gi0, -gi0.g1.gi0};
   dgS = Table[D[gS[[k]], X[[c]]], {k, 2}, {c, 4}];
   GlS = Table[1/2 (dgS[[k, b, d, c]] + dgS[[k, c, d, b]] - dgS[[k, d, b, c]]), {k, 2}, {d, 4}, {b, 4}, {c, 4}];
   GuS = sMul[giS, GlS, Dot];
   dGuS = Table[D[GuS[[k]], X[[c]]], {k, 2}, {c, 4}];
   GG = sMul[GuS, GuS, Function[{U, V}, Table[Sum[U[[a, c, ee]] V[[ee, d, b]], {ee, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
   RiemS = Table[dGuS[[k, c, a, d, b]] - dGuS[[k, d, a, c, b]] + GG[[k, a, b, c, d]] - GG[[k, a, b, d, c]], {k, 2}, {a, 4}, {b, 4}, {c, 4}, {d, 4}];
   RicS = Table[Sum[RiemS[[k, a, b, a, d]], {a, 4}], {k, 2}, {b, 4}, {d, 4}];
   RS = sMul[giS, RicS, Function[{U, V}, Total[U V, 2]]];
   GS = RicS - 1/2 sMul[gS, RS, Function[{U, V}, U V]];
   AS = {{Phb, 0, 0, 0}, {Phb af[r] PL, 0, 0, 0}};
   FS = Table[D[AS[[k, nu]], X[[mu]]] - D[AS[[k, mu]], X[[nu]]], {k, 2}, {mu, 4}, {nu, 4}];
   FuS = sMul[sMul[giS, FS, Dot], giS, Dot];
   sS = sMul[FS, FuS, Function[{U, V}, Total[U V, 2]]];
   a1v = s A1;
   HS = {sS[[1]] - a1v sS[[1]]^2, sS[[2]] - 2 a1v sS[[1]] sS[[2]]};
   HpS = {1 - 2 a1v sS[[1]], -2 a1v sS[[2]]};
   FF = -sMul[sMul[FS, giS, Dot], FS, Dot];
   TS = 2 sMul[HpS, FF, Function[{U, V}, U V]] - 1/2 sMul[gS, HS, Function[{U, V}, U V]];
   ES = GS - TS;
   sq0 = (1 + s (dAf + dBf)/2) Rr^2;
   sqS = {sq0, sq0 (H0[r] + H2[r] + 2 KK[r]) PL/2};
   HF = sMul[sMul[sqS, HpS, Times], FuS, Function[{U, V}, U V]];
   MaxS = Table[Sum[D[HF[[k, mu, 1]], X[[mu]]], {mu, 4}], {k, 2}];
   comps = {ES[[2, 1, 1]], ES[[2, 2, 2]], ES[[2, 2, 3]], ES[[2, 3, 3]], ES[[2, 4, 4]], MaxS[[2]]} /. x -> 2/5;
   lin0 = comps /. s -> 0; lin1 = D[comps, s] /. s -> 0;
   cf0 = Table[Together[D[lin0[[i]], Derivative[d][fld[[c]]][r]]], {i, 6}, {c, 4}, {d, 0, 3}];
   cf1 = Table[Together[D[lin1[[i]], Derivative[d][fld[[c]]][r]]], {i, 6}, {c, 4}, {d, 0, 3}];
   app[cf_, fns_] := Table[Sum[cf[[i, c, d + 1]] D[fns[[c]], {r, d}], {c, 4}, {d, 0, 3}], {i, 6}];
   F0 = Table[r^g Sum[u[c, n] r^n, {n, 0, 2}], {c, 4}];
   F1 = Table[r^g (Sum[v[c, n] r^n, {n, 0, 2}] + w[c] r^2 Log[r]), {c, 4}];
   res0 = app[cf0, F0]; res1 = app[cf1, F0] + app[cf0, F1];
   gen = Flatten[Table[u[c, n] -> RandomInteger[{1, 9}], {c, 4}, {n, 0, 2}]];
   mlead = Table[Series[res0[[i]] /. gen, {r, 0, 14}][[4]], {i, 6}];
   z0 = Flatten[Table[With[{sd = Series[res0[[i]], {r, 0, mlead[[i]] + 2}]}, Table[SeriesCoefficient[sd, k], {k, mlead[[i]], mlead[[i]] + 2}]], {i, 6}]];
   uall = Flatten[Table[u[c, n], {n, 2, 0, -1}, {c, 4}]];
   sol0 = Quiet[Solve[Thread[DeleteCases[Expand[z0], 0] == 0], uall]][[1]];
   z1 = Flatten[Table[With[{sd = Series[res1[[i]] /. sol0, {r, 0, mlead[[i]] + 2}, Assumptions -> r > 0]}, Table[SeriesCoefficient[sd, k], {k, mlead[[i]], mlead[[i]] + 2}]], {i, 6}]];
   z1 = DeleteCases[Expand[Flatten[CoefficientList[#, Log[r]] & /@ Expand[z1]]], 0];
   vall = Join[Table[w[c], {c, 4}], Flatten[Table[v[c, n], {n, 2, 0, -1}, {c, 4}]]];
   sol1 = Quiet[Solve[Thread[z1 == 0], vall]];
   wv = If[sol1 === {}, "none", Factor[Table[w[c], {c, 4}] /. sol1[[1]]]];
   u0v = Table[u[c, 0], {c, 4}] /. sol0;
   {lval, u0v, wv, If[sol1 === {}, "none", Factor[(2 (g + 3) wv[[4]] - wv[[1]] - wv[[2]])/(2 (g + 1) u0v[[4]] - u0v[[1]] - u0v[[2]])]]}];
{runl[2], runl[3], runl[4], runl[5]}
