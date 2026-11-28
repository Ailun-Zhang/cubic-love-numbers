(* eft_throat_first_order.wl
   Static, electric, even-parity perturbations of AdS2 x S2 (throat of extremal RN) in
     S = (1/16 pi) Int sqrt(-g) [ R - F^2 + s * Operator ],  G = 1,
   to first order in s.  Operators tested: -2 Lambda, (F^2)^2, (F^2)^3, Weyl^2, W_{abcd}F^{ab}F^{cd}.
   Output per operator: background shift {cc, dd} (v1 = v2 + s cc, e = Sqrt[v2](1 + s dd/v2)),
   first-order shift of the exponent for the tower c = l-1 and the tower c = l+1,
   and M1.u0 (zero means the operator does not act on the mode at all).
   Results obtained 2026-11-27 (Wolfram 15.0, MCP evaluator, ~50 s):
     Lambda : shifts 4(l-1)l(l+1) v2/(4l^2-1),  4l(l+1)(l+2) v2/((2l+1)(2l+3))
     F^6    : 16(l-1)l(l+1)/((4l^2-1) v2^2),    16l(l+1)(l+2)/((2l+1)(2l+3) v2^2)   [= Lambda_eff = 4 c6/v2^3]
     F^4    : 0, 0   (cc = 4, dd = 1)
     Weyl^2 : 0, 0   (cc = dd = 0, and M1.u0 = 0 identically)
     W F F  : 0, 0   (cc = 0, dd = -1/3, M1.u0 != 0)                                              *)
X = {t, r, x, ph};
g0 = DiagonalMatrix[{-v1 r^2, v1/r^2, v2/(1 - x^2), v2 (1 - x^2)}];
g1 = {{-v1 r^2 pt[r, x], 0, 0, 0}, {0, v1/r^2 pr[r, x], prx[r, x], 0}, {0, prx[r, x], v2/(1 - x^2) px[r, x], 0}, {0, 0, 0, v2 (1 - x^2) pp[r, x]}};
zero2 = ConstantArray[0, {4, 4}];
gi0 = Inverse[g0];
gS = {g0, g1, zero2};
giS = {gi0, -gi0.g1.gi0, gi0.g1.gi0.g1.gi0};
ord = 2;
sMul[A_, B_, f_] := Table[Sum[f[A[[i + 1]], B[[k - i + 1]]], {i, 0, k}], {k, 0, ord}];
dgS = Table[D[gS[[k]], X[[c]]], {k, 3}, {c, 4}];
GlS = Table[1/2 (dgS[[k, b, d, c]] + dgS[[k, c, d, b]] - dgS[[k, d, b, c]]), {k, 3}, {d, 4}, {b, 4}, {c, 4}];
GuS = sMul[giS, GlS, Dot];
dGuS = Table[D[GuS[[k]], X[[c]]], {k, 3}, {c, 4}];
GG = sMul[GuS, GuS, Function[{U, V}, Table[Sum[U[[a, c, ee]] V[[ee, d, b]], {ee, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
RiemS = Table[dGuS[[k, c, a, d, b]] - dGuS[[k, d, a, c, b]] + GG[[k, a, b, c, d]] - GG[[k, a, b, d, c]], {k, 3}, {a, 4}, {b, 4}, {c, 4}, {d, 4}];
RicS = Table[Sum[RiemS[[k, a, b, a, d]], {a, 4}], {k, 3}, {b, 4}, {d, 4}];
RS = sMul[giS, RicS, Function[{U, V}, Total[U V, 2]]];
AS = {{e r, 0, 0, 0}, {e r pa[r, x], 0, 0, 0}, {0, 0, 0, 0}};
FS = Table[D[AS[[k, nu]], X[[mu]]] - D[AS[[k, mu]], X[[nu]]], {k, 3}, {mu, 4}, {nu, 4}];
FuS = sMul[sMul[giS, FS, Dot], giS, Dot];
F2S = sMul[FS, FuS, Function[{U, V}, Total[U V, 2]]];
F4S = sMul[F2S, F2S, Times];
F6S = sMul[F4S, F2S, Times];
RlS = sMul[gS, RiemS, Dot];
RF = sMul[RlS, FuS, Function[{U, V}, Table[Sum[U[[a, b, c, d]] V[[a, b]], {a, 4}, {b, 4}], {c, 4}, {d, 4}]]];
RiemFF = sMul[RF, FuS, Function[{U, V}, Total[U V, 2]]];
MS = sMul[sMul[FuS, gS, Dot], FuS, Function[{U, V}, U.Transpose[V]]];
RicFF = sMul[RicS, MS, Function[{U, V}, Total[U V, 2]]];
WFF = RiemFF - 2 RicFF + (1/3) sMul[RS, F2S, Times];
R1 = sMul[RiemS, giS, Function[{U, V}, Table[Sum[U[[a, bb, c, d]] V[[bb, b]], {bb, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
R2 = sMul[R1, giS, Function[{U, V}, Table[Sum[U[[a, b, cc, d]] V[[cc, c]], {cc, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
R3 = sMul[R2, giS, Function[{U, V}, Table[Sum[U[[a, b, c, dd]] V[[dd, d]], {dd, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
Riem2 = sMul[RlS, R3, Function[{U, V}, Total[U V, 4]]];
RicU = sMul[sMul[giS, RicS, Dot], giS, Dot];
Ric2 = sMul[RicS, RicU, Function[{U, V}, Total[U V, 2]]];
C2 = Riem2 - 2 Ric2 + (1/3) sMul[RS, RS, Times];
sq = Sqrt[(1 + eps pt[r, x]) (1 + eps pp[r, x]) ((1 + eps pr[r, x]) (1 + eps px[r, x]) - eps^2 prx[r, x]^2 r^2 (1 - x^2)/(v1 v2))];
sqS = v1 v2 PadRight[CoefficientList[Normal[Series[sq, {eps, 0, 2}]], eps], 3];
LEM = sMul[sqS, RS - F2S, Times];
Lcc = -2 sqS; La1 = sMul[sqS, F4S, Times]; Lb1 = sMul[sqS, F6S, Times];
LC2 = sMul[sqS, C2, Times]; LW = sMul[sqS, WFF, Times];
el[L_, f_] := Sum[(-1)^(i + j) D[D[L, Derivative[i, j][f][r, x]], {r, i}, {x, j}], {i, 0, 4}, {j, 0, 4 - i}];
flist = {pt, pr, prx, px, pp, pa};
mode = {pt -> Function[{r, x}, h0 r^gam P[x]], pr -> Function[{r, x}, h2 r^gam P[x]], prx -> Function[{r, x}, 0], px -> Function[{r, x}, kk r^gam P[x]], pp -> Function[{r, x}, kk r^gam P[x]], pa -> Function[{r, x}, af r^gam P[x]]};
leg = {Derivative[n_][P][x] /; n >= 2 :> D[(2 x P'[x] - LL P[x])/(1 - x^2), {x, n - 2}]};
red[ex_] := Together[(ex /. mode /. r -> 1) //. leg];
unk = {h0, h2, kk, af};
first[Ldef_] := Module[{L0, bg, bgeqs, bgsol, tot, eqs, rows, M0, M1, sh},
   L0 = Simplify[LEM[[1]] + s Ldef[[1]]];
   bg = {v1 -> v2 + s cc, e -> Sqrt[v2] (1 + s dd/v2)};
   bgeqs = Normal[Series[{D[L0, v1], D[L0, v2]} /. bg, {s, 0, 1}]];
   bgsol = Solve[Thread[Coefficient[bgeqs, s, 1] == 0], {cc, dd}][[1]];
   tot = (el[LEM[[3]], #] & /@ flist) + s (el[Ldef[[3]], #] & /@ flist);
   tot = {tot[[1]], tot[[2]], tot[[3]], tot[[4]] + tot[[5]], tot[[4]] - tot[[5]], tot[[6]]};
   eqs = red /@ tot; eqs = Normal[Series[eqs /. bg /. bgsol, {s, 0, 1}]];
   rows = Flatten[Table[With[{ex = Numerator[Together[eqs[[i]]]] /. {P'[x] -> p1, P[x] -> p0}},
       Table[Coefficient[Coefficient[ex /. x -> xv, pp0], #] & /@ unk, {pp0, {p0, p1}}, {xv, {1/3, 2/5}}]], {i, 6}], 2];
   rows = DeleteCases[Simplify[rows], {0, 0, 0, 0}];
   M0 = rows /. s -> 0; M1 = Coefficient[rows, s];
   sh[g0_] := Module[{m0, dm0, u0, W, AA, BB, m1},
     m0 = Simplify[M0 /. gam -> g0 /. LL -> l (l + 1)];
     dm0 = Simplify[D[M0, gam] /. gam -> g0 /. LL -> l (l + 1)];
     m1 = Simplify[M1 /. gam -> g0 /. LL -> l (l + 1)];
     u0 = First[NullSpace[m0]]; W = NullSpace[Transpose[m0]];
     AA = Simplify[W.dm0.u0]; BB = Simplify[W.m1.u0];
     {DeleteDuplicates[Simplify[Table[If[AA[[i]] === 0, {"A=0", BB[[i]]}, Factor[-BB[[i]]/AA[[i]]]], {i, Length[W]}]]], DeleteDuplicates[Factor[Simplify[m1.u0 /. v2 -> 1]]]}];
   {bgsol, sh[l - 1], sh[l + 1]}];
{"Lambda", first[Lcc], "F4", first[La1], "F6", first[Lb1], "Weyl2", first[LC2], "WFF", first[LW]}
