(* eft_nled_exact_polynomial.wl
   Independent (field-equation based, no action) derivation of the exponents of static electric
   perturbations of AdS2 x S2 in  L = R - 2 Lam - H(s),  H = s - a1 s^2,  s = F_{ab}F^{ab}.
   Field equations:  G_ab + Lam g_ab = 2 H' F_ac F_b^c - (1/2) g_ab H,   d_a( sqrt(-g) H' F^{ab} ) = 0.
   Exact background, parametrised by u = e^2/v1 and lam1 = Lam v1:
     a1 = v1 (1 + lam1 - u)/(2 u^2),  v1/v2 = 3 + 4 lam1 - 2 u.
   Result (y = gam(gam+1), LL = l(l+1), sig = v1/v2):
     (6+6lam1-5u)(y^2-2y) - 2 LL sig (4+4lam1-3u) y + sig^2 (2+2lam1-u)(LL^2-2LL) = 0.
   a1 = 0 gives Horowitz-Kolanowski-Santos Eq. (3.15a);  Lam = 0, u = 1-eta gives
     (1+5eta) P0(y) + eta^2 (8(LL^2-2LL) - 12 LL y) + 4 eta^3 (LL^2-2LL),  P0 = y^2-2y-2LL y+LL^2-2LL,
   i.e. no shift at first order in a1.                                                              *)
X = {t, r, x, ph};
g0 = DiagonalMatrix[{-v1 r^2, v1/r^2, v2/(1 - x^2), v2 (1 - x^2)}];
g1 = DiagonalMatrix[{-v1 r^2 h0 r^gam P[x], v1/r^2 h2 r^gam P[x], v2/(1 - x^2) kk r^gam P[x], v2 (1 - x^2) kk r^gam P[x]}];
gi0 = Inverse[g0];
gS = {g0, g1}; giS = {gi0, -gi0.g1.gi0};
ord = 1;
sMul[A_, B_, f_] := Table[Sum[f[A[[i + 1]], B[[k - i + 1]]], {i, 0, k}], {k, 0, ord}];
dgS = Table[D[gS[[k]], X[[c]]], {k, 2}, {c, 4}];
GlS = Table[1/2 (dgS[[k, b, d, c]] + dgS[[k, c, d, b]] - dgS[[k, d, b, c]]), {k, 2}, {d, 4}, {b, 4}, {c, 4}];
GuS = sMul[giS, GlS, Dot];
dGuS = Table[D[GuS[[k]], X[[c]]], {k, 2}, {c, 4}];
GG = sMul[GuS, GuS, Function[{U, V}, Table[Sum[U[[a, c, ee]] V[[ee, d, b]], {ee, 4}], {a, 4}, {b, 4}, {c, 4}, {d, 4}]]];
RiemS = Table[dGuS[[k, c, a, d, b]] - dGuS[[k, d, a, c, b]] + GG[[k, a, b, c, d]] - GG[[k, a, b, d, c]], {k, 2}, {a, 4}, {b, 4}, {c, 4}, {d, 4}];
RicS = Table[Sum[RiemS[[k, a, b, a, d]], {a, 4}], {k, 2}, {b, 4}, {d, 4}];
RS = sMul[giS, RicS, Function[{U, V}, Total[U V, 2]]];
GS = RicS - 1/2 sMul[gS, RS, Function[{U, V}, U V]] + Lam gS;
AS = {{e r, 0, 0, 0}, {e r af r^gam P[x], 0, 0, 0}};
FS = Table[D[AS[[k, nu]], X[[mu]]] - D[AS[[k, mu]], X[[nu]]], {k, 2}, {mu, 4}, {nu, 4}];
FuS = sMul[sMul[giS, FS, Dot], giS, Dot];
sS = sMul[FS, FuS, Function[{U, V}, Total[U V, 2]]];
HS = {sS[[1]] - a1 sS[[1]]^2, sS[[2]] - 2 a1 sS[[1]] sS[[2]]};
HpS = {1 - 2 a1 sS[[1]], -2 a1 sS[[2]]};
FF = -sMul[sMul[FS, giS, Dot], FS, Dot];
TS = 2 sMul[HpS, FF, Function[{U, V}, U V]] - 1/2 sMul[gS, HS, Function[{U, V}, U V]];
ES = GS - TS;
sqS = {v1 v2, v1 v2 (h0 + h2 + 2 kk) r^gam P[x]/2};
HF = sMul[sMul[sqS, HpS, Times], FuS, Function[{U, V}, U V]];
MaxS = Table[Sum[D[HF[[k, mu, 1]], X[[mu]]], {mu, 4}], {k, 2}];
leg = {Derivative[n_][P][x] /; n >= 2 :> D[(2 x P'[x] - LL P[x])/(1 - x^2), {x, n - 2}]};
par = {e -> Sqrt[u v1], a1 -> v1 (1 + lam1 - u)/(2 u^2), v2 -> v1/(3 + 4 lam1 - 2 u), Lam -> lam1/v1};
bgE = Simplify[{ES[[1, 1, 1]], ES[[1, 2, 2]], ES[[1, 3, 3]], ES[[1, 4, 4]], MaxS[[1]]} /. par, v1 > 0 && u > 0];
comps = {ES[[2, 1, 1]], ES[[2, 2, 2]], ES[[2, 2, 3]], ES[[2, 3, 3]], ES[[2, 4, 4]], MaxS[[2]]};
eqs = Together[((comps /. r -> 1) //. leg) /. par];
unk = {h0, h2, kk, af};
rows = Flatten[Table[With[{ex = Numerator[Together[eqs[[i]]]] /. {P'[x] -> p1, P[x] -> p0}},
     Table[Coefficient[Coefficient[ex /. x -> xv, pp0], #] & /@ unk, {pp0, {p0, p1}}, {xv, {1/3, 2/5}}]], {i, 6}], 2];
rows = DeleteCases[Simplify[rows, v1 > 0 && u > 0], {0, 0, 0, 0}];
subs = Subsets[Range[Length[rows]], {4}];
dets = DeleteCases[Table[Factor[Det[rows[[sub]]]], {sub, RandomSample[subs, 40]}], 0];
gcd = PolynomialGCD @@ (Numerator[Together[#]] & /@ Take[dets, UpTo[6]]);
poly = Last[SortBy[FactorList[gcd][[All, 1]], Exponent[#, gam] &]];
{bgE, Length[rows], Collect[poly, {LL, gam}, Factor]}
