"""Exact data for Fig. 2 of the Letter: the cubic response of a black hole of mass M and charge Q to three equal neutral
masses on a triangle, from Schwarzschild to extremality.

Tide: quadrupole G2 q(n) and octupole G3 o(n) of the lapse, q = P2(cos th), o = sin^3 th cos 3 phi, and no growing
moment of the electric potential (neutral masses, E_l = 0). At third order, with k = sqrt(M^2 - Q^2) and rho the
areal radius minus M,
    delta N   contains  G2^2 G3 k^(l+4) calN_l(M, Q) h_l(n) / rho^(l+1),
    delta Phi contains  G2^2 G3 k^(l+4) calP_l(M, Q) h_l(n) / rho^(l+1),      h_3 = o,  h_5 = o (1 - 9 cos^2 th),
    calN_l = a1 M^4 + (a2 + a3 - b1 - b2) M^2 Q^2 - b3 Q^4,   calP_l = Q M [(a1 - b1 - b2) M^2 + (a2 + a3 - b3) Q^2],
where a1..b3 are the six Schwarzschild couplings of two quadrupoles and an octupole (tails) in the channel l.
The script writes love_charge.json and checks the result against the expansion of route A at Q = 1.

Run from this folder:  python -B love_charge_data.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "away_from_extremality" / "route_a"))
import sympy as sp
import response as R

x, y, z, r2 = R.x, R.y, R.z, R.r2
M, Qc, k = R.M, sp.Symbol("Q", positive=True), R.k
COMBOS = (("G", ("G", "G", "G"), 2), ("G", ("E", "E", "G"), 2), ("G", ("G", "E", "E"), 1),
          ("E", ("G", "G", "E"), 2), ("E", ("G", "E", "G"), 1), ("E", ("E", "E", "E"), 2))
T = x*(x*x - 3*y*y)
quad, octu, test5 = (3*z*z - r2)/2, T, T*(r2 - 9*z*z)

out = {}
for l, h in ((3, octu), (5, test5)):
    a1, a2, a3, b1, b2, b3 = (sp.Rational(R.seed_kernel((l, tg, h), ((2, kd[0], quad), (2, kd[1], quad), (3, kd[2], octu))))/same
                              for tg, kd, same in COMBOS)
    calN = sp.expand(a1*M**4 + (a2 + a3 - b1 - b2)*M**2*Qc**2 - b3*Qc**4)
    calP = sp.expand(Qc*M*((a1 - b1 - b2)*M**2 + (a2 + a3 - b3)*Qc**2))
    print(f"l={l}:  calN = {sp.factor(calN)}")
    print(f"       calP = {sp.factor(calP)}")
    # check against route A at Q = 1: neutral data G2 = g2, G3 = g3, E = 0
    g2, g3 = sp.symbols("g2 g3")
    dn, de = R.moment((l, h), [(2, quad, g2, 0), (3, octu, g3, 0)])
    for name, mine, ref in (("N", calN, dn), ("Phi", calP, de)):
        ser = sp.series((k**(l + 4)*mine).subs(Qc, 1).subs(M, sp.sqrt(1 + k*k)), k, 0, 10).removeO()
        ref_qqo = sp.expand(ref).coeff(g2, 2).coeff(g3, 1)
        assert sp.simplify(sp.expand(ser) - ref_qqo) == 0, (l, name)
    out[f"l{l}"] = {"N": [str(calN.coeff(M, 4)), str(calN.coeff(M, 2).coeff(Qc, 2)), str(calN.coeff(Qc, 4))],
                    "P": [str(calP.coeff(M, 3).coeff(Qc, 1)), str(calP.coeff(M, 1).coeff(Qc, 3))]}
    print(f"       agrees with response.moment at Q = 1 through k^9; Schwarzschild value calN(1,0) = {calN.subs({M: 1, Qc: 0})}")
(HERE / "love_charge.json").write_bytes((json.dumps(out, indent=1) + "\n").encode("utf-8"))   # same bytes on every platform
print("wrote love_charge.json:", out)
