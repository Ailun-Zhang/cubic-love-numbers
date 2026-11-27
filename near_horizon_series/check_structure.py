"""
Structural checks on the symbolic GNC solution (levels 1..N):
 (1) staticity: the twist of K = d/dv,  T = r^2 F d_r(r H) + r^2 d_x F - r H d_r(r^2 F),  vanishes;
 (2) Majumdar-Papapetrou sector: with all non-MP data q{n}_2 = 0 the solution obeys
     F + a^2 = 0 (i.e. N = |A_t|, the MP relation) and the non-MP data switch on F + a^2;
 (3) parity: under q -> -q the level-n coefficients obey f_n[-q](x) = (-1)^n f_n[q](-x)
     (the symmetry (v, r, x) -> (-v, -r, -x) of the formal series), so obstructions are odd in the data;
 (4) level-1 kernel without the gauge condition H_1 = 0: the extra null vectors are the
     supertranslations v -> v + f(x) of the horizon cross-section.
"""
import sys
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
import gnc_series as G

N = int(sys.argv[1]) if len(sys.argv) > 1 else 5
out = open(f"out_check_structure_N{N}.txt", "w")


def log(s):
    print(s, flush=True); out.write(s+"\n")


fs, lam, (R, x, J) = G.run(N, verbose=False, tag="symbolic, for structural checks")
k = G.Ctx(R, x, J, N+2)


def ser(lst):
    s = G.Ser(k); s.c = (list(lst) + [R.zero]*(N+3))[:N+3]
    return s


F, H, a = ser(fs["F"]), ser(fs["H"]), ser(fs["a"])
T = (F*(H.shift(1).dr())).shift(2) + F.dx().shift(2) - (H*(F.shift(2).dr())).shift(1)
# T is exact through r^(N+2) only where all contributing levels are known: F_n r^(n+2), H_n r^(n+1) -> orders <= N+2
log("\n(1) twist of K, coefficients of r^0..r^(N+2) (must vanish):")
log("    " + str([str(c.as_expr()) for c in T.c[:N+3]]))

mp = F + a*a
log("\n(2) F + a^2, level by level:")
gens = R.gens
names = [str(g) for g in gens]
nonmp = [i for i, nm in enumerate(names) if nm.endswith("_2")]
for n in range(1, N+1):
    e = mp.c[n]
    # set non-MP data to zero
    e0 = R.from_dict({m: c for m, c in e.terms() if all(m[i] == 0 for i in nonmp)})
    log(f"    level {n}: with non-MP data = 0 -> {e0.as_expr()};   number of terms with non-MP data: {len(e.terms()) - len(e0.terms())}")

log("\n(3) parity f_n[-q](x) = (-1)^n f_n[q](-x):")
xi = gens.index(x)
okp = True
for f in ["F", "H", "P", "Q", "a", "B"]:
    for n in range(1, N+1):
        e = fs[f][n]
        for m, c in e.terms():
            degq = sum(m[2:])
            xdeg = m[xi]
            # H and B are x-components of one-forms: an extra sign under x -> -x
            extra = 1 if f in ("H", "B") else 0
            if (degq + n + xdeg + extra) % 2 != 0:
                okp = False
log("    holds for all coefficients" if okp else "    VIOLATED")

log("\n(4) level-1 kernel with and without the gauge condition H_1 = 0:")
for D in (6, 8, 10):
    res = []
    for gauge in (True, False):
        Md, nu = G.linear_operator(1, D, gauge)
        rows = list(Md.values())
        base = [[QQ(0)]*nu for _ in rows]
        for i, row in enumerate(rows):
            for j, c in row.items():
                base[i][j] = QQ(c)
        rr, piv = DomainMatrix(base, (len(rows), nu), QQ).rref()
        res.append(nu - len(piv))
    log(f"    D = {D}: nullity with gauge = {res[0]}, without gauge = {res[1]}")
out.close()
