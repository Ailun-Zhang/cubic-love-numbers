"""Closed forms of the first logarithm for N equal masses at the vertices of a regular polygon.
a contains eQ^2 eT [alpha_N + alpha_{N+2}((2N+3)cos^2 th - 1)] sin^N th cos(N phi) r^(N+1) log r for Q = eQ P2(cos th),
T_N = eT sin^N th cos(N phi); F^2 = -4(N+2) times this (checked per harmonic by implementation B).
Exact values: implementation A (exact level-8 log polynomials) for N <= 7, implementation B (data inserted, harmonics
m = 0 mod N) for N <= 10; they agree for N <= 7. alpha_N was fitted on N = 3..7 and predicts N = 8, 9, 10;
alpha_{N+2} was fitted on N = 3..9 (degree-6 numerator) and predicts N = 10. Both vanish at N = 2, the level-three
channels, where the cubic coupling is known to cancel for every static tide."""
import sympy as sp

N = sp.symbols("N")
exact = {  # N: (alpha_N, alpha_{N+2})
    3: ("-1/14", "-19/44"), 4: ("-336/3025", "-26544/39325"), 5: ("-240/1859", "-140/169"),
    6: ("-432/3185", "-3888/4165"), 7: ("-315/2312", "-88725/87856"), 8: ("-2464/18411", "-8096/7581"),
    9: ("-432/3325", "-4482/4025"), 10: ("-56160/448063", "-73632/64009"),
}
aN = -18 * N * (N - 1) * (N - 2) * (N + 3) / ((N + 1)**2 * (2 * N + 1) * (2 * N + 3)**2)
aN2 = -6 * N * (N - 2) * (N + 3) * (2 * N**2 + 8 * N + 15) / ((N + 1)**2 * (2 * N + 3)**2 * (2 * N + 5))
for k, (a, b) in exact.items():
    ok = (aN.subs(N, k) == sp.Rational(a), aN2.subs(N, k) == sp.Rational(b))
    print(f"N={k}: alpha_N {a} {'ok' if ok[0] else 'MISMATCH'}, alpha_N+2 {b} {'ok' if ok[1] else 'MISMATCH'}")
print("at N = 2:", aN.subs(N, 2), aN2.subs(N, 2))
print("large N:", sp.limit(aN * N, N, sp.oo), "/N and", sp.limit(aN2, N, sp.oo))
