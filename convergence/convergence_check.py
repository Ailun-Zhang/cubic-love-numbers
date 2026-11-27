"""
Checks of the convergence step in the proof for axisymmetric tides (static electric tides of extremal RN / Bertotti-Robinson throat).

Data on the north axis:  h(w) = 1/w + beta(w),  q(w) = w^2 alpha(w),  alpha, beta analytic at w=0
(here rational, NOT polynomial, and not small).
(1) exact formal series u = 1/h = s*sum U_n(x) s^n, q = s*sum V_n(x) s^n from the field equations
    (Legendre recursion; solvability = absence of logs is checked), degrees and geometric growth of sup|U_n|,|V_n|;
(2) numerical Wiener-Hopf factorization of the scaled symbol on |lambda|=2 (northern cap) and on a
    non-centred circle enclosing {0,-1} but not lambda_p (southern hemisphere); comparison with the summed series;
(3) Wiener norm of E = X0 (Ghat-1) X0^{-1} versus s (smallness is produced by s alone).
"""
import sys
import numpy as np, sympy as sp
x, wv = sp.symbols('x w')
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 12
a0, b0 = sp.Rational(1, 3), sp.Rational(1, 5)
alpha = a0/(1 - wv/2)            # q = w^2 alpha(w)
beta = b0/(1 + wv/3) + wv/7      # h = 1/w + beta(w)

# ---------- (1) formal series ----------
qser = sp.series(wv*alpha, wv, 0, NMAX+2).removeO()            # q/w on the axis: sum V_n(1) w^n
user = sp.series(1/(1 + wv*beta), wv, 0, NMAX+2).removeO()     # u/w on the axis: sum U_n(1) w^n
Vax = [qser.coeff(wv, n) for n in range(NMAX+1)]
Uax = [user.coeff(wv, n) for n in range(NMAX+1)]
L = lambda y: sp.expand(sp.diff((1-x**2)*sp.diff(y, x), x))

def solve_leg(c, S, lres, axis_value):
    """polynomial solution of L y + c y = S with y(1)=axis_value; returns (y, solvable)"""
    S = sp.Poly(sp.expand(S), x)
    D = max(S.degree() if not S.is_zero else 0, lres if lres >= 0 else 0)
    cs = sp.symbols('c0:%d' % (D+1))
    y = sum(ci*x**i for i, ci in enumerate(cs))
    eqs = sp.Poly(sp.expand(L(y) + c*y - S.as_expr()), x).all_coeffs() + [y.subs(x, 1) - axis_value]
    sol = sp.linsolve(eqs, cs)
    if sol == sp.EmptySet: return None, False
    return sp.expand(y.subs(dict(zip(cs, list(sol)[0])))), True

U = [sp.Integer(1)]; V = [sp.Integer(0)]
ok = True
for n in range(1, NMAX+1):
    S = -2*sum((i+1)*(n-i+1)*V[i]*V[n-i] + (1-x**2)*sp.diff(V[i], x)*sp.diff(V[n-i], x) for i in range(1, n)) \
        - sum((U[n-j]-V[n-j])*((j+1)*(j+2)*V[j] + L(V[j])) for j in range(1, n))
    Vn, o1 = solve_leg((n+1)*(n+2), S, n+1, Vax[n]); V.append(Vn)
    S = 2*Vn + 2*sum((i+1)*(n-i+1)*U[i]*U[n-i] + (1-x**2)*sp.diff(U[i], x)*sp.diff(U[n-i], x) for i in range(1, n)) \
        - sum((U[n-j]-V[n-j])*((j+1)*(j+2)*U[j] + L(U[j])) for j in range(1, n))
    Un, o2 = solve_leg(n*(n-1), S, n-1, Uax[n]); U.append(Un)
    ok = ok and o1 and o2
print("(1) all Legendre problems solvable with polynomial solutions (no logs):", ok)
xs = np.linspace(-1, 1, 401)
print("  n  degU degV   sup|U_n|      sup|V_n|     ratio_U  ratio_V   (sup over -1<=x<=1)")
pu = pv = None
for n in range(1, NMAX+1):
    du, dv = sp.Poly(U[n], x).degree(), sp.Poly(V[n], x).degree()
    su = np.max(np.abs(sp.lambdify(x, U[n], 'numpy')(xs)*np.ones_like(xs)))
    sv = np.max(np.abs(sp.lambdify(x, V[n], 'numpy')(xs)*np.ones_like(xs)))
    print("%3d %4d %4d  %.6e  %.6e  %s %s" % (n, du, dv, su, sv,
          "%.3f" % (su/pu) if pu else "  -  ", "%.3f" % (sv/pv) if pv else "  -  "))
    pu, pv = su, sv
    assert du <= 2*n and dv <= 2*n
print("  degree bound deg <= 2n holds (observed: deg U_n, deg V_n <= n+1)")

# ---------- (2) numerical Wiener-Hopf factorization ----------
Nm = np.array([[0., -2.], [0., 0.]])
al = sp.lambdify(wv, alpha, 'numpy'); be = sp.lambdify(wv, beta, 'numpy')
def Maxis(w):
    h = 1/w + be(w); q = w**2*al(w); d = 1 - h*q
    return np.array([[(1+h*q)/d, -2*h/d], [-2*q/d, (1+h*q)/d]])
def scaled_symbol(lam, s, xx):
    om = xx + (1+xx)/(2*lam) - (1-xx)*lam/2
    M = Maxis(s*om)                       # 2x2xK
    D = np.array([s**-0.5, s**0.5])
    return np.einsum('i,ijk,j->kij', 1/D, M, D)   # D^{-1} M D
def wh(s, xx, centre, radius, K=128, npts=1024):
    xi = np.exp(2j*np.pi*np.arange(npts)/npts); lam = centre + radius*xi
    Sy = scaled_symbol(lam, s, xx)
    F = np.fft.fft(Sy, axis=0)/npts           # F[k] = coefficient of xi^k (k mod npts)
    c = lambda k: F[k % npts]
    # Z = X^{-1} = 1 + sum_{k=1..K} z_k xi^k, coefficients j=1..K of Sy*Z vanish
    A = np.zeros((2*K, 2*K), complex); B = np.zeros((2*K, 2), complex)
    for j in range(1, K+1):
        B[2*(j-1):2*j] = -c(j)
        for k in range(1, K+1):
            A[2*(j-1):2*j, 2*(k-1):2*k] = c(j-k)
    z = np.linalg.solve(A, B)
    Yinf = c(0) + sum(c(-k) @ z[2*(k-1):2*k] for k in range(1, K+1))      # (Sy Z)(xi=inf)
    xi0 = (0 - centre)/radius                                              # lambda = 0
    Z0 = np.eye(2) + sum(z[2*(k-1):2*k]*xi0**k for k in range(1, K+1))     # Z(lambda=0)=X(0)^{-1} (before normalising)
    Mhat = Yinf @ np.linalg.inv(Z0)            # Yhat -> Yhat X(0), X -> X(0)^{-1} X
    return Mhat
def series(s, xx, N=NMAX):
    return (sum(float(U[n].subs(x, xx))*s**n for n in range(N+1)), sum(float(V[n].subs(x, xx))*s**n for n in range(N+1)))
print("(2) Wiener-Hopf factorization vs series (U = u/s = 1/(s h), V = q/s); N=%d terms" % NMAX)
print("      s      x     contour(centre,radius)   U_WH         U_series     V_WH         V_series     |diff|   |Im|, symmetry defect")
for s, xx, ce, ra in [(0.05, 0.9, 0, 2), (0.1, 0.7, 0, 2), (0.1, 1.0, 0, 2), (0.1, 0.2, -0.3, 1.1),
                      (0.1, -0.5, -0.6, 0.75), (0.05, -0.9, -0.52, 0.55), (0.02, -0.98, -0.5, 0.505)]:
    lp = (1+xx)/(1-xx) if xx < 1 else np.inf
    assert abs(0-ce) < ra and abs(-1-ce) < ra and abs(lp-ce) > ra
    K = 128 if xx > -0.8 else (700 if xx > -0.95 else 1500)   # contour passes close to 0 and lambda_p near the south axis
    Mh = wh(s, xx, ce, ra, K=K, npts=8*K)
    Uw = -(1+Mh[0, 0])/Mh[0, 1]; Vw = -Mh[1, 0]/(1+Mh[0, 0])
    Us, Vs = series(s, xx)
    print("  %6.3f %6.2f   (%5.2f,%5.3f)   %.9f  %.9f  %.9f  %.9f  %.1e  %.1e %.1e" % (
        s, xx, ce, ra, Uw.real, Us, Vw.real, Vs, max(abs(Uw-Us), abs(Vw-Vs)), abs(Mh.imag).max(), abs(Mh[0,0]-Mh[1,1])))

# ---------- (3) Wiener norm of the perturbation on |lambda| = 2 ----------
def wiener_norm(Fvals, c=1.0):
    F = np.fft.fft(Fvals, axis=0)/Fvals.shape[0]
    return sum(np.linalg.norm(F[k], 2) for k in range(F.shape[0]))
print("(3) Wiener norm on |lambda|=2 of E = X0 (Ghat-1) X0^{-1}; real x in [3/5,1]")
npts = 2048; lam = 2*np.exp(2j*np.pi*np.arange(npts)/npts)
for s in [0.2, 0.1, 0.05, 0.02, 0.01, 0.005]:
    worst = 0
    for xx in [0.6, 0.7, 0.8, 0.9, 1.0]:
        om = xx + (1+xx)/(2*lam) - (1-xx)*lam/2
        Sy = scaled_symbol(lam, s, xx)
        eye = np.eye(2)[None]
        Y0inv = eye - Nm[None]*(lam/(lam+1))[:, None, None]
        X0 = eye - Nm[None]*(lam*(1-xx)/((1-xx)*lam-(1+xx)))[:, None, None]
        X0inv = eye + Nm[None]*(lam*(1-xx)/((1-xx)*lam-(1+xx)))[:, None, None]
        E = np.einsum('kij,kjl,klm->kim', Y0inv, Sy, X0inv) - eye    # Yhat0^{-1} S X0^{-1} - 1 = X0 (Ghat-1) X0^{-1}
        worst = max(worst, wiener_norm(E))
    print("   s = %.3f   max ||E||_W = %.4f   ratio to s: %.3f" % (s, worst, worst/s))
