"""
Order-by-order rational factorization for static, axisymmetric, purely electric
Einstein-Maxwell fields near the extremal RN / Bertotti-Robinson horizon point
(Weyl coordinates rho, zeta; s = sqrt(rho^2+zeta^2), x = zeta/s).

Potentials: u = A_t + N, w = A_t - N, h = 1/u, q = w.  Matrix
    Mc = (1 - h q)^(-1) [[1 + h q, -2 h], [-2 q, 1 + h q]],   field equation  div(Mc^-1 grad Mc) = 0  (flat R^3).
Spectral curve  W(tau) = zeta + rho (1 - tau^2)/(2 tau) = -(rho/(2 tau)) (tau - p)(tau - m),
    p = (zeta + s)/rho = cot(theta/2),   m = (zeta - s)/rho = -tan(theta/2),   p m = -1.
With T = tan(theta/2) everything is rational in (s, T, tau); T in (0, oo) covers BOTH hemispheres
(T = 1 is the equatorial plane), so identities proved here hold on the whole punctured neighbourhood.

Factorization  M(W(tau)) = Yh(tau) X(tau):
    X  has poles only at {p, oo},  X(0) = 1;     Yh has poles only at {m, 0},  Mc = Yh(oo).
Data on the north axis (seed):  h = 1/W + eps*b,  q = eps*a*W^2  (b: l=0 MP mode, a: l=2 non-MP mode).

Checks performed (all exact):
 (0) tr (Mc^-1 dMc)^2 is proportional to dh dq/(1-hq)^2  (the sigma model of the static problem);
 (1) the factors are obtained order by order by splitting a rational remainder (partial fractions);
 (2) Mc solves the full nonlinear field equation through O(eps^3) identically in (s, T): both hemispheres;
 (3) h_k, q_k are pure powers of s times polynomials in x at each order (no logarithm, regular on both axes);
 (4) the 'unit-circle' choice in the southern hemisphere exchanges p <-> m, i.e. s -> -s: sign-flipped solution;
 (5) first order: conformal factor kappa, its (1-x^2) factor, and x-independence of the order-s term of
     e^kappa/nu^2 (needed for the horizon-crossing coordinates).
"""
import sympy as sp

s, T, tau, eps, a, b = sp.symbols("s T tau epsilon a b", positive=True)
ORDER = 3
out = open("out_wh_factorization_check.txt", "w")


def log(msg):
    print(msg, flush=True); out.write(msg+"\n")


rho = 2*s*T/(1+T**2)
zeta = s*(1-T**2)/(1+T**2)
xT = (1-T**2)/(1+T**2)
p, m = 1/T, -T
W = -(rho/(2*tau))*(tau-p)*(tau-m)
assert sp.simplify(W - (zeta + rho*(1-tau**2)/(2*tau))) == 0


def Mmat(h, q):
    return sp.Matrix([[1+h*q, -2*h], [-2*q, 1+h*q]])/(1-h*q)


# (0) sigma-model metric
hh, qq, dh, dq = sp.symbols("h q dh dq")
M_ = Mmat(hh, qq)
dM = M_.diff(hh)*dh + M_.diff(qq)*dq
tr = sp.simplify((M_.inv()*dM*M_.inv()*dM).trace())
log(f"(0) tr (M^-1 dM)^2 = {sp.factor(tr)}   [target metric dh dq/(1-hq)^2 = -du dw/(u-w)^2 with u=1/h, w=q]")

# seed monodromy matrix, expanded in eps
wsym = sp.Symbol("w")
Mseed = Mmat(1/wsym + eps*b, eps*a*wsym**2)
Mser = [sp.simplify(Mseed.applyfunc(lambda e: sp.series(e, eps, 0, ORDER+1).removeO().coeff(eps, k))) for k in range(ORDER+1)]
Mk = [mk.subs(wsym, W).applyfunc(sp.cancel) for mk in Mser]

# zeroth order (Bertotti-Robinson):  M0 = 1 + N/W, N nilpotent
N = sp.Matrix([[0, -2], [0, 0]])
assert sp.simplify(Mk[0] - (sp.eye(2) + N/W)) == sp.zeros(2, 2)
Ap = sp.cancel(-2*p/(rho*(p-m)))
alpha = Ap/(tau-p) + Ap/p                 # pole at p only, alpha(0) = 0
X = [sp.eye(2) + N*alpha]
Yh = [(sp.eye(2) + N*(1/W - alpha)).applyfunc(sp.cancel)]
X0inv = sp.eye(2) - N*alpha
Y0inv = sp.eye(2) - N*(1/W - alpha)


def split_plus(f):
    """part of the rational function f(tau) with poles at {p, oo}, normalised to vanish at tau = 0"""
    f = sp.cancel(f)
    if f == 0:
        return sp.Integer(0)
    ap = sp.apart(f, tau)
    plus = 0
    for term in sp.Add.make_args(ap):
        num, den = sp.fraction(sp.together(term))
        if den.has(tau):
            if sp.simplify(den.subs(tau, p)) == 0:
                plus += term
            else:
                assert sp.simplify(den.subs(tau, m)) == 0 or sp.simplify(den.subs(tau, 0)) == 0, term
        else:
            pol = sp.Poly(sp.expand(term), tau)
            for (d,), c in pol.terms():
                if d >= 1:
                    plus += c*tau**d
    return sp.cancel(plus - plus.subs(tau, 0))


def at_infinity(f):
    sg = sp.Symbol("sigma")
    return sp.cancel(sp.cancel(f.subs(tau, 1/sg)).subs(sg, 0))


for k in range(1, ORDER+1):
    Rk = Mk[k]
    for i in range(1, k):
        Rk = Rk - Yh[i]*X[k-i]
    Tk = (Y0inv*Rk*X0inv).applyfunc(sp.cancel)
    Pk = Tk.applyfunc(split_plus)
    X.append((Pk*X[0]).applyfunc(sp.cancel))
    Yh.append((Yh[0]*(Tk - Pk)).applyfunc(sp.cancel))
    # consistency: the order-k identity
    chk = Mk[k] - sum((Yh[i]*X[k-i] for i in range(0, k+1)), sp.zeros(2, 2))
    assert chk.applyfunc(sp.cancel) == sp.zeros(2, 2)
    # pole structure of the new factors
    for e in X[k]:
        den = sp.fraction(sp.cancel(e))[1]
        assert sp.cancel(den.subs(tau, m)) != 0 and sp.cancel(den.subs(tau, 0)) != 0
        assert sp.cancel(e.subs(tau, 0)) == 0
    log(f"(1) order {k}: remainder split by partial fractions; X_{k} has poles only at (p, oo), X_{k}(0)=0; identity M_{k} = sum Yh_i X_(k-i) holds")

Mc = [Yh[k].applyfunc(at_infinity) for k in range(ORDER+1)]
Mtot = sum((eps**k*Mc[k] for k in range(ORDER+1)), sp.zeros(2, 2))


def trunc(mat):
    return mat.applyfunc(lambda e: sum(sp.cancel(sp.expand(e).coeff(eps, k))*eps**k for k in range(ORDER+1)))


# (2) field equation through O(eps^ORDER)
M0i = Mc[0].inv()
D = (Mtot - Mc[0])*M0i
Minv = M0i*sum(((-D)**j for j in range(ORDER+1)), sp.zeros(2, 2))
Minv = trunc(Minv)
assert trunc(Minv*Mtot - sp.eye(2)) == sp.zeros(2, 2)
sinth = 2*T/(1+T**2)
dth = lambda e: (1+T**2)/2*sp.diff(e, T)
As = trunc(Minv*Mtot.diff(s))
Ath = trunc(Minv*Mtot.applyfunc(dth))
div = (s**2*As).diff(s)/s**2 + (sinth*Ath).applyfunc(dth)/(s**2*sinth)
div = trunc(div)
log(f"(2) div(Mc^-1 grad Mc) through O(eps^{ORDER}) = {div.tolist()}   (identically in s, T: both hemispheres)")
assert div == sp.zeros(2, 2)
detc = sum(sp.cancel(sp.expand(Mtot.det()).coeff(eps, k))*eps**k for k in range(ORDER+1))
log(f"    det Mc = {detc},  Mc_11 - Mc_22 = {trunc(sp.Matrix([[Mtot[0,0]-Mtot[1,1]]]))[0]}")

# (3) potentials
xs = sp.Symbol("x")
hser = sp.series(-Mtot[0, 1]/(Mtot[0, 0]+1), eps, 0, ORDER+1).removeO()
qser = sp.series(-Mtot[1, 0]/(Mtot[0, 0]+1), eps, 0, ORDER+1).removeO()


def to_x(e):
    e = sp.cancel(e)
    e2 = sp.cancel(e.subs(T, sp.sqrt((1-xs)/(1+xs))))
    return sp.factor(sp.simplify(e2))


hx, qx = {}, {}
for k in range(ORDER+1):
    hx[k] = to_x(sp.expand(hser).coeff(eps, k)); qx[k] = to_x(sp.expand(qser).coeff(eps, k))
    log(f"(3) order {k}:  h_{k} = {hx[k]}")
    log(f"             q_{k} = {qx[k]}")
    for e in (hx[k]*s if k == 0 else hx[k], qx[k]):
        assert sp.Poly(sp.expand(e), xs, s) is not None      # polynomial in x and s
        assert not e.has(sp.log)

# (4) unit-circle factorization in the south = exchange of the roles of p and m = (s -> -s)
log("(4) exchanging p <-> m in the zeroth-order factor gives h_0 -> " +
    str(sp.simplify((sp.eye(2) + N*(sp.cancel(-2*m/(rho*(m-p)))/m*(-1)))[0, 1]/(-2))) +
    f"   (correct branch: h_0 = {hx[0]})")

# (5) first-order conformal factor and the order-s term of e^kappa/nu^2
th = sp.Symbol("theta", positive=True)
u1 = sp.expand(sp.series(1/(sum(eps**k*hx[k] for k in range(2))), eps, 0, 2).removeO()).coeff(eps, 1)
w1 = qx[1]
u1t, w1t = [e.subs(xs, sp.cos(th)) for e in (u1, w1)]
# u = s + eps u1, w = eps w1;  f_ab = -2 (u_a w_b + u_b w_a)/(u-w)^2 ;  k_rho = rho (f_rr - f_zz), k_zeta = 2 rho f_rz
def grad(f):
    fr = sp.sin(th)*sp.diff(f, s) + sp.cos(th)/s*sp.diff(f, th)
    fz = sp.cos(th)*sp.diff(f, s) - sp.sin(th)/s*sp.diff(f, th)
    return fr, fz
sr, sz = sp.sin(th), sp.cos(th)
wr, wz = grad(w1t)
frr = -2*(2*sr*wr)/s**2; fzz = -2*(2*sz*wz)/s**2; frz = -2*(sr*wz + sz*wr)/s**2
krho = s*sp.sin(th)*(frr - fzz); kzeta = 2*s*sp.sin(th)*frz
ks = sp.simplify(sp.sin(th)*krho + sp.cos(th)*kzeta)
kth = sp.simplify(s*(sp.cos(th)*krho - sp.sin(th)*kzeta))
kappa1 = sp.simplify(sp.integrate(ks, (s, 0, s)))
assert sp.simplify(sp.diff(kappa1, th) - kth) == 0
kx = sp.factor(sp.simplify(kappa1.subs(sp.cos(th), xs).subs(sp.sin(th)**2, 1-xs**2)))
log(f"(5) first order: u_1 = {sp.factor(u1)},  w_1 = {sp.factor(w1)},  kappa_1 = {kx}")
c1 = sp.simplify((kappa1 - 2*(u1t - w1t)/s)/s)
c1 = sp.simplify(sp.expand(sp.expand_trig(c1)).subs(sp.sin(th)**2, 1-sp.cos(th)**2))
log(f"    order-s coefficient of e^kappa/nu^2 (divided by 4 eps): {sp.simplify(c1)}   (must not depend on theta)")
assert sp.simplify(sp.diff(c1, th)) == 0
log("ALL CHECKS PASSED")
out.close()
