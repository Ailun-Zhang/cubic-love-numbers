import mpmath as mp
mp.mp.dps = 40
def R(c):
    return mp.tan(mp.pi*c)*mp.gamma(c+1)**2/(2**(2*c+1)*mp.gamma(c+mp.mpf(1)/2)*mp.gamma(c+mp.mpf(3)/2))
for n,ex in ((2,mp.mpf(4)/45),(4,mp.mpf(64)/11025)):
    Rp = mp.diff(R, n)
    print("R'(%d) ="%n, Rp, " expected", ex, " (2n+1)R' =", (2*n+1)*Rp)
# dP_nu/dnu at nu=n for t>1: check form  P_n(t) log((1+t)/2) + polynomial, and the large-t tail coefficient
def dP(n,t):
    return mp.diff(lambda nu: mp.legenp(nu,0,t,type=3), n)
for n in (2,4):
    # leading coefficient A(n) of P_n
    A = mp.binomial(2*n,n)/2**n
    # fit tail: dP - [P_n log t * ... ] is messy; instead use exact representation dP/dnu = P_n log((1+t)/2) + W(t) with polynomial W.
    # Large-t expansion of P_n(t) log((1+t)/2): log t - log 2 + 1/t - 1/(2t^2)+...  The t^(-n-1) coefficient of the full function:
    # extract numerically by Richardson on t^(n+1) * [dP - truncated series]. Simpler: compare with A*R'(n) through high-precision evaluation at large t
    import sympy as sp
    ts = sp.symbols('t')
    Pn = sp.legendre(n, ts)
    # polynomial W from the known formula dP_nu/dnu|_n = P_n log((t+1)/2) + sum; determine by fitting at n+1 points
    pts = [mp.mpf(k+2) for k in range(n+1)]
    vals = [dP(n,p) - mp.mpf(sp.N(Pn.subs(ts, sp.Float(str(p),40)),40))*mp.log((1+p)/2) for p in pts]
    M = mp.matrix([[p**j for j in range(n+1)] for p in pts])
    co = mp.lu_solve(M, mp.matrix(vals))
    W = sum(sp.nsimplify(sp.Float(str(co[j]),30), rational=True, tolerance=1e-25)*ts**j for j in range(n+1))
    # check at another point
    p = mp.mpf(7.5)
    err = dP(n,p) - (mp.mpf(sp.N(Pn.subs(ts,sp.Float(str(p),40)),40))*mp.log((1+p)/2) + mp.mpf(sp.N(W.subs(ts,sp.Float(str(p),40)),40)))
    print("n=%d: dP/dnu = P_n log((1+t)/2) + W, W ="%n, W, "  check error", mp.nstr(err,5))
    # tail: series of P_n(t)*log(1+1/t) + P_n*(log t - log 2) + W at large t; coefficient of t^(-n-1)
    z = sp.symbols('z')  # z = 1/t
    ser = sp.series(Pn.subs(ts,1/z)*sp.log(1+z), z, 0, n+3).removeO()
    tail = sp.nsimplify(ser.coeff(z, n+1))
    print("    coefficient of t^(-n-1):", tail, "  A(n)*R'(n) =", sp.nsimplify(sp.Rational(sp.binomial(2*n,n),2**n))*{2:sp.Rational(4,45),4:sp.Rational(64,11025)}[n])
