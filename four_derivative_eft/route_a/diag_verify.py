"""High-precision checks of the affine invariant and the F^4 quadrupolar log.

Run python diag_verify.py.  The radial residuals use the conformally reduced
three-dimensional static equations, independently of the four-dimensional
Christoffel calculation in diag_f4_linear.wl.  All radii use R_h = 1.
"""
from mpmath import mp


mp.dps = 65
L = 6


def check_rows(x, with_log):
    def residual(a):
        f = lambda s: (s / (1 + s))**2 + a * (
            -8 / (5 * (1 + s)) + 2 / (1 + s)**2 - 2 / (5 * (1 + s)**6))
        E = lambda s: 1 / (1 + s)**2 + a * (
            1 / (1 + s)**2 - 4 / (1 + s)**6)
        # U=log N=Ub+u Y; ds_bar^2=dx^2+B^2(1+kap Y)dOmega^2.
        B = lambda s: mp.sqrt(f(s)) * (1 + s)
        Ub = lambda s: mp.log(f(s)) / 2
        h0 = lambda s: s * (1 / (1 + s) - (1 + s))
        h = lambda s: h0(s) + a * (-10*s**2 + 897*s**3/7 -
                                   with_log*96*s**3*mp.log(s)/7)
        k = lambda s: 4*s - h0(s) + a * (20*s + 34*s**2 - 1229*s**3/7 +
                                          with_log*96*s**3*mp.log(s)/7)
        p = lambda s: s**2 * (1 + 1/(1+s)**2)/2 + a * (
            20*s**3 - with_log*48*s**4*mp.log(s)/7)
        kap = lambda s: h(s) + k(s)
        u = lambda s: h(s) / 2
        J = lambda s: mp.diff(B, s) / B(s)
        flux1 = lambda s: B(s)**2 / f(s) * (
            E(s)*(kap(s)-h(s))*(1+4*a*E(s)**2) +
            (1+12*a*E(s)**2)*mp.diff(p,s))
        b, j, ubp, el = B(x), J(x), mp.diff(Ub,x), E(x)
        hp, pp, kp, kpp = mp.diff(h,x), mp.diff(p,x), mp.diff(kap,x), mp.diff(kap,x,2)
        scalar_source = (2*el*(1+4*a*el**2)*pp-h(x)*(el**2+2*a*el**4))/f(x)
        lapse = mp.diff(u,x,2) + 2*j*mp.diff(u,x) - L*u(x)/b**2 + kp*ubp - scalar_source
        ric_xx = -kpp - 2*j*kp - 2*ubp*hp + 2*scalar_source
        ric_xA = -kp/2 - 2*ubp*u(x) + 2*el*(1+4*a*el**2)*p(x)/f(x)
        ric_ang = (L*kap(x)/2 - b**2*((mp.diff(J,x)+2*j*j)*kap(x)+kpp/2+2*j*kp)
                   - 4*a*b**2/f(x)*(el**4*(kap(x)-h(x))+4*el**3*pp))
        maxwell = mp.diff(flux1,x) - L*(1+4*a*el**2)*p(x)/f(x)
        return [lapse/x, ric_xx/x, ric_xA/x**2, ric_ang/x**3, maxwell/x**2]
    return [mp.diff(lambda a: residual(a)[i],0) for i in range(5)]


def check_conditional_crossover():
    # Magnitudes after dividing the fourth derivative by the cubic coefficient.
    for s in (1, 3):
        for v in ("0.001", "0.000001"):
            y = mp.mpf(v)
            root = mp.exp(mp.lambertw(-s*y, -1).real / s)
            independent = mp.findroot(lambda u: mp.exp(s*u)*(-u)-y,
                                      (mp.log(root)*mp.mpf("1.03"), mp.log(root)*mp.mpf(".98")))
            assert abs(mp.log(root) - independent) < mp.mpf("1e-50")
            print(f"s={s}   y={y}   x={mp.nstr(root,12)}")


if __name__ == "__main__":
    print("Static quotient Ricci (xx,xA,AB), log-lapse and Maxwell residuals.")
    print("Each row divided by its level-three radial power.  Results give")
    print("max(abs(coefficient of a)), with and without the candidate log.")
    for small in ("0.01", "0.0001", "0.000001", "0.00000001"):
        x = mp.mpf(small)
        kept, dropped = check_rows(x,True), check_rows(x,False)
        print(small, mp.nstr(max(map(abs,kept)),12), mp.nstr(max(map(abs,dropped)),12))
    assert max(map(abs,kept)) < mp.mpf("0.001")
    assert max(map(abs,dropped)) > 1
    print("Crossover x^s |log x|=y, W_-1 vs. independent numerical root")
    check_conditional_crossover()
