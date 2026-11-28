"""Numerical checks and examples for eft_detuning.md. Run from this directory."""
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import constants as sc
from scipy.special import eval_legendre, roots_legendre


def angular_example():
    """Apply the sphere addition-theorem projectors to the Letter's cubic maps."""
    z, weights = roots_legendre(22)
    phi = 2 * np.pi * np.arange(48) / 48
    z, phi = np.meshgrid(z, phi, indexing="ij")
    radius = np.sqrt(1 - z**2)
    points = np.stack((radius * np.cos(phi), radius * np.sin(phi), z), -1).reshape(-1, 3)
    weight = np.repeat(weights, 48) / (2 * 48)
    nx, ny, nz = points.T
    q = (nx**2 - ny**2) / 2
    dots = points @ points.T

    def project(degree, values, dot=dots):
        return (2 * degree + 1) * (eval_legendre(degree, dot) @ (weight * values))

    h2, h4 = project(2, q**2), project(4, q**2)

    def cubic(octupole, ray):
        dot = points @ ray
        return (project(3, octupole * (15*h2/28 - 55*h4/126), dot),
                project(5, octupole * (-57*h2/22 + 1235*h4/396), dot))

    north = cubic(eval_legendre(3, nz), np.array([0., 0., 1.]))
    assert np.allclose(north, [-1/63, 95/693], rtol=0, atol=1.e-12)
    ray = np.array([2., 1., 1.]) / np.sqrt(6)
    l3, l5 = cubic(nx*ny*nz, ray)
    exact = -37 / (1386 * np.sqrt(6))
    assert abs(l3 + l5 - exact) < 5.e-14
    t = -8*q
    dot = points @ ray
    # Coefficients of the linear, quadratic and cubic tides in the exact
    # pure-a level-three invariant on the s=1 sphere, divided by a/R_h^2.
    level3 = (-96/7 * (-2), 12/5 * project(2, t**2, dot),
              -3/10*project(2, t**3, dot)-5/54*project(4, t**3, dot))
    return north, (l3, l5), mp.mpf(1)/4, -37/(1386*mp.sqrt(6)), level3


def radial_check():
    """Compare the quotient with independent integration of the RG source."""
    highest_error = mp.mpf(0)
    for u, v in [("0.006","-0.004"), ("-0.001","0.003"), ("0.02","0.02"),
                 ("0.00000000001","0.000000000011"), ("0","0")]:
        u, v = mp.mpf(u), mp.mpf(v)
        for logx in [-1, -15, -220]:
            x = mp.exp(logx)
            exact = x**(4+v) * (mp.expm1((u-v)*logx)/(u-v) if u != v else logx)
            integral = x**(4+v) * mp.quad(lambda t: mp.exp((u-v)*t), [0, logx])
            highest_error = max(highest_error, abs(exact/integral - 1))
    assert highest_error < mp.mpf("1e-50")
    return highest_error


def plot_crossover(scale, epsilon, x_inner):
    """The two specified nonanalytic contributions to the affine fourth derivative."""
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    x = np.geomspace(1e-6, .1, 400)
    eps_cross = np.sqrt(float(scale)/(x*np.abs(np.log(x))))
    fig, ax = plt.subplots(figsize=(7.1, 4.1), layout="constrained")
    ax.fill_between(x, 1.e-4, eps_cross, color="#e7eff5")
    ax.fill_between(x, eps_cross, .1, color="#f4eadb")
    ax.plot(x, eps_cross, color="#363b42", lw=2)
    ax.axhline(float(epsilon), color="#69727a", ls="--", lw=1)
    ax.scatter([float(x_inner)], [float(epsilon)], color="#292c31", s=28, zorder=3)
    ax.annotate(r"$x_\times$" + f" = {float(x_inner):.2g}", xy=(float(x_inner), float(epsilon)),
                xytext=(8, 13), textcoords="offset points", ha="left", fontsize=10)
    ax.text(7e-4, .037, "Classical level-four log larger", color="#68471a", fontsize=10)
    ax.text(3.8e-6, 4.2e-4, "Linear EFT quadrupole larger", color="#255472", fontsize=10)
    ax.set(xscale="log", yscale="log", xlim=(x[0],x[-1]), ylim=(1e-4,.1),
           xlabel=r"Affine distance $x=r/r_+$", ylabel=r"Tidal amplitude $\epsilon$")
    ax.tick_params(which="both", direction="out")
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(Path(__file__).with_name("eft_crossover.png"), dpi=180)
    plt.close(fig)


def main():
    mp.mp.dps = 65
    north, angular, qhat, lhat, level3 = angular_example()
    worst = radial_check()
    alpha = mp.mpf(str(sc.alpha))
    compton = mp.mpf(str(sc.hbar / (sc.m_e * sc.c)))
    planck = mp.mpf(str((sc.hbar * sc.G / sc.c**3)**.5))
    critical_radius = mp.sqrt(alpha) * compton**2 / planck
    # F_geometric = sqrt(4 pi G) F_canonical for the field normalization.
    root_a = mp.sqrt(alpha/(90*mp.pi)) * critical_radius
    radius = mp.mpf("1e11")
    ahat = (root_a/radius)**2
    eps = mp.mpf("0.01")
    octupole = 1/(3*mp.sqrt(6))
    out = []

    def log(message):
        out.append(message)

    def num(value):
        return mp.nstr(value, 10)

    log(f"sphere north pole (lambda3, lambda5) = {north}")
    log(f"comparison ray (2,1,1)/sqrt(6): (lambda3,lambda5)={angular}, sum={num(lhat)}, Q={num(qhat)}")
    log(f"radial quotient vs 65-digit quadrature, worst relative error {num(worst)}")
    log(f"electron reduced Compton wavelength {num(compton)} m; Planck length {num(planck)} m")
    log(f"EH critical radius {num(critical_radius)} m; sqrt(a_EH)={num(root_a)} m")
    log(f"R_h={num(radius)} m, chi={num(critical_radius/radius)}, a/R_h^2={num(ahat)}")
    for name, a, d in [("QED at R_h=1e11 m", ahat, 0),
                        ("geometrical UV with Lambda R_h=1e4 and a_bar=d_bar=1",
                         mp.mpf("1e-8"), mp.mpf("1e-8"))]:
        scale = (mp.mpf(12)/175)*abs((20*a+31*d)*qhat/lhat)
        y = scale / eps**2
        inner = -y / mp.lambertw(-y, -1).real
        oct_ratio = abs(mp.mpf(2)/7*(44*a+67*d)*octupole/(eps**2*lhat))
        assert abs(inner*abs(mp.log(inner))-y) < mp.mpf("1e-55")
        log(f"{name}: sqrt(scale)={num(mp.sqrt(scale))}, eps={num(eps)}, y={num(y)}, "
            f"x_inner={num(inner)}, linear octupole / classical log={num(oct_ratio)}")
        if name.startswith("QED"):
            log(f"inner affine distance {num(inner*radius)} m")
            correction = 1 + eps * level3[1]/level3[0] + eps**2 * level3[2]/level3[0]
            log(f"complete pure-a level-three / linear level-three amplitude at this ray = {num(correction)}")
            plot_crossover(scale, eps, inner)
        for x in [mp.mpf(".001"), mp.mpf(".01"), mp.mpf(".1")]:
            log(f"  x={num(x)}: classical / linear-quadrupole singular derivative={num(x*abs(mp.log(x))/y)}")
    result = "\n".join(out) + "\n"
    Path(__file__).with_name("eft_numbers_output.txt").write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
