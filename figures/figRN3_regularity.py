"""Fig. 3 of the Reissner-Nordstrom Letter (single column): why regularity at the horizon induces a multipole moment.

Around Schwarzschild of mass k the regular linear mode of delta log N at degree nu is
    T_nu(t) = (t^2 - 1) P_nu''(t) / [nu (nu - 1) p_nu],     t = rho/k,   p_nu = 2^-nu Gamma(2 nu + 1) / Gamma(nu + 1)^2.
At third order the source resonates with T_l, and the solution that is regular at the horizon t = 1 is L_l W_l(t) with
    W_l(t) = d T_nu(t) / d nu  at nu = l,          W_l ~ t^l log t  for large t.
Its part of parity opposite to T_l is the decaying solution,
    O_l(t) = (t^2 - 1) Q_l''(t) / [l (l - 1) p_l]  ->  R_l2 t^(-l-1),     R_32 = 8/105,
and the rest, E_l = W_l - O_l, is the logarithmic solution without a tail. E_l and O_l have simple poles at the horizon
that cancel in W_l. The figure shows the three functions for l = 3, divided by t^3, against (rho - k)/k.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np

HERE = Path(__file__).resolve().parent
import pubstyle
import figcheck

pubstyle.apply(8.0)
P = pubstyle.PALETTE
GREEN, MUTED = P["green"], "#6E6E6E"
FS = 7.6
DASH = (0, (4.2, 1.8))

mp.mp.dps = 30
ELL = 3


def p_nu(nu):
    return mp.mpf(2)**(-nu)*mp.gamma(2*nu + 1)/mp.gamma(nu + 1)**2


def T_nu(nu, t):
    return (t*t - 1)*(nu + 1)*(nu + 2)/(8*p_nu(nu))*mp.hyp2f1(2 - nu, nu + 3, 3, (1 - t)/2)


def W_reg(t):
    return mp.diff(lambda nu: T_nu(nu, t), ELL)


def Q3(t):
    return (5*t**3 - 3*t)/4*mp.log((t + 1)/(t - 1)) - mp.mpf(5)/2*t*t + mp.mpf(2)/3


def O_tail(t):
    return (t*t - 1)*mp.diff(Q3, t, 2)/(ELL*(ELL - 1)*p_nu(ELL))


assert abs(T_nu(3, mp.mpf(2)) - 6) < mp.mpf("1e-20")                       # T_3 = t (t^2 - 1)
assert abs(O_tail(mp.mpf(400))*mp.mpf(400)**4 - mp.mpf(8)/105) < 1e-6        # the tail R_32 t^-4
assert abs(W_reg(1 + mp.mpf("1e-9"))) < 1e-8                                 # regular: W vanishes at the horizon
assert abs(W_reg(mp.mpf(300))/mp.mpf(300)**3 - mp.log(300)) < 1e-3           # W ~ t^3 log t
eps = mp.mpf("1e-7")
assert abs(O_tail(1 + eps)*eps - mp.mpf(1)/15) < 1e-5                        # simple poles of residue +1/15 and -1/15
assert abs((W_reg(1 + eps) - O_tail(1 + eps))*eps + mp.mpf(1)/15) < 1e-5

xi = np.logspace(-2.25, 1.5, 260)                                           # (rho - k)/k
t_mp = [1 + mp.mpf(float(v)) for v in xi]
w = np.array([float(W_reg(t)/t**3) for t in t_mp])
o = np.array([float(O_tail(t)/t**3) for t in t_mp])
e = w - o

W_IN, H_IN = pubstyle.WIDTH["aps1"], 2.20
fig = plt.figure(figsize=(W_IN, H_IN))
ax = fig.add_axes([0.128, 0.19, 0.855, 0.79])
ax.set_xscale("log")
ax.set_xlim(xi[0], xi[-1])
ax.set_ylim(-1.6, 3.6)
ax.set_xlabel(r"distance from the horizon $(\varrho-k)/k$", labelpad=1.5)
ax.set_ylabel(r"third-order lapse $/\,(\varrho/k)^3$", labelpad=2)
ax.set_yticks([-1, 0, 1, 2, 3])
ax.set_xticks([1e-2, 1e-1, 1, 10])
ax.set_xticklabels(["0.01", "0.1", "1", "10"])
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.tick_params(top=False, right=False, which="both")
ax.axhline(0.0, color="0.80", lw=0.6, zorder=1)
ax.plot(xi, e, color=MUTED, lw=1.15, ls=DASH, zorder=3)
ax.plot(xi, o, color=GREEN, lw=1.25, ls=(0, (1.0, 1.6)), zorder=3)
ax.plot(xi, w, color="black", lw=1.4, zorder=4)
ax.text(0.082, -1.03, "logarithm\nwithout tail", color=MUTED, fontsize=FS, ha="left", va="center", linespacing=1.05)
ax.text(0.047, 1.72, "tail alone\n(induced moment)", color=GREEN, fontsize=FS, ha="left", va="center", linespacing=1.05)
ax.text(29.0, 0.47, "regular at the horizon", color="black", fontsize=FS, ha="right", va="center")
ax.text(12.5, 3.12, r"$\simeq\log(\varrho/k)$", color="black", fontsize=FS, ha="right", va="center")

problems = figcheck.check_and_save(fig, "figRN3_regularity", HERE)
