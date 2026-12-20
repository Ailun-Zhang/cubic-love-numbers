"""Charge dependence for the Reissner-Nordstrom Letter (single column): the cubic response from Schwarzschild to extremality.

A black hole of mass M and charge Q in the static tide of three equal neutral masses on a triangle (quadrupole
G2 P2(cos th), octupole G3 sin^3 th cos 3 phi, no growing moment of the electric potential). At third order the lapse N
and the electric potential Phi acquire the decaying harmonics
    delta N, delta Phi  contains  G2^2 G3 k^(l+4) {calN_l, calP_l}(M, Q) h_l(n) / rho^(l+1),   k = sqrt(M^2 - Q^2),
with the exact polynomials calN_l, calP_l of love_charge.json (from the original figures directory). The figure shows
k^(l+4) calN_l and k^(l+4) calP_l at fixed M, each divided by its Schwarzschild value calN_l(M, 0) M^(l+4), for l = 3
and l = 5. The glyph in the corner is the configuration, drawn as in the polygon figure: the horizon, the circle of the masses and
the three masses.
"""
import json
from fractions import Fraction as Fr
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
import pubstyle
import figcheck

pubstyle.apply(8.0)
P = pubstyle.PALETTE
BLUE, RED, DARK = P["blue"], P["vermillion"], "#1F1F1F"
FS = 7.6
DASH = (0, (4.2, 1.8))

data = json.loads((HERE / "love_charge.json").read_text(encoding="utf-8"))
q = np.linspace(0.0, 1.0, 1201)


def curves(l):
    n40, n22, n04 = (float(Fr(s)) for s in data[f"l{l}"]["N"])
    p31, p13 = (float(Fr(s)) for s in data[f"l{l}"]["P"])
    kpow = (1.0 - q*q)**((l + 4)/2)
    return kpow*(n40 + n22*q**2 + n04*q**4)/n40, kpow*q*(p31 + p13*q**2)/n40


n3, p3 = curves(3)
n5, p5 = curves(5)

W_IN, H_IN = pubstyle.WIDTH["aps1"], 2.12
AX = [0.132, 0.205, 0.845, 0.775]
fig = plt.figure(figsize=(W_IN, H_IN))
ax = fig.add_axes(AX)
ax.set_xlim(0.0, 1.0)
ax.set_ylim(0.0, 1.06)
ax.set_ylabel("mixed moment (normalized)", labelpad=2)
ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1"])
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.tick_params(top=False, right=False, which="both")

# the two ends of the axis are named below the tick labels, with the axis label between them
YLAB = -0.165
ax.text(0.0, YLAB, "Schwarzschild", transform=ax.transAxes, fontsize=FS, color=DARK, ha="left", va="center")
ax.text(0.5, YLAB, r"charge $Q/M$", transform=ax.transAxes, fontsize=9.0, color="black", ha="center", va="center")
ax.text(1.0, YLAB, "extremal", transform=ax.transAxes, fontsize=FS, color=DARK, ha="right", va="center")

ax.plot(q, n3, color=BLUE, lw=1.35, zorder=4, clip_on=False)
ax.plot(q, n5, color=RED, lw=1.35, zorder=4, clip_on=False)
ax.plot(q, p3, color=BLUE, lw=1.15, ls=DASH, zorder=3, clip_on=False)
ax.plot(q, p5, color=RED, lw=1.15, ls=DASH, zorder=3, clip_on=False)

# direct labels: the two families, and the two multipoles by colour
ax.text(0.315, 0.885, r"lapse $\delta N$", color=DARK, fontsize=FS, ha="left", va="center")
ax.text(0.055, 0.405, r"potential $\delta\Phi$", color=DARK, fontsize=FS, ha="left", va="center")
ax.text(0.535, 0.545, r"$\ell=3$", color=BLUE, fontsize=FS, ha="left", va="center")
ax.text(0.385, 0.455, r"$\ell=5$", color=RED, fontsize=FS, ha="right", va="center")


def glyph(x0, y0, size, n_masses):
    """The configuration as in the polygon figure: horizon (circle), the circle of the masses and the masses, seen from above."""
    a = ax.inset_axes([x0, y0, size, size*(AX[2]*W_IN)/(AX[3]*H_IN)])
    a.set_aspect("equal")
    a.set_xlim(-1.3, 1.3)
    a.set_ylim(-1.3, 1.3)
    a.axis("off")
    a.add_patch(plt.Circle((0, 0), 1.0, fc="white", ec="black", lw=0.6, zorder=2))
    a.add_patch(plt.Circle((0, 0), 1.2, fc="none", ec="0.70", lw=0.5, zorder=1.5))
    ang = [np.pi/2 + 2*np.pi*j/n_masses for j in range(n_masses)]
    a.scatter([1.2*np.cos(t) for t in ang], [1.2*np.sin(t) for t in ang], s=7.0, c="0.12", edgecolors="0.12",
              linewidths=0.8, zorder=5)
    return a


glyph(0.785, 0.62, 0.195, 3)
ax.text(0.8825, 0.575, r"$N=3$", color=DARK, fontsize=FS, ha="center", va="center", transform=ax.transAxes)

problems = figcheck.check_and_save(fig, "figRN4_love", HERE)
