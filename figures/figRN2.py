"""Fig. 2 of the Reissner-Nordstrom Letter (single column): the cubic response from Schwarzschild to extremality.

A black hole of mass M and charge Q in the static tide of three equal neutral masses on a triangle (quadrupole
G2 P2(cos th), octupole G3 sin^3 th cos 3 phi, no growing moment of the electric potential). At third order the lapse N
and the electric potential Phi acquire the decaying harmonics
    delta N, delta Phi  contains  G2^2 G3 k^(l+4) {calN_l, calP_l}(M, Q) h_l(n) / rho^(l+1),   k = sqrt(M^2 - Q^2),
with the exact polynomials calN_l, calP_l of love_charge.json (written by love_charge_data.py). The figure shows
k^(l+4) calN_l and k^(l+4) calP_l at fixed M, each divided by its Schwarzschild value calN_l(M, 0) M^(l+4), for l = 3
and l = 5. A tide with a common axis, such as that of a single companion, gives zero.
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
BLUE, RED, GREY, DARK = P["blue"], P["vermillion"], "#8C8C8C", "#1F1F1F"
FS = 7.4

data = json.loads((HERE / "love_charge.json").read_text(encoding="utf-8"))
q = np.linspace(0.0, 1.0, 1201)


def curves(l):
    n40, n22, n04 = (float(Fr(s)) for s in data[f"l{l}"]["N"])
    p31, p13 = (float(Fr(s)) for s in data[f"l{l}"]["P"])
    kpow = (1.0 - q*q)**((l + 4)/2)
    return kpow*(n40 + n22*q**2 + n04*q**4)/n40, kpow*q*(p31 + p13*q**2)/n40


n3, p3 = curves(3)
n5, p5 = curves(5)

W, H = pubstyle.WIDTH["aps1"], 2.42
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0.132, 0.168, 0.845, 0.807])
ax.set_xlim(0.0, 1.0)
ax.set_ylim(-0.085, 1.12)
ax.set_xlabel(r"charge $Q/M$", labelpad=1.5)
ax.set_ylabel("induced moment (normalized)", labelpad=3)
ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1"])
ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_yticklabels(["0", "0.25", "0.5", "0.75", "1"])
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.tick_params(top=False, right=False, which="both")

# a tide with a common axis: no cubic response at any charge
ax.axhline(0.0, color=GREY, lw=0.9, zorder=1)

ax.plot(q, n3, color=BLUE, lw=1.35, zorder=4)
ax.plot(q, n5, color=RED, lw=1.35, zorder=4)
ax.plot(q, p3, color=BLUE, lw=1.15, ls=(0, (4.2, 1.8)), zorder=3)
ax.plot(q, p5, color=RED, lw=1.15, ls=(0, (4.2, 1.8)), zorder=3)

# direct labels
ax.text(0.345, 0.775, r"octupole, $\ell=3$", color=BLUE, fontsize=FS, ha="left", va="center")
ax.text(0.035, 0.585, r"$2^5$-pole, $\ell=5$", color=RED, fontsize=FS, ha="left", va="center")
ax.plot([0.565, 0.665], [0.585, 0.585], color=DARK, lw=1.2)
ax.text(0.685, 0.585, r"lapse $\delta N$", color=DARK, fontsize=FS, ha="left", va="center")
ax.plot([0.565, 0.665], [0.495, 0.495], color=DARK, lw=1.1, ls=(0, (4.2, 1.8)))
ax.text(0.685, 0.495, r"potential $\delta\Phi$", color=DARK, fontsize=FS, ha="left", va="center")

# the two ends
ax.plot([0.0], [1.0], marker="o", ms=4.0, mfc="white", mec=DARK, mew=0.9, zorder=6, clip_on=False)
ax.text(0.03, 1.065, "Schwarzschild", color=DARK, fontsize=FS, ha="left", va="center")
ax.plot([1.0], [0.0], marker="o", ms=4.0, mfc=DARK, mec=DARK, zorder=6, clip_on=False)
ax.annotate("extremal: the logarithm\nis on the horizon", xy=(0.992, 0.012), xytext=(0.985, 0.30), fontsize=FS, color=DARK,
            ha="right", va="center", linespacing=1.05,
            arrowprops=dict(arrowstyle="-|>", lw=0.6, color=DARK, shrinkA=1.5, shrinkB=2.5, mutation_scale=6))


def icon(x0, y0, size, angles, radius=0.78):
    """A black hole (disk) with companion masses (dots) seen from above; position and size in axes fractions."""
    a = ax.inset_axes([x0, y0, size, size*(0.845*W)/(0.807*H)])
    a.set_aspect("equal")
    a.set_xlim(-1.05, 1.05)
    a.set_ylim(-1.05, 1.05)
    a.axis("off")
    a.add_patch(plt.Circle((0, 0), 0.34, fc="black", ec="black", lw=0, zorder=2))
    for ang in angles:
        a.plot([radius*np.cos(ang)], [radius*np.sin(ang)], marker="o", ms=2.6, mfc="0.25", mec="0.25", zorder=3)
    return a


icon(0.845, 0.72, 0.135, [np.pi/2 + 2*np.pi*j/3 for j in range(3)])        # three masses on a triangle: the curves
ax.text(0.835, 0.905, "three\nmasses", color=DARK, fontsize=FS, ha="right", va="center", transform=ax.transAxes, linespacing=1.0)
icon(0.512, 0.041, 0.105, [0.0])                                            # one companion: the zero line
ax.text(0.095, 0.118, "one companion: no response", color="#606060", fontsize=FS, ha="left", va="center", transform=ax.transAxes)

problems = figcheck.check_and_save(fig, "figRN2_love", HERE)
