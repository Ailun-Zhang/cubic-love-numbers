"""Fig. 1 of the Reissner-Nordstrom Letter (single column): the two towers of static tidal modes.

Static tidal modes of extremal Reissner-Nordstrom on the (l, c) lattice: the Majumdar-Papapetrou tower c = l + 1 and
the second tower c = l - 1, which starts with the quadrupole at c = 1. At level n (order r^n) the channels l = n - 1
and l = n + 1 have c = n and are resonant. The level-three channels (l = 2, 4) cancel for all static tides; the
level-four channels (l = 3, 5) receive the products Q^2 D and Q^2 O of two quadrupoles (c = 1) with a mode of c = 2.
"""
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
RED, BLUE, GREY = P["vermillion"], P["blue"], "#8C8C8C"
FS = 7.4

W, H = pubstyle.WIDTH["aps1"], 2.04
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0.118, 0.172, 0.868, 0.808])
ax.set_xlim(-0.45, 5.6)
ax.set_ylim(0.45, 5.45)
ax.set_xticks(range(6))
ax.set_yticks(range(1, 6))
ax.set_xlabel(r"multipole $\ell$", labelpad=1.5)
ax.set_ylabel(r"near-horizon exponent $c$", labelpad=2)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.tick_params(top=False, right=False, which="both")

# levels 3 and 4: rows c = 3 and c = 4
ax.axhspan(2.82, 3.18, color=GREY, alpha=0.13, lw=0, zorder=0)
ax.axhspan(3.82, 4.18, color=RED, alpha=0.12, lw=0, zorder=0)

l1 = np.arange(0, 5)
ax.plot(l1, l1 + 1, color=BLUE, lw=1.0, zorder=1)
ax.plot(l1, l1 + 1, ls="none", marker="o", ms=3.8, mfc="white", mec=BLUE, mew=0.9, zorder=2)
l2 = np.arange(2, 6)  # the second tower starts with the quadrupole at c = 1
ax.plot(l2, l2 - 1, color="black", lw=1.0, zorder=1)
ax.plot(l2, l2 - 1, ls="none", marker="o", ms=3.8, mfc="white", mec="black", mew=0.9, zorder=2)
ax.text(-0.3, 5.0, r"$c=\ell+1$", color=BLUE, fontsize=FS, ha="left", va="center")
ax.text(-0.3, 4.6, "(Majumdar-Papapetrou)", color=BLUE, fontsize=FS - 0.6, ha="left", va="center")
ax.text(3.74, 2.33, r"$c=\ell-1$", color="black", fontsize=FS, ha="left", va="center")

# input modes
for (l, c, lab, col) in ((2, 1, r"$\mathcal{Q}$", "black"), (1, 2, r"$\mathcal{D}$", BLUE), (3, 2, r"$\mathcal{O}$", "black")):
    ax.plot([l], [c], marker="o", ms=4.8, mfc=col, mec=col, zorder=4)
    ax.text(l + 0.19, c - 0.07, lab, fontsize=FS + 0.8, color=col, ha="left", va="top")

# level-three channels: cancel for all static tides
for l in (2, 4):
    ax.plot([l], [3], marker="o", ms=7.8, mfc="none", mec=GREY, mew=1.0, zorder=3)
ax.text(5.55, 3.0, "level 3:\ncancels", fontsize=FS - 0.4, color="#606060", ha="right", va="center", linespacing=1.0)

# level-four channels: Q^2 D and Q^2 O resonate
for l in (3, 5):
    ax.plot([l], [4], marker="o", ms=7.8, mfc="none", mec=RED, mew=1.2, zorder=3)
ax.text(5.55, 4.6, r"level 4: $1+1+2$", fontsize=FS, color=RED, ha="right", va="center")

problems = figcheck.check_and_save(fig, "figRN1_towers", HERE)
