"""Fig. 1 of the Reissner-Nordstrom Letter (full width).

(a) Static tidal modes of extremal Reissner-Nordstrom on the (l, c) lattice: the Majumdar-Papapetrou tower c = l + 1 and
    the second tower c = l - 1. At level n (order r^n) the channels l = n - 1 and l = n + 1 have c = n. The level-3
    channels (l = 2, 4) cancel for all static tides; the level-4 channels (l = 3, 5) receive Q^2 D and Q^2 O.
(b) Coefficient of r^4 log r in F_{mu nu}F^{mu nu} on the horizon sphere (Mollweide projection) for the tide
    Q = P2(n3), O = sin(theta)^3 cos(3 phi), D = 0 (the equilateral triangle, Eq. (4)).
"""
from math import pi
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
import pubstyle
from figcheck import check_and_save

pubstyle.apply(8.0)
P = pubstyle.PALETTE
RED, BLUE, GREY = P["vermillion"], P["blue"], "#8C8C8C"
FS = 7.3

W, H = pubstyle.WIDTH["aps2"], 2.45
fig = plt.figure(figsize=(W, H))

# ---------------- (a) the two towers and the resonant channels ----------------
ax = fig.add_axes([0.062, 0.165, 0.335, 0.78])
ax.set_xlim(-0.45, 5.55)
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
ax.plot(l1, l1 + 1, ls="none", marker="o", ms=3.6, mfc="white", mec=BLUE, mew=0.9, zorder=2)
l2 = np.arange(2, 6)  # the second tower starts with the quadrupole at c = 1
ax.plot(l2, l2 - 1, color="black", lw=1.0, zorder=1)
ax.plot(l2, l2 - 1, ls="none", marker="o", ms=3.6, mfc="white", mec="black", mew=0.9, zorder=2)
ax.text(-0.3, 5.0, r"$c=\ell+1$", color=BLUE, fontsize=FS, ha="left", va="center")
ax.text(-0.3, 4.58, "(Majumdar-Papapetrou)", color=BLUE, fontsize=FS - 0.6, ha="left", va="center")
ax.text(4.55, 1.62, r"$c=\ell-1$", color="black", fontsize=FS, ha="left", va="center")

# input modes
for (l, c, lab, col) in ((2, 1, r"$\mathcal{Q}$", "black"), (1, 2, r"$\mathcal{D}$", BLUE), (3, 2, r"$\mathcal{O}$", "black")):
    ax.plot([l], [c], marker="o", ms=4.6, mfc=col, mec=col, zorder=4)
    ax.text(l + 0.2, c - 0.08, lab, fontsize=FS + 0.8, color=col, ha="left", va="top")

# level-3 channels: cancel for all static tides
for l in (2, 4):
    ax.plot([l], [3], marker="o", ms=7.5, mfc="none", mec=GREY, mew=1.0, zorder=3)
ax.text(5.5, 3.0, "level 3:\ncancels", fontsize=FS - 0.4, color="#606060", ha="right", va="center", linespacing=1.0)

# level-4 channels: Q^2 D and Q^2 O resonate
for l in (3, 5):
    ax.plot([l], [4], marker="o", ms=7.5, mfc="none", mec=RED, mew=1.2, zorder=3)
ax.text(5.5, 4.62, r"level 4: $1+1+2$", fontsize=FS, color=RED, ha="right", va="center")
pubstyle.panel_label(ax, "a", x=-0.15, y=1.0)

# ---------------- (b) the logarithm on the horizon sphere ----------------
d = np.load(HERE / "level4_map.npz")
lat, lon, coef = d["lat"], d["lon"], d["coefF2_tri"]
axm = fig.add_axes([0.445, 0.08, 0.455, 0.84], projection="mollweide")
vmax = 12.0
pc = axm.pcolormesh(lon, lat, coef, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto", rasterized=True)
axm.contour(lon, lat, coef, levels=[0.0], colors="0.25", linewidths=0.5)
axm.set_xticks(np.radians([-120, -60, 0, 60, 120]))
axm.set_yticks(np.radians([-60, -30, 0, 30, 60]))
axm.set_xticklabels([])
axm.set_yticklabels([])
axm.grid(True, color="0.55", lw=0.3, alpha=0.6)
# directions of the three masses (equilateral triangle in the equatorial plane)
for phi0 in (0.0, 2 * pi / 3, -2 * pi / 3):
    axm.plot([phi0], [0.0], marker="o", ms=5.0, mfc="white", mec="black", mew=0.9, zorder=5)
pubstyle.panel_label(axm, "b", x=-0.03, y=1.0)

cax = fig.add_axes([0.925, 0.2, 0.012, 0.6])
cb = fig.colorbar(pc, cax=cax, ticks=[-10, -5, 0, 5, 10])
cb.ax.tick_params(labelsize=FS, length=2, width=0.5)
cb.outline.set_linewidth(0.5)
cb.set_label(r"$[F_{\mu\nu}F^{\mu\nu}]_{r^4\log r}$", fontsize=FS + 0.5, labelpad=2)

def check_and_save_mixed(fig, name, outdir):
    """figcheck's text checks on the whole figure; its data-fill check only on Cartesian axes (not Mollweide)."""
    import itertools
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    Wp, Hp = fig.canvas.get_width_height()
    boxes = [(t, t.get_window_extent(r)) for t in figcheck._text_artists(fig)]
    problems = [f"outside canvas: '{t.get_text()[:40]}'" for t, b in boxes
                if b.x0 < -1 or b.y0 < -1 or b.x1 > Wp + 1 or b.y1 > Hp + 1]
    for (t1, b1), (t2, b2) in itertools.combinations(boxes, 2):
        if b1.overlaps(b2) and min(b1.x1, b2.x1) - max(b1.x0, b2.x0) > 1 and min(b1.y1, b2.y1) - max(b1.y0, b2.y0) > 1:
            problems.append(f"overlap: '{t1.get_text()[:30]}' <-> '{t2.get_text()[:30]}'")
    fill = {}
    for i, a in enumerate(fig.axes):
        if not hasattr(a, "transLimits") or not a.get_lines():
            continue
        pts = np.concatenate([np.c_[np.asarray(l.get_xdata(), float), np.asarray(l.get_ydata(), float)] for l in a.get_lines()])
        p = (a.transScale + a.transLimits).transform(pts[np.isfinite(pts).all(axis=1)])
        fx, fy = float(np.ptp(np.clip(p[:, 0], 0, 1))), float(np.ptp(np.clip(p[:, 1], 0, 1)))
        fill[f"axes{i}"] = (round(fx, 3), round(fy, 3))
        if fx < 0.6 or fy < 0.6:
            problems.append(f"axes{i}: data span only {fx:.2f} x {fy:.2f}")
    fig.savefig(outdir / f"{name}.pdf", dpi=600)
    fig.savefig(outdir / f"{name}_300dpi.png", dpi=300)
    fig.savefig(outdir / f"{name}_600dpi.png", dpi=600)
    rep = [f"figure {name}: size {fig.get_size_inches()} in", f"data fill per Cartesian axes: {fill}"]
    rep += problems or ["no automatic problems found"]
    (outdir / f"{name}_check.txt").write_text("\n".join(rep), encoding="utf-8")
    print("\n".join(rep))


import figcheck
check_and_save_mixed(fig, "figRN1_tides", HERE)
