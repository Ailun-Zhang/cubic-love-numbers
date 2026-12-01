"""Fig. 1 of the Reissner-Nordstrom Letter (full width).

(a) Static tidal modes of extremal Reissner-Nordstrom on the (l, c) lattice: the Majumdar-Papapetrou tower c = l + 1 and
    the second tower c = l - 1. At level n (order r^n) the channels l = n - 1 and l = n + 1 have c = n. The level-3
    channels (l = 2, 4) cancel for all static tides; the level-4 channels (l = 3, 5) receive Q^2 D and Q^2 O.
(b) First logarithm for N equal masses at the vertices of a regular polygon in the equatorial plane, N = 3..6, between
    the two cases with a common axis, a single companion and the uniform ring, for which the horizon stays analytic. Coefficient of r^(N+1) log r in F_{mu nu}F^{mu nu} at unit amplitudes,
        G_N = -4(N+2) [alpha_N + alpha_{N+2} ((2N+3) cos^2 th - 1)] sin^N th cos(N phi),
    alpha_N = -18 N(N-1)(N-2)(N+3) / [(N+1)^2 (2N+1)(2N+3)^2],
    alpha_{N+2} = -6 N(N-2)(N+3)(2N^2+8N+15) / [(N+1)^2 (2N+3)^2 (2N+5)],
    exact for these N (../regular_polygons/); N = 3 is Eq. (2) of the Letter. Northern hemisphere seen
    from above in the polar equal-area projection rho = sin(th/2)/sin(pi/4) (the southern hemisphere is its mirror
    image), each map normalized to its maximum, dark curves the zeros, dots the directions of the masses.
"""
from fractions import Fraction as Fr
from math import pi
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
import pubstyle

pubstyle.apply(8.0)
P = pubstyle.PALETTE
RED, BLUE, GREY = P["vermillion"], P["blue"], "#8C8C8C"
FS = 7.3

W, H = pubstyle.WIDTH["aps2"], 2.05
fig = plt.figure(figsize=(W, H))

# ---------------- (a) the two towers and the resonant channels ----------------
ax = fig.add_axes([0.062, 0.197, 0.335, 0.74])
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


# ---------------- (b) regular polygons: the first logarithm on the horizon ----------------
def alphas(N):
    aN = Fr(-18 * N * (N - 1) * (N - 2) * (N + 3), (N + 1) ** 2 * (2 * N + 1) * (2 * N + 3) ** 2)
    aN2 = Fr(-6 * N * (N - 2) * (N + 3) * (2 * N * N + 8 * N + 15), (N + 1) ** 2 * (2 * N + 3) ** 2 * (2 * N + 5))
    return aN, aN2


EXACT = {3: (Fr(-1, 14), Fr(-19, 44)), 4: (Fr(-336, 3025), Fr(-26544, 39325)), 5: (Fr(-240, 1859), Fr(-140, 169)),
         6: (Fr(-432, 3185), Fr(-3888, 4165)), 7: (Fr(-315, 2312), Fr(-88725, 87856))}
assert all(alphas(N) == v for N, v in EXACT.items())     # closed forms = exact solver values


def G(N, th, ph):
    a, b = (float(x) for x in alphas(N))
    return -4 * (N + 2) * (a + b * ((2 * N + 3) * np.cos(th) ** 2 - 1)) * np.sin(th) ** N * np.cos(N * ph)


th = np.linspace(0, pi / 2, 181)
ph = np.linspace(-pi, pi, 721)
TH, PH = np.meshgrid(th, ph, indexing="ij")
RHO = np.sin(TH / 2) / np.sin(pi / 4)          # polar equal-area projection, equator at rho = 1
Xg, Yg = RHO * np.cos(PH), RHO * np.sin(PH)
RM, LIM = 1.2, 1.3                             # radius of the mass dots, half-width of each map

x0, x1, y0, y1 = 0.44, 0.995, 0.015, 0.985
ncol, nrow = 3, 2
cw, ch = (x1 - x0) / ncol, (y1 - y0) / nrow
LABH = 0.105                                   # label strip at the top of each tile (figure fraction)
for k, N in enumerate(["one", 3, 4, 5, 6, "ring"]):
    r, c = divmod(k, ncol)
    top = y1 - r * ch
    t = fig.add_axes([x0 + c * cw, top - ch, cw, ch - LABH])
    t.set_aspect("equal")
    t.set_xlim(-LIM, LIM)
    t.set_ylim(-LIM, LIM)
    t.axis("off")
    if N == "one":
        t.add_patch(plt.Circle((0, 0), 1.0, fc="white", ec="black", lw=0.6, zorder=2))
        t.scatter([RM], [0.0], s=9.0, c="0.12", edgecolors="0.12", linewidths=1.0, zorder=4)   # a marker, not a data line
        lab = "one companion: analytic"
    elif N == "ring":
        t.add_patch(plt.Circle((0, 0), 1.0, fc="white", ec="black", lw=0.6, zorder=2))
        t.add_patch(plt.Circle((0, 0), RM, fc="none", ec="0.35", lw=1.6, zorder=3))
        lab = "uniform ring: analytic"
    else:
        Z = G(N, TH, PH)
        Z = Z / np.max(np.abs(Z))
        t.pcolormesh(Xg, Yg, Z, cmap="RdBu_r", vmin=-1, vmax=1, shading="gouraud", rasterized=True, zorder=1)
        t.contour(Xg, Yg, Z, levels=[0.0], colors="0.25", linewidths=0.4, zorder=2)
        t.add_patch(plt.Circle((0, 0), 1.0, fc="none", ec="black", lw=0.6, zorder=3))
        for j in range(N):
            phi = 2 * pi * j / N
            t.plot([RM * np.cos(phi)], [RM * np.sin(phi)], marker="o", ms=3.0, mfc="0.12", mec="0.12", zorder=4)
        lab = rf"$N={N}$:  $r^{{{N+1}}}\,\log r$"
    fig.text(x0 + (c + 0.5) * cw, top - 0.01, lab, fontsize=FS, ha="center", va="top")
fig.text(0.418, 0.985, "(b)", fontsize=9, fontweight="bold", ha="left", va="top")


def check_and_save_mixed(fig, name, outdir):
    """figcheck's text checks on the whole figure; its data-fill check only on axes with plotted lines."""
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
    rep = [f"figure {name}: size {fig.get_size_inches()} in", f"data fill per axes with lines: {fill}"]
    rep += problems or ["no automatic problems found"]
    (outdir / f"{name}_check.txt").write_text("\n".join(rep), encoding="utf-8")
    print("\n".join(rep))


import figcheck
check_and_save_mixed(fig, "figRN1_tides", HERE)
