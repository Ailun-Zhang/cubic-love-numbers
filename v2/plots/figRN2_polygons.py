"""Polygons in the Reissner-Nordstrom Letter (full width): N equal masses on a regular polygon, from one companion to
the uniform ring.

One mass and two opposite masses are collinear with the hole: the tide has a common axis (dashed) and the extremal
horizon is analytic. For a nonzero horizon quadrupole and an excited slow mode of degree N >= 3, the first logarithm is r^(N+1) log r.
Its coefficient in F_{mu nu}F^{mu nu} at unit
amplitudes is
    G_N = -4(N+2) [alpha_N + alpha_{N+2} ((2N+3) cos^2 th - 1)] sin^N th cos(N phi),
    alpha_N = -18 N(N-1)(N-2)(N+3) / [(N+1)^2 (2N+1)(2N+3)^2],
    alpha_{N+2} = -6 N(N-2)(N+3)(2N^2+8N+15) / [(N+1)^2 (2N+3)^2 (2N+5)],
exact for N = 3..7 (../../regular_polygons/; both vanish at N = 2); N = 3 is the triangle example. The
uniform ring, the limit of large N at fixed total mass, is axisymmetric and has no logarithm. Each map shows the
northern hemisphere of the horizon from above in the polar equal-area projection rho = sin(th/2)/sin(pi/4) (the
southern hemisphere is its mirror image), normalized to its maximum; dark curves are the zeros, dots the directions
of the masses, and the thin grey circle is the circle on which the masses sit. The number of masses runs along the
axis below the tiles.
"""
import itertools
from fractions import Fraction as Fr
from math import pi
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

HERE = Path(__file__).resolve().parent
import pubstyle
import figcheck

pubstyle.apply(8.0)
FS = 7.6
DARK, MUTED = "0.12", "#5A5A5A"


def alphas(N):
    aN = Fr(-18 * N * (N - 1) * (N - 2) * (N + 3), (N + 1) ** 2 * (2 * N + 1) * (2 * N + 3) ** 2)
    aN2 = Fr(-6 * N * (N - 2) * (N + 3) * (2 * N * N + 8 * N + 15), (N + 1) ** 2 * (2 * N + 3) ** 2 * (2 * N + 5))
    return aN, aN2


EXACT = {3: (Fr(-1, 14), Fr(-19, 44)), 4: (Fr(-336, 3025), Fr(-26544, 39325)), 5: (Fr(-240, 1859), Fr(-140, 169)),
         6: (Fr(-432, 3185), Fr(-3888, 4165)), 7: (Fr(-315, 2312), Fr(-88725, 87856))}
assert all(alphas(N) == v for N, v in EXACT.items())     # closed forms = exact solver values
assert alphas(2) == (0, 0)                               # two opposite masses: no logarithm at this order


def G(N, th, ph):
    a, b = (float(x) for x in alphas(N))
    return -4 * (N + 2) * (a + b * ((2 * N + 3) * np.cos(th) ** 2 - 1)) * np.sin(th) ** N * np.cos(N * ph)


th = np.linspace(0, pi / 2, 181)
ph = np.linspace(-pi, pi, 721) + 0.123        # the seam of the grid is kept away from the zero curves
TH, PH = np.meshgrid(th, ph, indexing="ij")
RHO = np.sin(TH / 2) / np.sin(pi / 4)          # polar equal-area projection, equator at rho = 1
Xg, Yg = RHO * np.cos(PH), RHO * np.sin(PH)
RM, LIM = 1.2, 1.46                            # radius of the mass dots, half-width of each tile
YLIM = LIM                                     # half-height of each tile
PHI0 = pi / 2                                  # the first mass is drawn at the top

# ---- layout in inches ------------------------------------------------------------------------------------------
W = pubstyle.WIDTH["aps2"]
CASES = [1, 2, 3, 4, 5, 6, "gap", "ring"]
GAP = 0.40                                     # width of the slot with the dots, in units of a tile
MARGIN = 0.03
TILE = (W - 2 * MARGIN) / (7 + GAP)
BOTTOM = 0.28                                  # strip below the tiles: the N axis and its labels
TOP = 0.19                                     # strip above the tiles: the result
TILE_H = TILE * YLIM / LIM                     # height of a tile
H = BOTTOM + TILE_H + TOP
fig = plt.figure(figsize=(W, H))


def fx(x_in):
    return x_in / W


def fy(y_in):
    return y_in / H


centers, x = {}, MARGIN
for case in CASES:
    w = GAP * TILE if case == "gap" else TILE
    centers[case] = x + w / 2
    x += w
YC = BOTTOM + TILE_H / 2

for case in CASES:
    xc = centers[case]
    if case == "gap":
        fig.text(fx(xc), fy(YC), r"$\cdots$", fontsize=12, ha="center", va="center", color=DARK)
        continue
    t = fig.add_axes([fx(xc - TILE / 2), fy(BOTTOM), fx(TILE), fy(TILE_H)])
    t.set_aspect("equal")
    t.set_xlim(-LIM, LIM)
    t.set_ylim(-YLIM, YLIM)
    t.axis("off")
    if case == "ring":
        t.add_patch(plt.Circle((0, 0), 1.0, fc="white", ec="black", lw=0.6, zorder=2))
        t.add_patch(plt.Circle((0, 0), RM, fc="none", ec="0.35", lw=1.6, zorder=3))
        # the common axis is perpendicular to the plane of the ring
        t.add_patch(plt.Circle((0, 0), 0.085, fc="none", ec=MUTED, lw=0.6, zorder=4))
        t.add_patch(plt.Circle((0, 0), 0.018, fc=MUTED, ec=MUTED, lw=0.3, zorder=4))
        result, analytic = "analytic", True
    else:
        N = case
        phis = [PHI0 + 2 * pi * j / N for j in range(N)]
        # the circle on which the masses sit: it ties each dot to its own tile, and the ring is its limit
        t.add_patch(plt.Circle((0, 0), RM, fc="none", ec="0.70", lw=0.5, zorder=1.5))
        if N <= 2:
            t.add_patch(plt.Circle((0, 0), 1.0, fc="white", ec="black", lw=0.6, zorder=2))
            # the common axis: the line through the hole and the masses
            t.add_line(Line2D([0, 0], [-1.33, 1.33], color=MUTED, lw=0.6, ls=(0, (3.2, 2.2)), zorder=3))
            result, analytic = "analytic", True
        else:
            Z = G(N, TH, PH - PHI0)
            Z = Z / np.max(np.abs(Z))
            t.pcolormesh(Xg, Yg, Z, cmap="RdBu_r", vmin=-1, vmax=1, shading="gouraud", rasterized=True, zorder=1)
            t.contour(Xg, Yg, Z, levels=[0.0], colors="0.25", linewidths=0.4, zorder=2)
            # Equal-width white plus and minus strokes distinguish the two signs in grayscale.
            # Choose the strongest interior lobe and its immediate neighbor.
            radial=G(N,th,0.)
            ii=np.argmax(radial)
            radius=float(np.sqrt(2)*np.sin(th[ii]/2))
            assert G(N,th[ii],0.)>0 and G(N,th[ii],pi/N)<0 and 0.4<radius<.85
            for j in (0,1):
                theta0=PHI0+j*pi/N
                xmark,ymark=radius*np.cos(theta0),radius*np.sin(theta0)
                def stroke(dx,dy):
                    t.plot([xmark-dx,xmark+dx],[ymark-dy,ymark+dy],
                           color="white",lw=.90,solid_capstyle="round",zorder=3.8)
                stroke(.076,0)
                if not j:stroke(0,.076)
            t.add_patch(plt.Circle((0, 0), 1.0, fc="none", ec="black", lw=0.6, zorder=3))
            result, analytic = rf"$r^{{{N + 1}}}\,\log r$", False
        t.scatter([RM * np.cos(p) for p in phis], [RM * np.sin(p) for p in phis], s=9.0, c=DARK, edgecolors=DARK,
                  linewidths=1.0, zorder=5)
    fig.text(fx(xc), fy(BOTTOM + TILE_H + 0.105), result, fontsize=FS, ha="center", va="center",
             color=MUTED if analytic else "black")

# the axis of N below the tiles
ya = BOTTOM - 0.045
x_start, x_six, x_ring = centers[1] - 0.30 * TILE, centers[6] + 0.36 * TILE, centers["ring"] - 0.36 * TILE
x_end = centers["ring"] + 0.47 * TILE
kw = dict(color=DARK, lw=0.6, transform=fig.transFigure)
fig.add_artist(Line2D([fx(x_start), fx(x_six)], [fy(ya), fy(ya)], **kw))
fig.add_artist(Line2D([fx(x_six), fx(x_ring)], [fy(ya), fy(ya)], ls=(0, (0.8, 2.4)), **kw))       # omitted values
fig.add_artist(FancyArrowPatch((fx(x_ring), fy(ya)), (fx(x_end), fy(ya)), arrowstyle="-|>", mutation_scale=6.0,
                               lw=0.6, color=DARK, shrinkA=0, shrinkB=0, transform=fig.transFigure))
for case in CASES:
    if case == "gap":
        continue
    xc = centers[case]
    fig.add_artist(Line2D([fx(xc), fx(xc)], [fy(ya - 0.032), fy(ya)], **kw))
    lab = (r"ring, $N\to\infty$" if case == "ring" else rf"$N={case}$" if case == 1 else rf"${case}$")
    fig.text(fx(xc), fy(ya - 0.128), lab, fontsize=FS, ha="center", va="center", color=DARK)


def check_and_save_tiles(fig, name, outdir):
    """figcheck's text checks on the whole figure (the tiles are maps without plotted lines, so there is no data-fill check)."""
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
    fig.savefig(outdir / f"{name}.pdf", dpi=600)
    fig.savefig(outdir / f"{name}_300dpi.png", dpi=300)
    fig.savefig(outdir / f"{name}_600dpi.png", dpi=600)
    rep = [f"figure {name}: size {fig.get_size_inches()} in", f"{len(boxes)} text items checked"]
    rep += problems or ["no automatic problems found"]
    (outdir / f"{name}_check.txt").write_text("\n".join(rep), encoding="utf-8")
    print("\n".join(rep))


check_and_save_tiles(fig, "figRN2_polygons", HERE)
