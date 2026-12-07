"""fig_transport_processes.py: draws Fig. fig:processes of the paper. Drawing only, nothing computed.

Purpose: cartoons of the two processes of the transport section that take a two-level system from A to B.
(a) an itinerant hole scatters from k to k' off a two-level system (a wall hole with two sites A, B), which goes from A to B.
(b) absorption and emission: the itinerant hole k is absorbed by the wall at the empty site B and the wall hole of A is
emitted as k'. Both panels show the configuration before the process (hole on A, B empty). The arrows show the process.
Faint lattice, dashed wall, grey discs for holes.

Inputs: none.
Outputs: ../output/fig_transport_processes.pdf and ../output/fig_transport_processes.png.
Usage, from the folder above src: python3 src/fig_transport_processes.py
Requires numpy, matplotlib.

Authors: see the paper.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

plt.rcParams.update({"font.size": 18, "mathtext.fontset": "cm"})
GREY, LATT, NAVY, RED = "#9a9a9a", "#dddddd", "#14285a", "#c0392b"
XB, XA, YW = 3.0, 5.0, 1.0          # wall sites B and A, row of the wall
TAIL, HEAD = (0.7, 4.55), (7.3, 4.55)  # where the itinerant hole comes from and goes to


def arrow(ax, p, q, color=NAVY, lw=2.0, rad=0.0, ms=18, z=5):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=ms, lw=lw, color=color,
                                 connectionstyle="arc3,rad=%g" % rad, shrinkA=0, shrinkB=0, zorder=z))


def hole(ax, x, y, filled=True, z=6):
    ax.add_patch(Circle((x, y), 0.32, facecolor=GREY if filled else "white", edgecolor="k", lw=1.0,
                        ls="-" if filled else (0, (2.5, 2)), zorder=z))


fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.05))
for ax, kind, title in zip(axes, ("scatter", "exchange"), ("(a) scattering", "(b) absorption and emission")):
    ax.set_aspect("equal"); ax.axis("off")
    for x in range(0, 9):
        ax.plot([x, x], [0, 5], color=LATT, lw=0.6, zorder=0)
    for y in range(0, 6):
        ax.plot([0, 8], [y, y], color=LATT, lw=0.6, zorder=0)
    ax.plot([-0.3, 8.3], [YW, YW], color="k", lw=1.3, ls="--", zorder=2)      # the wall
    for x in (0.0, 8.0):                                                        # neighbouring wall holes, fixed
        hole(ax, x, YW)
    hole(ax, XA, YW, filled=True); hole(ax, XB, YW, filled=False)              # the two-level system: hole on A, B empty
    ax.text(XA, YW - 0.82, r"$A$", ha="center", va="center")
    ax.text(XB, YW - 0.82, r"$B$", ha="center", va="center")
    hole(ax, *TAIL)                                                             # the itinerant hole, coming in
    if kind == "scatter":
        bend = (4.0, 2.75)
        ax.plot([TAIL[0] + 0.3, bend[0]], [TAIL[1] - 0.17, bend[1]], color=NAVY, lw=2.0, zorder=5,
                solid_capstyle="round")
        arrow(ax, bend, HEAD)
        t = np.linspace(0, 1, 200)                                              # Coulomb interaction with the system
        ax.plot(4.0 + 0.11 * np.sin(2 * np.pi * 4 * t), 2.6 - 1.05 * t, color=GREY, lw=1.4, zorder=3)
        arrow(ax, (XA - 0.3, YW + 0.28), (XB + 0.3, YW + 0.28), color=RED, lw=1.6, rad=0.45, ms=15)  # A -> B
        ax.text(2.55, 4.0, r"$\mathbf{k}$", ha="center", va="center", color=NAVY)
        ax.text(5.5, 4.0, r"$\mathbf{k}'$", ha="center", va="center", color=NAVY)
    else:
        arrow(ax, (TAIL[0] + 0.25, TAIL[1] - 0.22), (XB - 0.2, YW + 0.33))     # absorbed at B
        arrow(ax, (XA + 0.2, YW + 0.33), HEAD)                                  # emitted from A
        ax.text(2.6, 3.35, r"$\mathbf{k}$", ha="center", va="center", color=NAVY)
        ax.text(5.45, 3.35, r"$\mathbf{k}'$", ha="center", va="center", color=NAVY)
    ax.text(-0.3, 5.75, title, ha="left", va="center", fontsize=17)
    ax.set_xlim(-0.6, 8.6); ax.set_ylim(-0.35, 6.2)
fig.subplots_adjust(left=0.005, right=0.995, top=0.995, bottom=0.005, wspace=0.04)
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "output"); os.makedirs(OUT, exist_ok=True)
stem = os.path.join(OUT, "fig_transport_processes")
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=220)
print(stem + ".pdf")
