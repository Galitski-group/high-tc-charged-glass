"""Fig. fig:walldimer of the paper, two panels written as two files, output/fig_walldimer_a and
output/fig_walldimer_b (.pdf and .png).
(a) One antiphase wall in the Ising Neel state of the t-Jz model, with the two one-hole configurations of the limit
    t << J: a static hole on a bulk site and a dimer on a frustrated bond of the wall; the back-and-forth motion of
    the hole and the spin across the bond is drawn as two semicircle arrows.
(b) The same wall with a one-column step: the wall shifts by one column between two rows; the step costs one more
    frustrated bond (J/2). The step hole sits on the corner site and moves along the wall carrying the step.
Drawings only. The frustrated bonds are computed from the spin pattern.
Inputs: none. Outputs: the four files named above.
Usage, from the folder that holds src/: python3 src/fig_walldimer.py

Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder that holds src/
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
# ---------------------------------------------------------------- panel (a)
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

NCOL, NROW = 8, 6
WALL = 4            # wall between columns WALL-1 and WALL
RED, BLUE, ORANGE, GREY = "#c0392b", "#2b6cb0", "#e67e22", "#b0b0b0"
hole_bulk = (1, 2)
dimer = ((WALL - 1, 4), (WALL, 4))
dimer_hole = dimer[0]   # snapshot: hole on the left site, spin on the right site


def spin(c, r):
    s = 1 if (c + r) % 2 == 0 else -1
    return s if c < WALL else -s


fig, ax = plt.subplots(figsize=(3.4, 2.9))
ax.set_aspect("equal")
ax.axis("off")
# bonds
for r in range(NROW):
    for c in range(NCOL):
        for (c2, r2) in ((c + 1, r), (c, r + 1)):
            if c2 >= NCOL or r2 >= NROW:
                continue
            touches_hole = hole_bulk in ((c, r), (c2, r2))
            if touches_hole:
                ax.plot([c, c2], [r, r2], color=GREY, lw=0.8, ls=(0, (2, 2)), zorder=1)
                continue
            frustrated = spin(c, r) == spin(c2, r2)
            ax.plot([c, c2], [r, r2], color=ORANGE if frustrated else GREY, lw=3.2 if frustrated else 0.9,
                    solid_capstyle="round", zorder=2 if frustrated else 1)
# wall line
ax.plot([WALL - 0.5, WALL - 0.5], [-0.6, NROW - 0.4], color="k", lw=1.0, ls="--", zorder=3)
# spins
for r in range(NROW):
    for c in range(NCOL):
        if (c, r) in (hole_bulk, dimer_hole):
            continue
        s = spin(c, r)
        ax.annotate("", xy=(c, r + 0.28 * s), xytext=(c, r - 0.28 * s),
                    arrowprops=dict(arrowstyle="-|>", color=RED if s > 0 else BLUE, lw=1.6, mutation_scale=9), zorder=4)
# bulk hole
ax.add_patch(Circle(hole_bulk, 0.26, facecolor="#9a9a9a", edgecolor="k", lw=0.9, zorder=5))
# dimer: one hole on the frustrated bond, hopping back and forth across it (curved two-headed arrow below the bond)
ax.add_patch(Circle(dimer_hole, 0.26, facecolor="#9a9a9a", edgecolor="k", lw=0.9, zorder=5))
x0, x1, yb = dimer[0][0] + 0.10, dimer[1][0] - 0.10, dimer[0][1]
ax.add_patch(FancyArrowPatch((x0, yb + 0.20), (x1, yb + 0.20), connectionstyle="arc3,rad=-0.5",
                             arrowstyle="-|>", mutation_scale=7, color="k", lw=1.0, zorder=6))
ax.add_patch(FancyArrowPatch((x1, yb - 0.20), (x0, yb - 0.20), connectionstyle="arc3,rad=-0.5",
                             arrowstyle="-|>", mutation_scale=7, color="k", lw=1.0, zorder=6))
# labels
ax.text(hole_bulk[0], hole_bulk[1] - 0.62, "static hole", ha="center", va="top", fontsize=8)
ax.text(WALL + 0.42, 4.0, "dimer", ha="left", va="center", fontsize=8,
        bbox=dict(facecolor="white", edgecolor="none", pad=0.5), zorder=6)
ax.text(WALL - 0.5, -0.95, "wall", ha="center", va="top", fontsize=8)
ax.set_xlim(-0.7, NCOL - 0.3)
ax.set_ylim(-1.3, NROW - 0.2)
fig.tight_layout(pad=0.1)
stem = OUT + "_a"
fig.savefig(stem + ".pdf")
fig.savefig(stem + ".png", dpi=300)
print(stem + ".pdf")

# ---------------------------------------------------------------- panel (b)
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

NCOL, NROW = 8, 6
WALL = 4            # wall between columns WALL-1 and WALL below the step, WALL and WALL+1 above
STEP = 3            # the step lies between rows STEP-1 and STEP
RED, BLUE, ORANGE, GREY = "#c0392b", "#2b6cb0", "#e67e22", "#b0b0b0"
step_hole = (WALL, STEP)   # corner site of the step


def spin(c, r):
    s = 1 if (c + r) % 2 == 0 else -1
    w = WALL if r < STEP else WALL + 1
    return s if c < w else -s


fig, ax = plt.subplots(figsize=(3.4, 2.9))
ax.set_aspect("equal")
ax.axis("off")
# bonds
for r in range(NROW):
    for c in range(NCOL):
        for (c2, r2) in ((c + 1, r), (c, r + 1)):
            if c2 >= NCOL or r2 >= NROW:
                continue
            frustrated = spin(c, r) == spin(c2, r2)
            ax.plot([c, c2], [r, r2], color=ORANGE if frustrated else GREY, lw=3.2 if frustrated else 0.9,
                    solid_capstyle="round", zorder=2 if frustrated else 1)
# wall line
ax.plot([WALL - 0.5, WALL - 0.5], [-0.6, STEP - 0.5], color="k", lw=1.0, ls="--", zorder=3)
ax.plot([WALL - 0.5, WALL + 0.5], [STEP - 0.5, STEP - 0.5], color="k", lw=1.0, ls="--", zorder=3)
ax.plot([WALL + 0.5, WALL + 0.5], [STEP - 0.5, NROW - 0.4], color="k", lw=1.0, ls="--", zorder=3)
# spins
for r in range(NROW):
    for c in range(NCOL):
        if (c, r) == step_hole:
            continue
        s = spin(c, r)
        ax.annotate("", xy=(c, r + 0.28 * s), xytext=(c, r - 0.28 * s),
                    arrowprops=dict(arrowstyle="-|>", color=RED if s > 0 else BLUE, lw=1.6, mutation_scale=9), zorder=4)
# step hole on the corner site; it moves along the wall (vertical two-headed arrow) carrying the step with it
ax.add_patch(Circle(step_hole, 0.26, facecolor="#9a9a9a", edgecolor="k", lw=0.9, zorder=5))
ax.add_patch(FancyArrowPatch((WALL + 1.5, STEP - 1.0), (WALL + 1.5, STEP + 1.0),
                             arrowstyle="<|-|>", mutation_scale=7, color="k", lw=1.0, zorder=6))
# labels
ax.text(WALL + 1.7, STEP, "step hole", ha="left", va="center", fontsize=8,
        bbox=dict(facecolor="white", edgecolor="none", pad=0.5), zorder=6)
ax.text(WALL - 0.5, -0.95, "wall", ha="center", va="top", fontsize=8)
ax.text(WALL + 0.5, NROW - 0.3, "step", ha="center", va="bottom", fontsize=8)
ax.set_xlim(-0.7, NCOL - 0.3)
ax.set_ylim(-1.3, NROW - 0.2)
fig.tight_layout(pad=0.1)
stem = OUT + "_b"
fig.savefig(stem + ".pdf")
fig.savefig(stem + ".png", dpi=300)
print(stem + ".pdf")
