"""Fig. fig:dopedaf of the paper: schematic of a doped CuO2 plane near the critical wall filling. Faint square
lattice, light red and blue Ising spins, antiphase walls (dashed) with one-column steps, 5 holes on each 16-site wall
(0.31 per wall site), 12 itinerant holes between the walls. Wall holes carry two small semicircle arrows (the hole
and the spin across the wall bond exchange places). Drawing only. The positions of the holes are drawn with the
random seed 12.
Inputs: none. Outputs: output/fig_dopedaf.pdf, output/fig_dopedaf.png.
Usage, from the folder that holds src/: python3 src/fig_dopedaf.py

Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder that holds src/
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import os, random
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch

random.seed(12)
NCOL, NROW = 30, 16
RED, BLUE, GREY = "#c0392b", "#2b6cb0", "#9a9a9a"
# walls: list of column positions c[y] per wall (wall lies between columns c-1 and c), with kinks
walls = []
for x0, kinks in ((5, {4: 1, 11: -1}), (12, {6: -1, 9: -1, 13: 1}), (19, {3: 1, 12: -1}), (26, {7: 1, 10: 1})):
    c = []; x = x0
    for y in range(NROW):
        x += kinks.get(y, 0)
        c.append(x)
    walls.append(c)
def spin(x, y):
    s = 1 if (x + y) % 2 == 0 else -1
    for c in walls:
        if x >= c[y]:
            s = -s
    return s
# holes: on walls (right column of the wall, about 0.3 per site) and itinerant (between walls)
holes = set()
for c in walls:
    rows = random.sample(range(NROW), 5)
    for y in rows:
        holes.add((c[y] - random.choice([0, 1]), y))
wall_cols = {(c[y], y) for c in walls for y in range(NROW)} | {(c[y] - 1, y) for c in walls for y in range(NROW)}
# itinerant holes: scattered in the domains between the walls, at least two columns from any wall and from
# each other, never on the edge columns
itin = []
while len(itin) < 12:
    x, y = random.randrange(2, NCOL - 2), random.randrange(1, NROW - 1)
    if any((x + dx, y) in wall_cols for dx in (-2, -1, 0, 1, 2)):
        continue
    if any(abs(x - a) + abs(y - b) < 3 for (a, b) in itin):
        continue
    itin.append((x, y))
holes.update(itin); n_it = len(itin)

fig, ax = plt.subplots(figsize=(7.0, 3.9))
ax.set_aspect("equal"); ax.axis("off")
for x in range(NCOL):
    ax.plot([x, x], [0, NROW - 1], color="#dddddd", lw=0.5, zorder=0)
for y in range(NROW):
    ax.plot([0, NCOL - 1], [y, y], color="#dddddd", lw=0.5, zorder=0)
for y in range(NROW):
    for x in range(NCOL):
        if (x, y) in holes:
            ax.add_patch(Circle((x, y), 0.3, facecolor=GREY, edgecolor="k", lw=0.6, zorder=4))
            continue
        s = spin(x, y)
        ax.add_patch(FancyArrowPatch((x, y - 0.26 * s), (x, y + 0.26 * s), arrowstyle="-|>", mutation_scale=5,
                                     lw=0.9, color=RED if s > 0 else BLUE, alpha=0.55, zorder=2))
# wall holes are dimers: the hole and the spin across the wall bond exchange places (two small semicircle arrows)
for c in walls:
    for y in range(NROW):
        for x in (c[y] - 1, c[y]):
            if (x, y) in holes:
                xp = c[y] if x == c[y] - 1 else c[y] - 1
                x0, x1 = (x, xp) if x < xp else (xp, x)
                ax.add_patch(FancyArrowPatch((x0 + 0.1, y + 0.2), (x1 - 0.1, y + 0.2), connectionstyle="arc3,rad=-0.5",
                                             arrowstyle="-|>", mutation_scale=4, color="k", lw=0.7, zorder=5))
                ax.add_patch(FancyArrowPatch((x1 - 0.1, y - 0.2), (x0 + 0.1, y - 0.2), connectionstyle="arc3,rad=-0.5",
                                             arrowstyle="-|>", mutation_scale=4, color="k", lw=0.7, zorder=5))
for c in walls:
    px, py = [], []
    for y in range(NROW):
        px += [c[y] - 0.5, c[y] - 0.5]; py += [y - 0.5, y + 0.5]
    ax.plot(px, py, color="k", lw=1.0, ls="--", zorder=3)
ax.set_xlim(-0.8, NCOL - 0.2); ax.set_ylim(-0.8, NROW - 0.2)
fig.tight_layout(pad=0.1)
stem = OUT
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=220)
print(stem + ".pdf", "wall holes", sum(1 for h in holes if h in wall_cols), "itinerant", n_it)
