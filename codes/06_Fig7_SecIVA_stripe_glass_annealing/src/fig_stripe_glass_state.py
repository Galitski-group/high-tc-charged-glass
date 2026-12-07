"""fig_stripe_glass_state.py: Fig. (label fig:wallstate) of the paper.

Purpose   Part of one annealed configuration of the stripe glass, Eq. (Ecl), cooled with the pseudopotential,
          Eq. (phipp): eight of the 50 walls, 100 sites along each; L = 200, x = 0.15, kappa = 30, one realization of
          the Sr positions (seed 1 of the set WB1).
          Lines: walls; discs: holes; crosses: Sr ions (above and below the plane drawn alike); dots: other Cu sites.
Inputs    data/stripes_pseudopotential_rc3.65_state_sample1.npz: L, occ[wall, site] (1 = hole) and sr[ion] =
          (plaquette x, plaquette y, sign of the height above the plane). These are the arrays L, occ, sr of the
          sample file s0001.npz written by sw_cool.py.
Outputs   output/fig_stripe_glass_state.pdf and .png (the folder is created).
Usage     python3 src/fig_stripe_glass_state.py        (from the folder 06_Fig7_SecIVA_stripe_glass_annealing, or from anywhere)
Needs     numpy, matplotlib.
Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder 06_Fig7_SecIVA_stripe_glass_annealing
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = np.load(os.path.join(DATA, "stripes_pseudopotential_rc3.65_state_sample1.npz"))
L, occ, sr = int(d["L"]), np.asarray(d["occ"]), np.asarray(d["sr"])
assert L == 200 and occ.shape == (50, 200) and int(occ.sum()) == 4200 and len(sr) == 6000
NW, NY, W0, Y0 = 8, 100, 0, 0

fig, ax = plt.subplots(figsize=(3.4, 3.4 * (4 * NW) / NY + 0.02))
# other Cu sites
xs, ys = [], []
for xr in range(-2, 4 * NW - 2):
    if xr % 4:
        xs += list(range(NY)); ys += [xr] * NY
ax.plot(xs, ys, ".", color="0.86", ms=0.9, mew=0, zorder=1)
for k in range(NW):
    ax.plot([-0.5, NY - 0.5], [4 * k, 4 * k], "-", color="#EDBE7E", lw=0.5, zorder=2)
# Sr ions over the plaquette centres
sx, sy = [], []
for px, py, sg in sr:
    xr = (int(px) + 0.5 - 4 * W0 + 2) % L - 2
    yr = (int(py) + 0.5 - Y0) % L
    if -2 <= xr < 4 * NW - 2 and 0 <= yr < NY - 0.5:
        sx.append(yr); sy.append(xr)
ax.plot(sx, sy, "x", color="#D46A58", ms=1.35, mew=0.3, zorder=3)
hx, hy = [], []
for k in range(NW):
    for yr in range(NY):
        if occ[(W0 + k) % 50, (Y0 + yr) % L]:
            hx.append(yr); hy.append(4 * k)
ax.plot(hx, hy, "o", color="#0B1F4B", ms=2.0, mew=0, zorder=4)
ax.set_xlim(-0.8, NY - 0.2)
ax.set_ylim(4 * NW - 2 + 0.3, -2 - 0.3)
ax.set_aspect("equal")
ax.axis("off")
fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
stem = OUT
fig.savefig(stem + ".pdf")
fig.savefig(stem + ".png", dpi=500)
print(stem, "holes shown", len(hx), "Sr shown", len(sx), "holes per wall in window", [int(occ[k, :NY].sum()) for k in range(NW)])
