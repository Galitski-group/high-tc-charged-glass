"""Fig. fig:breathing of the paper (file fig_breathing_lattice_20261006-114000), drawn from the stored snapshot: frozen snapshot of a breathing square lattice, with an inset showing one distorted bond
(equilibrium sites R_i, R_j in grey, displaced ions in red, displacement arrows u_i, u_j, bond direction e_ij).
Main panel: 10 x 10 square lattice, one thermal snapshot of the harmonic lattice (nearest-neighbour springs K,
next-nearest K/4); each nearest-neighbour bond is drawn with width and colour set by t_ij/t = exp(-delta l_ij/xi);
the diagonal t' bonds are dashed in one plaquette. Cartoon amplitude: rms bond stretch about 5 percent, a/xi = 7,
so the rms of delta t/t is about 40 percent.
Inputs:  data/breathing_lattice_snapshot.npz (positions, displacements and bonds of the snapshot; arrays L,
         equilibrium_positions, positions, displacements, bond_i, bond_j, bond_inside, rms_bond_stretch).
Outputs: output/fig_breathing_lattice_from_data.pdf and .png
The same figure is drawn by fig_breathing_lattice.py, which generates the snapshot from the random seed.
Usage:   python3 src/fig_breathing_lattice_from_data.py      (from the folder of this package item)
Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder of this package item
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import sys, os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import cm, colors
from matplotlib.patches import Rectangle, ConnectionPatch
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})
L = 10; target = 0.05; a_over_xi = 7.0; seed = 3
S = np.load(os.path.join(DATA, "breathing_lattice_snapshot.npz"))      # one thermal snapshot of the harmonic lattice
pos, u = S["positions"], S["displacements"]; rms = float(S["rms_bond_stretch"])
bi, bj, inside = S["bond_i"], S["bond_j"], S["bond_inside"]                # nearest-neighbour bonds; inside = not across the boundary
dl = np.linalg.norm(pos[bj] - pos[bi], axis=1) - 1.0
tt = np.exp(-a_over_xi * dl)
norm = colors.Normalize(vmin=0.5, vmax=1.5); cmap = cm.coolwarm_r
P0 = S["equilibrium_positions"]
def site_at(x, y):
    return int(np.argmin(np.hypot(P0[:, 0] - x, P0[:, 1] - y)))

fig = plt.figure(figsize=(5.6, 3.6))
ax = fig.add_axes([0.0, 0.0, 0.62, 1.0])
# ---- main panel
for k in np.where(inside)[0]:
    i, j = bi[k], bj[k]
    ax.plot([pos[i, 0], pos[j, 0]], [pos[i, 1], pos[j, 1]], color=cmap(norm(tt[k])), lw=0.5 + 2.2 * tt[k], solid_capstyle="round", zorder=1)
c = (3, 3); s00, s10, s01, s11 = site_at(c[0], c[1]), site_at(c[0] + 1, c[1]), site_at(c[0], c[1] + 1), site_at(c[0] + 1, c[1] + 1)
for (p, q) in [(s00, s11), (s10, s01)]:
    ax.plot([pos[p, 0], pos[q, 0]], [pos[p, 1], pos[q, 1]], color="k", lw=0.8, ls=(0, (2.5, 1.8)), zorder=1)
ax.annotate(r"$t'$", xy=(pos[s00, 0] + 0.62, pos[s00, 1] + 0.18), fontsize=9, ha="left", va="bottom",
            bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.85))
ax.scatter(P0[:, 0], P0[:, 1], s=7, c="lightgrey", zorder=2)
ax.scatter(pos[:, 0], pos[:, 1], s=16, c="#c0392b", zorder=3, edgecolors="none")
ax.set_aspect("equal"); ax.set_axis_off()
ax.set_xlim(-0.6, L - 0.4); ax.set_ylim(-1.9, L - 0.4)
sm = cm.ScalarMappable(norm=norm, cmap=cmap); sm.set_array([])
cax = fig.add_axes([0.04, 0.085, 0.54, 0.03])
cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
cb.set_label(r"$t_{ij}/t$", fontsize=9, labelpad=1); cb.ax.tick_params(labelsize=8)

# ---- highlighted bond in the lattice: the most stretched horizontal bond in the right half, rows 4 to 7
cand = [k for k in np.where(inside)[0] if abs(P0[bj[k], 1] - P0[bi[k], 1]) < 1e-6 and P0[bi[k], 0] >= 5 and 4 <= P0[bi[k], 1] <= 7]
kb = max(cand, key=lambda k: dl[k]); i0, j0 = bi[kb], bj[kb]
if P0[j0, 0] < P0[i0, 0]: i0, j0 = j0, i0   # R_j to the right of R_i
x0, y0 = min(P0[i0, 0], P0[j0, 0]) - 0.32, P0[i0, 1] - 0.32
box = Rectangle((x0, y0), 1.64, 0.64, fill=False, ec="dimgrey", lw=0.7, zorder=5); ax.add_patch(box)

# ---- inset to the side: the same bond enlarged, no formulas
bx = fig.add_axes([0.63, 0.28, 0.37, 0.44])
Ri = P0[i0] - P0[i0]; Rj = P0[j0] - P0[i0]            # equilibrium, in units of a, origin at R_i
ui = u[i0]; uj = u[j0]
amp = 2.2                                              # arrows and offsets exaggerated for visibility
ri, rj = Ri + amp * ui, Rj + amp * uj
bx.set_aspect("equal"); bx.set_axis_off(); bx.set_xlim(-0.5, 1.5); bx.set_ylim(-0.6, 0.6)
for art in []: pass
bx.plot([Ri[0], Rj[0]], [Ri[1], Rj[1]], color="lightgrey", lw=1.3, zorder=1)
bx.scatter([Ri[0], Rj[0]], [Ri[1], Rj[1]], s=80, c="lightgrey", zorder=2, edgecolors="none")
col = cmap(norm(np.exp(-a_over_xi * (np.linalg.norm(rj - ri) - 1))))
bx.plot([ri[0], rj[0]], [ri[1], rj[1]], color=col, lw=2.6, zorder=2, solid_capstyle="round")
bx.scatter([ri[0], rj[0]], [ri[1], rj[1]], s=110, c="#c0392b", zorder=3, edgecolors="none", clip_on=False)
for R, rr in [(Ri, ri), (Rj, rj)]:
    bx.annotate("", xy=rr, xytext=R, arrowprops=dict(arrowstyle="-|>", color="k", lw=0.9, shrinkA=0, shrinkB=4), zorder=4)
def put(txt, p, dx, dy, **kw):
    bx.text(p[0] + dx, p[1] + dy, txt, fontsize=9.5, **kw)
put(r"$\mathbf{u}_i$", 0.5 * (Ri + ri), -0.10, 0.07, ha="right", va="bottom")
put(r"$\mathbf{u}_j$", 0.5 * (Rj + rj), 0.10, 0.07, ha="left", va="bottom")
put(r"$\mathbf{R}_i$", Ri, 0.0, -0.13, ha="center", va="top", color="dimgrey")
put(r"$\mathbf{R}_j$", Rj, 0.0, -0.13, ha="center", va="top", color="dimgrey")
bx.annotate("", xy=(0.64, -0.36), xytext=(0.36, -0.36), arrowprops=dict(arrowstyle="-|>", color="dimgrey", lw=0.9))
bx.text(0.50, -0.41, r"$\hat{\mathbf{e}}_{ij}$", fontsize=9.5, ha="center", va="top", color="dimgrey")
# connector from the box to the inset
cp = ConnectionPatch(xyA=(x0 + 1.64, y0 + 0.32), coordsA=ax.transData, xyB=(-0.42, 0.0), coordsB=bx.transData,
                     color="dimgrey", lw=0.7, zorder=0)
fig.add_artist(cp)

out = OUT
fig.savefig(out + ".pdf", bbox_inches="tight", pad_inches=0.02); fig.savefig(out + ".png", dpi=250, bbox_inches="tight", pad_inches=0.02)
print(f"rms bond stretch {rms:.4f}, rms delta t/t {np.std(tt[inside]):.3f}; highlighted bond stretch {dl[kb]:+.3f} a; saved {out}.pdf/.png")
