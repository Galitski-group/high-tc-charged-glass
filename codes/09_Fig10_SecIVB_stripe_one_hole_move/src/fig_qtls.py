"""fig_qtls.py: draws Fig. fig:qtls of the paper from the stored data of one realization.

Purpose: one hole moved along its straight wall between two classical minima A and B, with the lattice around it.
The sites are labelled by the hop index: 0 = A, one site per hop toward B, negative beyond A, larger than the
distance from A to B beyond B. The same index is the horizontal axis of the energy plot.
Top: the wall of the moved hole and the two neighbouring walls in the annealed state (holes, Sr ions), the hole in
A (filled red) and its site in B (open red).
Bottom, on the same horizontal axis: classical energy V_i of that hole on every site of its wall between its two
neighbouring holes (grey bands), all other holes fixed, counted from A.
Straight walls four lattice constants apart, L = 120, x = 0.15, kappa = 30; one realization of the Sr positions.

Inputs: ../data/straight_wall_example_move.npz (occupation of the walls, plaquettes of the Sr ions, the sites of
the moved hole and its energy on each of them).
Outputs: ../output/fig_qtls.pdf and ../output/fig_qtls.png.
Usage, from the folder above src: python3 src/fig_qtls.py
Requires numpy, matplotlib.

Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder above src
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
Z = np.load(os.path.join(DATA, "straight_wall_example_move.npz"))
L, Nw, sp, w, yA, yB = (int(Z[k]) for k in ("L", "number_of_walls", "wall_spacing", "wall", "site_A", "site_B"))
yl, yr = int(Z["left_neighbour"]), int(Z["right_neighbour"])          # the neighbouring holes on the same wall
occ = Z["occupation"]                                                  # occ[wall, site] = 1 for a hole (annealed state)
site, V = Z["sites"], Z["energy_K"]                                    # sites between the neighbours and the energy of the hole there, K above A
eB = float(V[np.flatnonzero(site == yB)[0]]); RED, ORANGE = "#c0392b", "#d98200"
print("wall %d (column x = %d): hole of site %d, B at site %d, neighbouring holes at %d and %d" % (w, w * sp, yA, yB, yl, yr))
print("sites", site.tolist()); print("V_i (K)", np.round(V, 1).tolist()); print("V_B = %.2f K, highest point between A and B %.1f K" % (eB, V[min(yA, yB) - site[0]:max(yA, yB) - site[0] + 1].max()))
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in"})
FW, LM, RM, BM, VGAP, BH, YR = 3.4, 0.52, 0.05, 0.40, 0.09, 1.50, 11.2
CW = FW - LM - RM; XR = float(max(yr - yl + 4.4, 22.4)); TH = CW * YR / XR; FH = BM + BH + VGAP + TH + 0.05
xc = (yl + yr) / 2.0; x0, x1 = xc - XR / 2, xc + XR / 2
fig = plt.figure(figsize=(FW, FH))
ax = fig.add_axes([LM / FW, (BM + BH + VGAP) / FH, CW / FW, TH / FH]); bx = fig.add_axes([LM / FW, BM / FH, CW / FW, BH / FH])
xs = np.arange(int(np.ceil(x0)), int(np.floor(x1)) + 1); px, py = Z["sr_x"], Z["sr_y"]      # plaquettes of the Sr ions
for dxw in range(-5, 6):
    if dxw % sp: ax.plot(xs, np.full(xs.size, dxw), ".", color="0.86", ms=1.8, zorder=0)
for dw in (-1, 0, 1):
    ww = (w + dw) % Nw
    ax.plot([x0, x1], [dw * sp] * 2, "-", color="0.9", lw=3.5, zorder=0, solid_capstyle="butt")
    ax.plot(xs, np.full(xs.size, dw * sp), "o", mfc="w", mec="0.6", mew=0.5, ms=3.4, zorder=1)
    oc = occ[ww, xs % L].astype(bool); ax.plot(xs[oc], np.full(oc.sum(), dw * sp), "o", color="k", ms=6.0, zorder=3)
sx = ((px - w * sp + L // 2) % L) - L // 2 + 0.5; sy = ((py - int(xc) + L // 2) % L) - L // 2 + int(xc) + 0.5
m = (np.abs(sx) < 5.6) & (sy > x0) & (sy < x1); ax.plot(sy[m], sx[m], "x", color=ORANGE, ms=4.6, mew=1.2, zorder=2)
ax.plot([yA], [0], "o", color=RED, ms=7.0, zorder=5); ax.plot([yB], [0], "o", mfc="w", mec=RED, mew=1.5, ms=7.0, zorder=5)
top = 2.0; ax.plot([yA, yA, yB], [0.6, top, top], "-", color=RED, lw=1.2, zorder=4)
ax.annotate("", (yB, 0.55), (yB, top), arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.2, mutation_scale=8), zorder=4)
kw = dict(color=RED, fontsize=9, ha="center", va="center", zorder=6, bbox=dict(fc="w", ec="none", pad=0.1))
ax.text(yA, top + 0.95, "A", **kw); ax.text(yB, top + 0.95, "B", **kw)
ax.set_xlim(x0, x1); ax.set_ylim(-YR / 2, YR / 2); tk = [t for t in xs if t % 4 == 0]
sg = 1 if yB > yA else -1
for t in site:
    ax.text(t, -1.3, ("%d" % (sg * (t - yA))).replace("-", "\u2212"), ha="center", va="center", fontsize=6.3, color=RED if t in (yA, yB) else "0.15", zorder=6, bbox=dict(fc="w", ec="none", pad=0.15))
ax.set_xticks(tk); ax.set_xticklabels([]); ax.set_yticks([-sp, 0, sp]); ax.set_yticklabels([str(((w + dw) % Nw) * sp) for dw in (-1, 0, 1)])
ax.tick_params(labelsize=8, length=2.5); ax.set_ylabel("column $x$")
for yn in (yl, yr): bx.axvspan(yn - 0.5, yn + 0.5, color="0.8", zorder=0)
bx.plot(site, V, "o-", color="k", ms=3.8, lw=1.1, zorder=2); bx.plot([yA, yB], [0.0, eB], "o", color=RED, ms=7.0, zorder=3); bx.axhline(0.0, color="0.7", lw=0.6, zorder=0)
span = V.max() - min(V.min(), 0.0); bx.set_ylim(min(V.min(), 0.0) - 0.19 * span, V.max() + 0.07 * span)
bx.annotate("A", (yA, 0.0), xytext=(0, -12), textcoords="offset points", ha="center", fontsize=9, color=RED)
bx.annotate("B", (yB, eB), xytext=(0, -12), textcoords="offset points", ha="center", fontsize=9, color=RED)
tk = [t for t in site if (t - yA) % 2 == 0]; ax.set_xticks(tk)
bx.set_xlim(x0, x1); bx.set_xticks(tk); bx.set_xticklabels([("%d" % (sg * (t - yA))).replace("-", "\u2212") for t in tk]); bx.set_xlabel("hop index", labelpad=1.5); bx.set_ylabel("energy above A (K)")
for extn in ("pdf", "png"):
    out = OUT + "." + extn; fig.savefig(out, dpi=300); print(out)
