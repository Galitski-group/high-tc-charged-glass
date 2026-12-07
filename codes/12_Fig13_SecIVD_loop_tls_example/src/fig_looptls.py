"""fig_looptls.py: draws Fig. fig:looptls of the paper from the stored data of one move.

Purpose: one two-level system of the loop glass with Thomas-Fermi screening (200 x 200 sites, x = 0.15), one column.
(a) the patch of the lattice with the hole on A, its site B, a thin arrow and the hop index of the sites of the
path (colours of the cooling figure, no spin arrows). (b) the classical energy of the hole along hops -2 to 4, in K
above A.

Inputs: ../data/loops_thomas_fermi_long_cooling_example_move.json (the patch of the lattice, the Sr ions near it,
and the sites of the path with their hop index and energy).
Outputs: ../output/fig_looptls.pdf and ../output/fig_looptls.png.
Usage, from the folder above src: python3 src/fig_looptls.py
Requires numpy, matplotlib and the Arial font (without it Matplotlib uses its default font and the lettering changes).

Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder above src
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import sys, json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch
rec, out = os.path.join(DATA, "loops_thomas_fermi_long_cooling_example_move.json"), OUT
plt.rcParams.update({"font.family": "Arial", "font.size": 8.5, "axes.linewidth": 0.7, "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7})
w = json.load(open(rec)); r = w["region"]; xs, ys = r["x"], r["y"]; g = np.array(r["A"])
C0, C1, HOLE, RED, NUM = "#F6F8FB", "#B8D6F2", "#0B2866", "#C0392B", "#8E1B10"
st = [s for s in sorted(w["steps"], key=lambda s: s["index"]) if -2 <= s["index"] <= 4]
A, B = np.array(w["A"], float), np.array(w["B"], float)
x0, x1 = min(s["x"] for s in st) - 1, max(s["x"] for s in st) + 1; y0, y1 = min(s["y"] for s in st) - 1, max(s["y"] for s in st) + 1
fig = plt.figure(figsize=(3.4, 1.78))
ax = fig.add_axes([0.012, 0.03, 0.43, 0.43 * 3.4 / 1.78 * (y1 - y0 + 1) / (x1 - x0 + 1)]); bx = fig.add_axes([0.60, 0.215, 0.385, 0.745])
for y in range(y0, y1 + 1):
    for x in range(x0, x1 + 1):
        c = int(g[ys.index(y), xs.index(x)])
        ax.add_patch(Rectangle((x - 0.5, y - 0.5), 1, 1, fc=(C1 if c == 1 else C0) if c <= 1 else "white", ec="#C9D3DE", lw=0.3, zorder=0))
        if c >= 2: ax.add_patch(Circle((x, y), 0.31, fc=RED if c == 3 else HOLE, ec="none", zorder=4))
for sx, sy, sg in r["Sr_ions_x_y_sign"]:
    if x0 - 0.5 < sx < x1 + 0.5 and y0 - 0.5 < sy < y1 + 0.5: ax.plot([sx], [sy], marker="x", color="#8E44AD", ms=3.2, mew=0.8, zorder=5)
d = (B - A) / np.hypot(*(B - A))
ax.add_patch(Circle(tuple(B), 0.40, fc="none", ec=RED, lw=1.2, zorder=6))
ax.add_patch(FancyArrowPatch(tuple(A + 0.40 * d), tuple(B - 0.48 * d), arrowstyle="-|>", mutation_scale=6, color=RED, lw=0.8, zorder=7))
ax.text(A[0] + 0.58, A[1] + 0.62, "A", color=RED, fontsize=9, fontweight="bold", ha="center", va="center", zorder=8)
ax.text(B[0] - 0.60, B[1] - 0.62, "B", color=RED, fontsize=9, fontweight="bold", ha="center", va="center", zorder=8)
for s in st:
    if s["index"] not in (0, w["hops"]):
        ax.text(s["x"], s["y"] - 0.03, ("−%d" % -s["index"]) if s["index"] < 0 else "%d" % s["index"], color=NUM, fontsize=8, ha="center", va="center", zorder=9)
ax.set_xlim(x0 - 0.5, x1 + 0.5); ax.set_ylim(y0 - 0.5, y1 + 0.5); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
for s_ in ax.spines.values(): s_.set_color("#5A6570"); s_.set_linewidth(0.6)
idx = [s["index"] for s in sorted(w["steps"], key=lambda s: s["index"])]; E = [s["E_K"] for s in sorted(w["steps"], key=lambda s: s["index"])]
bx.axhline(0, color="#5A6570", lw=0.6)
bx.plot(idx, E, "-o", color="black", lw=1.2, ms=3.0)
bx.plot([0, w["hops"]], [0, E[idx.index(w["hops"])]], "o", color=RED, ms=6, zorder=5)
bx.text(0, -17, "A", color=RED, fontsize=9, fontweight="bold", ha="center", va="top"); bx.text(w["hops"], -17, "B", color=RED, fontsize=9, fontweight="bold", ha="center", va="top")
bx.set_xlim(-2.6, 4.4); bx.set_ylim(-58, 262); bx.set_xticks(range(-2, 5)); bx.set_xticklabels(["−2", "", "0", "", "2", "", "4"]); bx.set_yticks([0, 100, 200])
bx.set_xlabel("hop index", labelpad=1.5); bx.set_ylabel("energy above A (K)", labelpad=2)
bx.spines["top"].set_visible(False); bx.spines["right"].set_visible(False)
fig.text(0.012, 0.975, "(a)", fontsize=8.5, va="top", ha="left"); fig.text(0.468, 0.975, "(b)", fontsize=8.5, va="top", ha="left")
for ext in ("pdf", "png"): fig.savefig(out + "." + ext, dpi=500); print("wrote", out + "." + ext)
print("patch x %d..%d y %d..%d; sites:" % (x0, x1, y0, y1), [(s["index"], s["x"], s["y"], round(s["E_K"], 1)) for s in st])
