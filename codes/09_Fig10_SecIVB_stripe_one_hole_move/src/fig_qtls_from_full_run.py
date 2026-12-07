"""fig_qtls_from_full_run.py: the script that drew Fig. fig:qtls of the paper, from the full output of the annealing run.

Purpose: one hole moved along its wall between two minima, with the lattice around it. The sites are labelled by
the hop index: 0 = A, one site per hop toward B, negative beyond A, larger than the A-B distance beyond B. The
same index is the horizontal axis of the energy plot.
Default: arrangement 632, wall 22 (column x = 88), hole of site 18, second minimum at site 30, neighbouring holes
at sites 15 and 33.
Top: the wall of the moved hole and the two neighbouring walls in the annealed state (holes, Sr ions), the hole in
A (filled red) and its site in B (open red).
Bottom, on the same horizontal axis: classical energy V_i of that hole on every site of its wall between its two
neighbouring holes (grey bands), all other holes fixed, counted from A (function cage_eps of tls_cage.py).

Inputs: the npz file written by wallsea_v2.py in mode walls with 7000 arrangements (32 MB, not in this folder,
see the README). The modules wallsea_v2.py and tls_cage.py beside this script.
Outputs: ../output/fig_onehole_move_hopindex_arr<arrangement>_w<wall>_<siteA>to<siteB>.pdf and .png. The script
stops if the output file exists.
Usage, from the folder above src: python3 src/fig_qtls_from_full_run.py <npz of wallsea_v2.py> [arrangement wall rowA rowB]
Requires numpy, scipy, numba, matplotlib.

Authors: see the paper.
"""
import os, sys, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); OUTDIR = os.path.join(os.path.dirname(HERE), "output"); os.makedirs(OUTDIR, exist_ok=True)
sys.path.insert(0, HERE)
import wallsea_v2 as ws
import tls_cage as tc
NPZ = sys.argv[1]; arr, w, yA, yB = [int(a) for a in sys.argv[2:6]] if len(sys.argv) > 5 else (632, 22, 18, 30)
KEL = 11604.5; RED, ORANGE = "#c0392b", "#d98200"
Z = np.load(NPZ)
P = json.loads(str(Z["params"])); L, Nw, sp = P["L"], P["Nw"], P["sp"]
qs, Khh, KS = ws.build_tables(L, P["a"], P["kappa"], P["NF"], P["z"])
KW = np.ascontiguousarray(Khh[(np.arange(Nw) * P["sp"]) % L, :])
tc.G.update(P=P, states=Z["states_packed"][:arr + 1], sr=Z["sr_index"][:arr + 1], FKW=np.fft.fft2(KW), FKSc=np.conj(np.fft.fft2(KS)), KW0=np.ascontiguousarray(KW[0, :]))
occ, Vh, VS = tc.landscape(arr); rows = np.flatnonzero(occ[w]); k = int(np.flatnonzero(rows == yA)[0])
dm = int((yA - rows[k - 1]) % L); dp = int((rows[(k + 1) % rows.size] - yA) % L); yl, yr = yA - dm, yA + dp
V = tc.cage_eps(Vh - VS, tc.G["KW0"], L, w, yA, dm, dp) * KEL; site = yA + np.arange(-(dm - 1), dp); eB = float(V[np.flatnonzero(site == yB)[0]])
print("arrangement %d, wall %d (column x = %d): hole of site %d, B at site %d, neighbouring holes at %d and %d" % (arr, w, w * sp, yA, yB, yl, yr))
print("sites", site.tolist()); print("V_i (K)", np.round(V, 1).tolist()); print("V_B = %.2f K, highest point between A and B %.1f K" % (eB, V[min(yA, yB) - site[0]:max(yA, yB) - site[0] + 1].max()))
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in"})
FW, LM, RM, BM, VGAP, BH, YR = 3.4, 0.52, 0.05, 0.40, 0.09, 1.50, 11.2
CW = FW - LM - RM; XR = float(max(yr - yl + 4.4, 22.4)); TH = CW * YR / XR; FH = BM + BH + VGAP + TH + 0.05
xc = (yl + yr) / 2.0; x0, x1 = xc - XR / 2, xc + XR / 2
fig = plt.figure(figsize=(FW, FH))
ax = fig.add_axes([LM / FW, (BM + BH + VGAP) / FH, CW / FW, TH / FH]); bx = fig.add_axes([LM / FW, BM / FH, CW / FW, BH / FH])
xs = np.arange(int(np.ceil(x0)), int(np.floor(x1)) + 1); v = Z["sr_index"][arr].astype(np.int64); px, py = v // L, v % L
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
    out = os.path.join(OUTDIR, "fig_onehole_move_hopindex_arr%d_w%d_%dto%d.%s" % (arr, w, yA, yB, extn)); assert not os.path.exists(out); fig.savefig(out, dpi=300); print(out)
