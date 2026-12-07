"""fig_loop_anneal_pseudopotential.py
Purpose: draws Fig. fig:loopannealpp of the paper. One cooling run of the loop model, Eq. (Eloop), with the
pseudopotential, Eq. (phipp): a window of 95 x 95 sites of a 200 x 200 sample at x = 0.15, at T_MC = 1500, 750,
250, 100, 20 K of the cooling and after the final quench (realization 1 of the set LB2, cooled from 0.30 eV in
21896 sweeps). White and light blue: the two Neel patterns. Dark: localized holes. Pure drawing of stored states.
Inputs: data/s0001.snap_<T>K.state for T = 1500, 750, 250, 100, 20 and data/s0001.dq.state, text files written
by the cooling program and the quench program of the loop glass (format: README.md of this folder).
Outputs: output/fig_loop_anneal_pseudopotential.pdf and .png (the folder output is created).
Usage: python3 src/fig_loop_anneal_pseudopotential.py
Authors: see the paper.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
PRE = os.path.join(HERE, "..", "data", "s0001")
OUT = os.path.join(HERE, "..", "output")
os.makedirs(OUT, exist_ok=True)

def read_state(path):
    with open(path) as f:
        head = f.readline().split()
        Ls, nsr, sweeps = int(head[0]), int(head[1]), int(head[2])
        for _ in range(nsr):
            f.readline()
        rows = [f.readline().strip() for _ in range(Ls)]
    assert len(rows) == Ls and all(len(r) == Ls for r in rows), path
    return np.array([[int(ch) for ch in r] for r in rows], dtype=np.int8), sweeps

TEMPS = [1500, 750, 250, 100, 20]
states = [read_state("%s.snap_%dK.state" % (PRE, t))[0] for t in TEMPS]
final, sweeps = read_state(PRE + ".dq.state")
assert sweeps == 21896 and final.shape == (200, 200) and int((final == 2).sum()) == 3000
states.append(final)
labels = [r"$T_{\rm MC}=%d$ K" % t for t in TEMPS] + ["annealed"]
win = np.arange(50, 145)
cmap = ListedColormap([(246 / 255, 248 / 255, 251 / 255), (176 / 255, 208 / 255, 240 / 255), (11 / 255, 40 / 255, 102 / 255)])

plt.rcParams.update({"font.size": 8, "mathtext.fontset": "dejavusans"})
fig, axs = plt.subplots(2, 3, figsize=(3.4, 2.52))
for ax, st, lab in zip(axs.ravel(), states, labels):
    ax.imshow(st[np.ix_(win, win)][::-1], cmap=cmap, vmin=0, vmax=2, interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.5); s.set_color("0.4")
    ax.set_title(lab, fontsize=8, pad=2.5)
fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.01, wspace=0.05, hspace=0.16)
stem = os.path.join(OUT, "fig_loop_anneal_pseudopotential")
fig.savefig(stem + ".pdf", dpi=600)
fig.savefig(stem + ".png", dpi=500)
print(stem, "holes in window:", [int((s[np.ix_(win, win)] == 2).sum()) for s in states])
