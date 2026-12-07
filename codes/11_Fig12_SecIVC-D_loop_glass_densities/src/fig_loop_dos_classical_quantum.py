"""fig_loop_dos_classical_quantum.py
Purpose: draws the densities of the loop glass under the definition of a two-level system given in the text of
Sec. IV D of the paper (one hole that hops with its spins). This plot is not a figure of the paper: Fig. 12 is
drawn by fig_loop_dos_n123.py. Loop glass, Eq. (Eloop): density of classical one-hole moves
(circles) and of quantum two-level systems at a hop of 1 meV (squares) against energy, for the pseudopotential,
Eq. (phipp) (filled symbols, solid lines) and for Thomas-Fermi, Eq. (phiscr) (open symbols, dashed lines), per eV
per Cu. Both glasses with the same wall term and the same cooling (21896 sweeps), 200 x 200 sites, x = 0.15,
kappa = 30, 128 realizations each, states after the one-hole quench. A quantum two-level system: the two lowest
levels of one hole that hops among its classical configurations with its spins. Pairs in which the charge of the
hole moves by more than 0.5 between the two states. Bins with fewer than 10 entries are not drawn. Pure plot.
Inputs: data/dos_LD1_classical_LB2_20261126-071619.json and data/dos_LD2a_quantum_LB2_20261126-071619.json
(stored histograms: bin edges and centres in K, density, standard error over the realizations, count, for the
sets LB2 = pseudopotential and LT2 = Thomas-Fermi).
Outputs: output/fig_loop_dos_classical_quantum.pdf and .png (the folder output is created).
Usage: python3 src/fig_loop_dos_classical_quantum.py
Authors: see the paper.
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
F = os.path.join(HERE, "..", "data") + os.sep
OUT = os.path.join(HERE, "..", "output")
os.makedirs(OUT, exist_ok=True)
cl = json.load(open(F + "dos_LD1_classical_LB2_20261126-071619.json"))
qu = json.load(open(F + "dos_LD2a_quantum_LB2_20261126-071619.json"))
assert cl["centres_K"] == qu["centres_K"]
x = np.array(cl["centres_K"])
def arr(v):
    return np.array([np.nan if u is None else float(u) for u in v])
NAVY, RED = "#0B2866", "tab:red"
plt.rcParams.update({"font.size": 9, "axes.linewidth": 1.0, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True, "mathtext.fontset": "dejavusans"})
fig, ax = plt.subplots(figsize=(3.4, 2.7))
def draw(d, col, mk, filled, style, label):
    y, e, c = (arr(d[k]) for k in ("density", "err_over_samples", "count"))
    m = (c >= 10) & (x >= 0.07) & (x <= 12)
    ax.errorbar(x[m], y[m], yerr=e[m], fmt=style, color=col, marker=mk, ms=3.6, lw=1.2, elinewidth=0.7,
                mfc=(col if filled else "white"), mew=0.9, label=label)
draw(cl["curves"]["LT2"], NAVY, "o", False, "--", "classical, Thomas-Fermi")
draw(cl["curves"]["LB2"], NAVY, "o", True, "-", "classical, pseudopotential")
draw(qu["curves"]["LT2"]["1"], RED, "s", False, "--", "quantum (hop 1 meV), Thomas-Fermi")
draw(qu["curves"]["LB2"]["1"], RED, "s", True, "-", "quantum (hop 1 meV), pseudopotential")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(0.07, 13); ax.set_ylim(0.07, 150)
ax.set_yticks([0.1, 1, 10, 100]); ax.set_yticklabels(["0.1", "1", "10", "100"])
ax.legend(loc="upper left", ncol=1, frameon=False, fontsize=7.2, handlelength=2.4, handletextpad=0.5, labelspacing=0.25,
          borderaxespad=0.3)
ax.set_xlabel("energy (K)")
ax.set_ylabel("density (per eV per Cu)")
fig.tight_layout(pad=0.3)
stem = os.path.join(OUT, "fig_loop_dos_classical_quantum")
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=400)
print(stem)
