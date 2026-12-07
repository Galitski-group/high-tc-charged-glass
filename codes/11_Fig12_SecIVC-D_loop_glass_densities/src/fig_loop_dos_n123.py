"""fig_loop_dos_n123.py: draws Fig. 12 (label fig:loopdos) of the paper from the stored table.

Purpose: loop glass, Eq. (Eloop), with the pseudopotential, Eq. (phipp), 200 x 200 sites, 128 realizations of the
Sr positions: density against energy of the classical one-hole moves (circles) and of the two-level systems of
one, two and three holes at a hop of 1 meV (squares, triangles, diamonds), per eV per Cu. Pure plot.
Inputs: ../data/loop_dos_n123_20261206-002626.csv (columns: class = cl, 1, 2, 3; lower and upper edge of the
energy bin in K; count; density per eV per Cu; standard error over the realizations). The table was written by
loop_dos_n123_from_lists.py, which also drew the figure of the paper. The drawing lines below are those of that
program.
Outputs: ../output/fig_loop_dos_n123.pdf and ../output/fig_loop_dos_n123.png (the folder output is created).
Usage: python3 src/fig_loop_dos_n123.py     (from the folder above src, or from anywhere)
Needs numpy, matplotlib. Authors: see the paper."""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder above src
OUT = os.path.join(ROOT, "output")
os.makedirs(OUT, exist_ok=True)
rows = []
with open(os.path.join(ROOT, "data", "loop_dos_n123_20261206-002626.csv"), newline="") as f:
    for c in csv.DictReader(f):
        k = "cl" if c["class"] == "cl" else int(c["class"])
        rows.append([k, float(c["lower_K"]), float(c["upper_K"]), int(c["count"]), float(c["per_eV_per_Cu"]), float(c["se_per_eV_per_Cu"])])
sty = {"cl": ("#0B2A6B", "o", "classical one-hole moves"), 1: ("#D62728", "s", "quantum, 1 hole"),
       2: ("#E08A00", "^", "quantum, 2 holes"), 3: ("#1E8E5A", "D", "quantum, 3 holes")}
plt.rcParams.update({"font.size": 12})
fig, ax = plt.subplots(figsize=(4.6, 3.6), dpi=300)
for k in ("cl", 1, 2, 3):
    r = [x for x in rows if x[0] == k and x[3] > 0]
    col, m, lab = sty[k]
    ax.errorbar([np.sqrt(x[1] * x[2]) for x in r], [x[4] for x in r], yerr=[x[5] for x in r],
                color=col, marker=m, ms=6, lw=1.8, label=lab)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("energy (K)"); ax.set_ylabel("density (per eV per Cu)")
ax.set_ylim(0.005, 60); ax.set_xlim(0.09, 11)
ax.tick_params(direction="in", which="both", top=True, right=True)
ax.legend(fontsize=9, frameon=False, loc="upper left", ncol=1)
fig.tight_layout()
stem = os.path.join(OUT, "fig_loop_dos_n123")
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png")
print(stem)
