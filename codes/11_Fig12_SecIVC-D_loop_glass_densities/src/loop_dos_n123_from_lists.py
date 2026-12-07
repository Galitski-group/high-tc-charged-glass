"""loop_dos_n123_from_lists.py: the program that counted the data of Fig. 12 (label fig:loopdos) of the paper
from the lists of the loop-glass census and drew the figure.

Loop glass, pseudopotential (set LB2, states after three rounds of the further quench):
density against energy of the classical one-hole moves and of the two-level systems of one, two and three
holes at hop t_w = 1 meV. No simulation: reads the lists of the census of the loop glass (run of 2026-11-26),
stored as archives in data/census_lists of this folder (README.md): the pass folders LB2, LB2q1, LB2q2, LB2q3 with the files
s<seed>.p<strip>.mm.m1 (classical one-hole moves) and .mm.q1, .mm.q2, .mm.q3 (two-level systems of one, two,
three holes). For each realization the pass folder with the highest number that holds its files is used.
A system of n holes: every hole moves more than 0.5 of a charge
between the two lowest states (last n columns of .q1, .q2, .q3). Window 0.1 K <= E < 10 K.
Not applied: the removal of groups with a listed move of negative energy (about 1 percent after three rounds).
Outputs, in the current folder: loop_dos_n123_<stamp>.csv, fig_loop_dos_n123_<stamp>.pdf and .png.
Usage: python3 loop_dos_n123_from_lists.py <stamp> <folder that holds LB2, LB2q1, LB2q2, LB2q3>
Needs numpy, matplotlib. Authors: see the paper."""
import sys, os, glob, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
stamp = sys.argv[1]
F = sys.argv[2]                      # folder that holds the pass folders LB2, LB2q1, LB2q2, LB2q3
K = 8.617333e-5                      # eV per kelvin
NS, NCU, TW = 128, 200 * 200, 0.001
edges = np.geomspace(0.1, 10.0, 9)   # 8 bins, 4 per decade (K)
cnt = {k: np.zeros((NS, 8)) for k in ("cl", 1, 2, 3)}
used = {}
for s in range(1, NS + 1):
    tag = "s%04d" % s
    for fold in ("LB2q3", "LB2q2", "LB2q1", "LB2"):
        if glob.glob(os.path.join(F, fold, tag + ".p*.mm.q1")):
            break
    used[fold] = used.get(fold, 0) + 1
    d = os.path.join(F, fold)
    for f in glob.glob(os.path.join(d, tag + ".p*.mm.m1")):
        for ln in open(f):
            c = ln.split()
            e = float(c[5]) / K
            if 0.1 <= e < 10.0:
                cnt["cl"][s - 1, np.searchsorted(edges, e, side="right") - 1] += 1
    for n in (1, 2, 3):
        for f in glob.glob(os.path.join(d, tag + ".p*.mm.q%d" % n)):
            for ln in open(f):
                c = ln.split()
                if abs(float(c[n]) - TW) > 1e-9:
                    continue
                ep = float(c[n + 3]) / K
                mk = [float(v) for v in c[-n:]]
                if min(mk) > 0.5 and 0.1 <= ep < min(10.0, 2 * TW / K):
                    cnt[n][s - 1, np.searchsorted(edges, ep, side="right") - 1] += 1
width = np.diff(edges) * K
cen = np.sqrt(edges[:-1] * edges[1:])
tot_w = (10.0 - 0.1) * K
print("pass folders used:", used)
rows = []
for k in ("cl", 1, 2, 3):
    tot = cnt[k].sum()
    print(k, "count", int(tot), "density per eV per Cu", round(tot / tot_w / (NS * NCU), 4))
    dens = cnt[k].sum(0) / width / (NS * NCU)
    se = cnt[k].std(0, ddof=1) * np.sqrt(NS) / width / (NS * NCU)
    for i in range(8):
        rows.append([k, edges[i], edges[i + 1], int(cnt[k][:, i].sum()), dens[i], se[i]])
with open(f"loop_dos_n123_{stamp}.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["class", "lower_K", "upper_K", "count", "per_eV_per_Cu", "se_per_eV_per_Cu"]); w.writerows(rows)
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
fig.savefig(f"fig_loop_dos_n123_{stamp}.pdf"); fig.savefig(f"fig_loop_dos_n123_{stamp}.png")
