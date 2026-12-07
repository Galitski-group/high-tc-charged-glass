#!/usr/bin/env python3
"""Figure: share of the listed two-level systems per unit ln d_0 against the tunnel splitting d_0,
for one, two and three holes, in the four glasses, at one hop.
Reads the histogram table written by tunnel_splitting_spread.py. Computes nothing else.
Usage: plot_d0_histogram.py <d0_histogram_*.csv> <hop_K as printed in the table, e.g. 11.60> <output stem>"""
import os, sys, csv, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

src, hop, stem = sys.argv[1], sys.argv[2], sys.argv[3]
rows = [r for r in csv.DictReader(open(src)) if r["hop_K"] == hop]
titles = {"WB1": "stripe glass, pseudopotential", "WT1": "stripe glass, Thomas-Fermi",
          "LB2": "loop glass, pseudopotential", "LT2": "loop glass, Thomas-Fermi"}
colors = {"1": "#1f4fd8", "2": "#c8102e", "3": "#1e8f5a"}
fig, axs = plt.subplots(2, 2, figsize=(11, 7.2), sharey=True)
for ax, s in zip(axs.ravel(), ("WB1", "WT1", "LB2", "LT2")):
    for n in "123":
        rr = sorted((r for r in rows if r["set"] == s and r["holes"] == n), key=lambda r: float(r["d0_lo_K"]))
        x = [math.sqrt(float(r["d0_lo_K"]) * float(r["d0_hi_K"])) for r in rr]
        y = [float(r["share_per_unit_ln_d0"]) for r in rr]
        ax.plot(x, y, "o-", ms=3, lw=1.2, color=colors[n], label="%s hole%s" % (n, "" if n == "1" else "s"))
    ax.axhline(1.0 / math.pi ** 2, color="0.4", lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-20 if s[0] == "W" else 1e-5, 3e2)
    ax.set_ylim(1e-6, 3)
    ax.set_title(titles[s], fontsize=12)
    ax.set_xlabel(r"tunnel splitting $d_0$ (K)", fontsize=11)
axs[0, 0].set_ylabel(r"share of systems per unit $\ln d_0$", fontsize=11)
axs[1, 0].set_ylabel(r"share of systems per unit $\ln d_0$", fontsize=11)
axs[0, 0].legend(frameon=False, fontsize=10, loc="upper left")
axs[0, 1].text(2e-19, 1.3 / math.pi ** 2, r"$1/\pi^2$ (slope 1)", fontsize=9, color="0.3", va="bottom")
fig.suptitle(r"Listed two-level systems, hop $t_w$ = %s K" % hop.rstrip("0").rstrip("."), fontsize=13)
fig.tight_layout()
os.makedirs(os.path.dirname(stem) or ".", exist_ok=True)
fig.savefig(stem + ".pdf")
fig.savefig(stem + ".png", dpi=200)
print("wrote", stem + ".pdf", stem + ".png")
