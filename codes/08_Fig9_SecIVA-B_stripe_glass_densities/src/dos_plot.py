#!/usr/bin/env python3
"""dos_plot.py: survey figures and a table of numbers from the results of dos_moves.py and dos_hw.py (not a figure of
the paper).

Purpose   Figures (PDF and PNG, one panel per set, same vertical axis; twice: energy axis in K with the density per K
          per Cu, and energy axis in meV with the density per eV per Cu):
  dos_classical_{K,meV}_<stamp>   density of the classical one-hole moves of the paper's list (20 moves per hole:
                                  1, 2, 3 sites along the wall either way; either neighbouring wall, shift up to 3)
                                  against the energy of the move: all, along the wall, to a neighbouring wall
  dos_quantum_{K,meV}_<stamp>     black: classical moves of a hole to any site between its two neighbouring holes
                                  (t_w = 0); colours: quantum two-level systems of H_w (the two lowest levels of
                                  every hole) against their splitting, one curve per hop t_w
  dos_compare_{K,meV}_<stamp>     the classical densities (all 20 moves) of all sets in one panel
          Table dos_table_<stamp>.md.
          Bins: quarter decades (five of the bins of the result files); error bars sqrt(N); bins with fewer than
          NDRAW = 3 entries are not drawn.
          Flat range: the run of quarter-decade bins around 1 K whose density stays within a factor FLAT of the
          density counted between 0.1 and 10 K and which hold at least NMIN entries each.
Inputs    result files of dos_moves.py and dos_hw.py, up to three sets.
Outputs   in the folder --out (table also in --report when given). Writes new files only; refuses to overwrite.
Usage     python3 src/dos_plot.py <stamp> --out <figure folder> [--report <report folder>]
              --set "<label>" <dos_moves npz> <dos_hw npz> [--set ... up to 3 sets]
Needs     numpy, matplotlib.
Authors: see the paper.
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FLAT, NMIN, NDRAW = 2.0, 10, 3
MERGE = 5
INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e4e4e4"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]     # fixed order, checked for colour-blind separation
MARK = ["o", "s", "^", "D", "v", "P"]
XLO_K, XHI_K = 1.0e-3, 3.0e3


def quarter(counts, edges):
    """Counts in quarter-decade bins: (lower edges, upper edges, counts)."""
    c = counts[1:-1].reshape(-1, MERGE).sum(axis=1)
    return edges[:-1:MERGE], edges[MERGE::MERGE], c


def curve(counts, edges, ncu):
    lo, hi, c = quarter(counts, edges)
    x = np.sqrt(lo * hi)
    d = c / (ncu * (hi - lo))
    e = np.sqrt(np.maximum(c, 1)) / (ncu * (hi - lo))
    m = (c >= NDRAW) & (hi > XLO_K * 1.0001) & (lo < XHI_K)
    return x[m], d[m], e[m], c[m]


def flat_range(counts, edges, ncu, nref):
    lo, hi, c = quarter(counts, edges)
    d = c / (ncu * (hi - lo))
    ok = (c >= NMIN) & (d >= nref / FLAT) & (d <= nref * FLAT)
    k = int(np.searchsorted(hi, 1.0, side="right"))          # the bin that holds 1 K
    if not ok[k]:
        return np.nan, np.nan, "the bin at 1 K is outside"
    a = k
    while a - 1 >= 0 and ok[a - 1]:
        a -= 1
    b = k
    while b + 1 < ok.size and ok[b + 1]:
        b += 1
    why = "fewer than %d entries below" % NMIN if (a > 0 and c[a - 1] < NMIN) else "density outside the factor below"
    return lo[a], hi[b], why


def style(ax):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.grid(True, which="major", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9, direction="in", which="both", colors=INK)
    for s in ax.spines.values():
        s.set_color(MUTED)
        s.set_linewidth(0.6)


def clip(axs, decades=5.5):
    """Vertical range: at most this many decades below the top of the data."""
    for ax in axs:
        lo, hi = ax.get_ylim()
        ax.set_ylim(max(lo, hi * 10.0 ** (-decades)), hi)


def save(fig, out, name):
    for ext in ("pdf", "png"):
        p = os.path.join(out, name + "." + ext)
        if os.path.exists(p):
            sys.exit("refusing to overwrite " + p)
        fig.savefig(p, dpi=300)
    print("wrote", os.path.join(out, name + ".pdf"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stamp")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", default="")
    ap.add_argument("--set", action="append", nargs=3, metavar=("LABEL", "MOVES", "HW"), required=True)
    ap.add_argument("--tw", default="0.3,1,3,10,30,61", help="hops shown, meV")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    sets = []
    for label, pm, ph in a.set:
        M = np.load(pm)
        H = np.load(ph)
        sets.append((label, M, H, os.path.basename(pm), os.path.basename(ph)))
    shown = [float(x) for x in a.tw.split(",")]
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9.5, "legend.fontsize": 9, "axes.titlesize": 9.5,
                         "text.color": INK, "axes.labelcolor": INK})
    n = len(sets)
    W = 6.3

    # units: (name, factor of the energy axis from K, factor of the density from per K per Cu, labels)
    def units(M):
        kev = float(M["kev"])
        return {"K": (1.0, 1.0, "energy (K)", "density (per K per Cu)"),
                "meV": (kev * 1.0e3, 1.0 / kev, "energy (meV)", "density (per eV per Cu)")}

    for unit in ("K", "meV"):
        # ---- classical moves of the draft's list
        fig, axs = plt.subplots(1, n, figsize=(W, 3.2), sharey=True, squeeze=False)
        for ax, (label, M, H, _, _) in zip(axs[0], sets):
            fx, fy, xl, yl = units(M)[unit]
            e, ncu, hist = M["edges_K"], float(M["ncu"]), M["hist"]
            for cts, col, mk, lab in ((hist.sum(axis=0), INK, "o", "all 20 moves"), (hist[:3].sum(axis=0), SERIES[0], "s", "along the wall"),
                                      (hist[3:].sum(axis=0), SERIES[1], "^", "to a neighbouring wall")):
                x, d, er, c = curve(cts, e, ncu)
                ax.errorbar(x * fx, d * fy, yerr=er * fy, color=col, marker=mk, ms=3.2, lw=1.2, elinewidth=0.7, label=lab)
            w = M["win"][:, 0].sum()
            nref = w / (ncu * (float(M["win_hi_eV"][0]) - float(M["win_lo_eV"][0])))          # per eV per Cu
            yref = nref * float(M["kev"]) * fy
            ax.plot([0.1 * fx, 10 * fx], [yref, yref], color=MUTED, lw=3.0, alpha=0.45, solid_capstyle="butt", zorder=0)
            ax.set_title(label)
            ax.text(0.04, 0.06, "0.1 to 10 K: %.2f per eV per Cu" % nref, transform=ax.transAxes, fontsize=9, color=INK)
            style(ax)
            ax.set_xlim(XLO_K * fx * 0.8, XHI_K * fx * 1.25)
            ax.set_xlabel(xl)
        axs[0][0].set_ylabel(yl)
        hd, lb = axs[0][0].get_legend_handles_labels()
        fig.legend(hd, lb, frameon=False, loc="lower center", ncol=3, handlelength=1.6, columnspacing=1.6)
        clip(axs[0])
        fig.subplots_adjust(left=0.11, right=0.985, bottom=0.25, top=0.92, wspace=0.06)
        save(fig, a.out, "dos_classical_%s_%s" % (unit, a.stamp))

        # ---- quantum two-level systems
        fig, axs = plt.subplots(1, n, figsize=(W, 3.3), sharey=True, squeeze=False)
        for ax, (label, M, H, _, _) in zip(axs[0], sets):
            fx, fy, xl, yl = units(M)[unit]
            e, ncu = H["edges_K"], float(H["ncu"])
            tws = H["tw_meV"].tolist()
            if 0.0 in tws:
                x, d, er, c = curve(H["cnt_all"][tws.index(0.0)], e, ncu)
                ax.errorbar(x * fx, d * fy, yerr=er * fy, color=INK, marker="o", ms=3.0, lw=1.2, elinewidth=0.7, label="classical")
            for k, tw in enumerate(shown):
                if tw not in tws:
                    continue
                x, d, er, c = curve(H["cnt_low"][tws.index(tw)], e, ncu)
                ax.errorbar(x * fx, d * fy, yerr=er * fy, color=SERIES[k % 6], marker=MARK[k % 6], ms=3.0, lw=1.1, elinewidth=0.6,
                            label="%g" % tw)
            ax.set_title(label)
            style(ax)
            ax.set_xlim(XLO_K * fx * 0.8, XHI_K * fx * 1.25)
            ax.set_xlabel(xl.replace("energy", "energy, splitting"))
        axs[0][0].set_ylabel(yl)
        hd, lb = axs[0][0].get_legend_handles_labels()
        lb = [x if x == "classical" else "$t_w$ = " + x + " meV" for x in lb]
        fig.legend(hd, lb, frameon=False, loc="lower center", ncol=4, handlelength=1.3, columnspacing=1.0, handletextpad=0.4)
        clip(axs[0])
        fig.subplots_adjust(left=0.11, right=0.985, bottom=0.30, top=0.92, wspace=0.06)
        save(fig, a.out, "dos_quantum_%s_%s" % (unit, a.stamp))

        # ---- all sets in one panel
        fig, ax = plt.subplots(figsize=(W * 0.62, 3.0))
        for k, (label, M, H, _, _) in enumerate(sets):
            fx, fy, xl, yl = units(M)[unit]
            x, d, er, c = curve(M["hist"].sum(axis=0), M["edges_K"], float(M["ncu"]))
            ax.errorbar(x * fx, d * fy, yerr=er * fy, color=(INK if k == 0 else SERIES[k - 1]), marker=MARK[k % 6], ms=3.2, lw=1.2,
                        elinewidth=0.7, label=label)
        style(ax)
        ax.set_xlim(XLO_K * fx * 0.8, XHI_K * fx * 1.25)
        ax.set_xlabel(xl)
        ax.set_ylabel(yl)
        ax.legend(frameon=False, loc="lower left", handlelength=1.6)
        clip([ax])
        fig.subplots_adjust(left=0.19, right=0.97, bottom=0.16, top=0.96)
        save(fig, a.out, "dos_compare_%s_%s" % (unit, a.stamp))

    # ---- table
    L = []
    L.append("# Stripe glass: classical one-hole moves and quantum two-level systems, headline numbers (%s)" % a.stamp)
    L.append("")
    L.append("Density = number / (energy interval x Cu sites of all samples). Window: 0.1 K <= energy < 10 K (9.9 K = 8.531e-4 eV). "
             "Errors: sqrt(N). 1 K = 8.617333e-5 eV. Every number below: computed by dos_moves.py and dos_hw.py from the quenched "
             "states of the set.")
    L.append("")
    L.append("| quantity | " + " | ".join(s[0] for s in sets) + " |")
    L.append("|---|" + "---|" * n)

    def row(name, vals):
        L.append("| " + name + " | " + " | ".join(vals) + " |")

    row("samples, L", ["%d, %d" % (int(M["nsamp"]), int(M["L"])) for _, M, H, _, _ in sets])
    row("two holes at 1, 2, 3 sites along a wall (meV)", ["%.2f, %.2f, %.2f" % tuple(1e3 * M["Uh_123_across_eV"][:3]) for _, M, H, _, _ in sets])
    row("holes per sample; allowed moves per sample", ["%.0f; %.0f" % (M["counts"][:, 0].mean(), M["counts"][:, 1].mean()) for _, M, H, _, _ in sets])
    win = []
    for _, M, H, _, _ in sets:
        ncu = float(M["ncu"])
        wd = (float(M["win_hi_eV"][0]) - float(M["win_lo_eV"][0])) * ncu
        w = M["win"][:, 0]
        win.append((w, wd, float(M["kev"])))
    row("classical moves of the draft's list (20 per hole), 0.1 to 10 K: number", ["%d" % w.sum() for w, wd, k in win])
    row("the same: density per eV per Cu", ["%.3f +- %.3f" % (w.sum() / wd, np.sqrt(max(w.sum(), 1)) / wd) for w, wd, k in win])
    row("the same: density per K per Cu", ["%.3e" % (w.sum() / wd * k) for w, wd, k in win])
    row("of them along the wall by 1, 2, 3 sites", ["%d, %d, %d" % (w[0], w[1], w[2]) for w, wd, k in win])
    row("of them to a neighbouring wall, shift 0, 1, 2, 3", ["%d, %d, %d, %d" % (w[3], w[4], w[5], w[6]) for w, wd, k in win])
    row("lowest move of a sample: median, smallest, largest (K)",
        ["%.3g, %.3g, %.3g" % (np.median(M["lowest"][:, 0]) / float(M["kev"]), M["lowest"][:, 0].min() / float(M["kev"]),
                               M["lowest"][:, 0].max() / float(M["kev"])) for _, M, H, _, _ in sets])
    fr = []
    for (_, M, H, _, _), (w, wd, k) in zip(sets, win):
        lo, hi, why = flat_range(M["hist"].sum(axis=0), M["edges_K"], float(M["ncu"]), w.sum() / wd * k)
        fr.append("%.3g to %.3g K (%s)" % (lo, hi, why))
    row("range in which the density stays within a factor %g of the window value (quarter-decade bins, at least %d moves each)" % (FLAT, NMIN), fr)
    row("moves with negative energy left in the quenched states", ["%d" % int(M["counts"][:, 2].sum()) for _, M, H, _, _ in sets])
    for tw in [0.0] + shown:
        vals = []
        for _, M, H, _, _ in sets:
            tws = H["tw_meV"].tolist()
            if tw not in tws:
                vals.append("not run")
                continue
            t = tws.index(tw)
            ncu = float(H["ncu"])
            wd = (float(H["win_hi_eV"][0]) - float(H["win_lo_eV"][0])) * ncu
            nl, n2, na = int(H["win_low"][t, 0]), int(H["win_two"][t, 0]), int(H["win_all"][t, 0])
            if tw == 0.0:
                vals.append("%.3f (%d); all sites of the chain %.3f (%d)" % (nl / wd, nl, na / wd, na))
            else:
                vals.append("%.3f +- %.3f = %.2e per K per Cu (%d); two-site pairs %.3f (%d)" %
                            (nl / wd, np.sqrt(max(nl, 1)) / wd, nl / wd * float(H["kev"]), nl, n2 / wd, n2))
        row("t_w = %g meV: two-level systems (two lowest levels of every hole), 0.1 to 10 K, per eV per Cu (number)" % tw
            if tw > 0 else "t_w = 0 (classical limit of H_w): lowest pair of every hole, 0.1 to 10 K, per eV per Cu (number)", vals)
    L.append("")
    L.append("Table of cuts of the programs (not definitions): moves counted = the 20 moves of the draft's list with an empty target; "
             "histogram range 1e-4 K to 1e4 K, 20 bins per decade; chain of H_w = all sites between the two neighbouring holes of the "
             "same wall, neighbours fixed; lists cut at 300 K; two-site pair = more than half of the weight of each rotated state on one "
             "site, two different sites, third level at least 5 splittings above.")
    L.append("")
    L.append("Files: " + "; ".join("%s: %s, %s" % (s[0], s[3], s[4]) for s in sets))
    txt = "\n".join(L) + "\n"
    for folder in [a.out] + ([a.report] if a.report else []):
        os.makedirs(folder, exist_ok=True)
        p = os.path.join(folder, "dos_table_%s.md" % a.stamp)
        if os.path.exists(p):
            sys.exit("refusing to overwrite " + p)
        with open(p, "w") as f:
            f.write(txt)
        print("wrote", p)
    print(txt)


if __name__ == "__main__":
    main()
