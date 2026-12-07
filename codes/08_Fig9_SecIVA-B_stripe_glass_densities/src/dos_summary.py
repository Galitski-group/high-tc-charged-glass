#!/usr/bin/env python3
"""dos_summary.py: binned densities (the curves of Fig. fig:dosstraight (b), (c) of the paper), small figures of
them, and a file of numbers, from the results of dos_moves.py and dos_hw.py for a main set and a reference set.

Purpose   Figures (3.28 in x 2.02 in, PDF, PNG at 300 dpi, and an npz with exactly the plotted arrays; names
          dos_SD*_<stamp>):
  SD1   density of the classical one-hole moves of the paper's list (per eV per Cu) against the energy of the move;
        lower axis K, upper axis meV; main set solid dark, reference set dashed grey
  SD2a  density of the quantum two-level systems of Eq. (Hw) (the two lowest levels of every hole) against the
        splitting, hops 0.3, 1, 3 meV;  SD2b: hops 10, 30, 61 meV; colour = hop, solid = main, dashed = reference
  SD3   density between 0.1 and 10 K against the hop t_w (the point at 0 is the classical limit of H_w)
  SD4   one hole between its two neighbouring holes: V_i against the site, the two lowest levels at t_w = 1 meV
          Quarter-decade bins, error bars sqrt(N), bins with fewer than 3 entries not drawn.
          Numbers: dos_numbers_<stamp>.json (densities in the windows, lowest move of a sample: median, smallest and
          largest over the samples, smallest splitting per hop) and the table dos_sets_<stamp>.md.
          The figure of the paper reads dos_SD1_<stamp>.npz and dos_SD2a_<stamp>.npz (keys main_* = main set,
          ref_* = reference set).
Inputs    result files of dos_moves.py and dos_hw.py (pooled by dos_pool.py for sets made of several blocks).
Outputs   in the folder --out (and --report when given): the files named above. Refuses to overwrite.
Usage     python3 src/dos_summary.py <stamp> --out <figure folder> [--report <report folder>]
              --main <label> <dos_moves npz> <dos_hw npz> --ref <label> <dos_moves npz> <dos_hw npz>
              [--control <label> <dos_moves npz> <dos_hw npz> ...]
              [--example <set folder or old npz> <tls_list npz> [--tables <file>] [--wsdir <folder>]]
Needs     numpy, matplotlib; for --example also dos_common.py and dos_hw.py in the same folder.
Authors: see the paper.
"""
import argparse
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, FuncFormatter

W_IN, H_IN = 3.28, 2.02
INK, GREY, GRID = "#1a1a1a", "#7a7a7a", "#e6e6e6"
SERIES = ["#257de0", "#f47230", "#00b894"]
MERGE, NDRAW = 5, 3
XLO_K, XHI_K = 1.0e-3, 3.0e3
KEV = 8.617333e-5


def curve(counts, edges, ncu, kev):
    """Quarter-decade density per eV per Cu: x (K), density, error, counts."""
    c = counts[1:-1].reshape(-1, MERGE).sum(axis=1)
    lo, hi = edges[:-1:MERGE], edges[MERGE::MERGE]
    m = (c >= NDRAW) & (hi > XLO_K * 1.0001) & (lo < XHI_K * 0.9999)
    wd = ncu * (hi - lo) * kev
    return np.sqrt(lo * hi)[m], (c / wd)[m], (np.sqrt(np.maximum(c, 1)) / wd)[m], c[m]


def powlabel(v, pos=None):
    e = int(round(np.log10(v)))
    return "1" if e == 0 else ("10" if e == 1 else r"$10^{%d}$" % e)


def frame(top_axis=True):
    fig = plt.figure(figsize=(W_IN, H_IN))
    ax = fig.add_axes([0.52 / W_IN, 0.40 / H_IN, (W_IN - 0.52 - 0.08) / W_IN, (H_IN - 0.40 - (0.40 if top_axis else 0.08)) / H_IN])
    ax.tick_params(labelsize=9, direction="in", which="both", colors=INK, pad=2.5)
    for s in ax.spines.values():
        s.set_color(INK)
        s.set_linewidth(0.8)
    ax.grid(True, which="major", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    return fig, ax


def energy_axes(ax, ylabel="density (per eV per Cu)"):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(XLO_K * 0.7, XHI_K * 1.4)
    dec = np.arange(-3, 4)
    ax.xaxis.set_major_locator(FixedLocator(10.0 ** dec[::2]))
    ax.xaxis.set_minor_locator(FixedLocator(10.0 ** dec[1::2]))
    ax.xaxis.set_major_formatter(FuncFormatter(powlabel))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("energy (K)", fontsize=9, labelpad=1)
    ax.set_ylabel(ylabel, fontsize=9, labelpad=2)
    sec = ax.secondary_xaxis("top", functions=(lambda k: k * KEV * 1e3, lambda m: m / (KEV * 1e3)))
    sec.set_xscale("log")
    dm = np.arange(-4, 3)
    sec.xaxis.set_major_locator(FixedLocator(10.0 ** dm[1::2]))
    sec.xaxis.set_minor_locator(FixedLocator(10.0 ** dm[::2]))
    sec.xaxis.set_major_formatter(FuncFormatter(powlabel))
    sec.xaxis.set_minor_formatter(NullFormatter())
    sec.tick_params(labelsize=9, direction="in", which="both", colors=INK, pad=1.5)
    sec.set_xlabel("energy (meV)", fontsize=9, labelpad=2)
    return sec


def ylog_ticks(ax, decades=5.0, room=0.0):
    """Decade ticks; at most `decades` below the top; `room` extra decades below the data for a legend."""
    lo, hi = ax.get_ylim()
    lo = max(lo, hi * 10.0 ** (-decades)) * 10.0 ** (-room)
    ax.set_ylim(lo, hi)
    d = np.arange(int(np.ceil(np.log10(lo))), int(np.floor(np.log10(hi))) + 1)
    step = 1 if d.size <= 4 else 2
    ax.yaxis.set_major_locator(FixedLocator(10.0 ** d[::step]))
    ax.yaxis.set_minor_locator(FixedLocator(10.0 ** d))
    ax.yaxis.set_major_formatter(FuncFormatter(powlabel))
    ax.yaxis.set_minor_formatter(NullFormatter())


NUMBERS_ONLY = False
ONLY = []


def save(fig, out, name, **arrays):
    if NUMBERS_ONLY or (ONLY and name.split("_")[1] not in ONLY):
        plt.close(fig)
        return
    for ext in ("pdf", "png", "npz"):
        if os.path.exists(os.path.join(out, name + "." + ext)):
            sys.exit("refusing to overwrite " + os.path.join(out, name + "." + ext))
    fig.savefig(os.path.join(out, name + ".pdf"))
    fig.savefig(os.path.join(out, name + ".png"), dpi=300)
    with open(os.path.join(out, name + ".npz"), "wb") as f:
        np.savez(f, **arrays)
    plt.close(fig)
    print("wrote", os.path.join(out, name + ".pdf"))


def window(M, v=0, sel=slice(None)):
    """Number, density per eV per Cu and its error in window v of a dos_moves file."""
    n = int(M["win"][sel, v].sum())
    wd = (float(M["win_hi_eV"][v]) - float(M["win_lo_eV"][v])) * float(M["ncu"])
    return n, n / wd, np.sqrt(max(n, 1)) / wd


def hwindow(H, t, v=0, key="win_low"):
    n = int(H[key][t, v])
    wd = (float(H["win_hi_eV"][v]) - float(H["win_lo_eV"][v])) * float(H["ncu"])
    return n, n / wd, np.sqrt(max(n, 1)) / wd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stamp")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", default="")
    ap.add_argument("--main", nargs=3, required=True, metavar=("LABEL", "MOVES", "HW"))
    ap.add_argument("--ref", nargs=3, required=True, metavar=("LABEL", "MOVES", "HW"))
    ap.add_argument("--control", nargs=3, action="append", default=[], metavar=("LABEL", "MOVES", "HW"))
    ap.add_argument("--example", nargs=2, default=None, metavar=("STATES", "TLSLIST"))
    ap.add_argument("--tables", default="")
    ap.add_argument("--wsdir", default="")
    ap.add_argument("--example-tw", type=float, default=1.0)
    ap.add_argument("--example-EK", type=float, default=1.0)
    ap.add_argument("--numbers-only", action="store_true", help="write the numbers file and the table of sets, no figures")
    ap.add_argument("--only", default="", help="draw only these figures, e.g. SD3 or SD1,SD3 (default: all)")
    ap.add_argument("--below2t", nargs=3, default=None, metavar=("JSON", "MAINKEY", "REFKEY"),
                    help="for SD3: file of dos_below2t.py and its labels of the main and the reference set; the densities are then "
                         "those counted for 0.1 K <= E < min(10 K, 2 t_w)")
    a = ap.parse_args()
    global NUMBERS_ONLY, ONLY
    NUMBERS_ONLY = a.numbers_only
    ONLY = [x for x in a.only.split(",") if x]
    os.makedirs(a.out, exist_ok=True)
    plt.rcParams.update({"font.size": 9, "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "text.color": INK, "axes.labelcolor": INK, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                         "mathtext.it": "Arial:italic", "pdf.fonttype": 42})
    sets = [("main",) + tuple(a.main), ("ref",) + tuple(a.ref)]
    D = {}
    for role, label, pm, ph in sets + [("c%d" % i,) + tuple(c) for i, c in enumerate(a.control)]:
        D[role] = dict(label=label, M=np.load(pm), H=np.load(ph), fm=pm, fh=ph)
    styles = {"main": dict(color=INK, ls="-", lw=1.3, marker="o", ms=2.6), "ref": dict(color=GREY, ls="--", lw=1.3, marker="s", ms=2.4)}

    # ---- SD1
    fig, ax = frame()
    arr = {}
    for role in ("main", "ref"):
        d = D[role]
        M = d["M"]
        x, y, e, c = curve(M["hist"].sum(axis=0), M["edges_K"], float(M["ncu"]), float(M["kev"]))
        ax.errorbar(x, y, yerr=e, elinewidth=0.8, label=d["label"], **styles[role])
        arr.update({role + "_E_K": x, role + "_density_per_eV_per_Cu": y, role + "_error": e, role + "_counts": c})
    energy_axes(ax)
    ylog_ticks(ax)
    ax.legend(frameon=False, fontsize=9, loc="lower left", handlelength=2.0, borderaxespad=0.2, labelspacing=0.2)
    save(fig, a.out, "dos_SD1_%s" % a.stamp, **arr)

    # ---- SD2a, SD2b
    for name, tws in (("SD2a", [0.3, 1.0, 3.0]), ("SD2b", [10.0, 30.0, 61.0])):
        fig, ax = frame()
        arr = {}
        for k, tw in enumerate(tws):
            for role in ("main", "ref"):
                H = D[role]["H"]
                tl = H["tw_meV"].tolist()
                if tw not in tl:
                    continue
                x, y, e, c = curve(H["cnt_low"][tl.index(tw)], H["edges_K"], float(H["ncu"]), float(H["kev"]))
                ax.errorbar(x, y, yerr=e, elinewidth=0.7, color=SERIES[k], ls="-" if role == "main" else "--", lw=1.2,
                            marker="o" if role == "main" else None, ms=2.2, label=("%g meV" % tw) if role == "main" else None)
                arr.update({"%s_tw%g_E_K" % (role, tw): x, "%s_tw%g_density_per_eV_per_Cu" % (role, tw): y,
                            "%s_tw%g_error" % (role, tw): e, "%s_tw%g_counts" % (role, tw): c})
        ax.plot([], [], color=GREY, ls="--", lw=1.2, label="dashed: " + D["ref"]["label"])
        energy_axes(ax)
        ylog_ticks(ax, room=1.3)
        ax.legend(frameon=False, fontsize=9, loc="lower left", handlelength=1.5, borderaxespad=0.15, labelspacing=0.1,
                  ncol=2, handletextpad=0.4, columnspacing=0.8)
        save(fig, a.out, "dos_%s_%s" % (name, a.stamp), **arr)

    # ---- SD3
    fig, ax = frame(top_axis=False)
    arr = {}
    XZERO = 0.1
    for role in ("main", "ref"):
        H = D[role]["H"]
        tl = H["tw_meV"].tolist()
        tw = np.array([t for t in tl if t > 0])
        if a.below2t:
            B = json.load(open(a.below2t[0]))[a.below2t[1] if role == "main" else a.below2t[2]]["hops"]
            val = np.array([B["%g" % t]["density_below"] for t in tw])
            err = np.array([B["%g" % t]["error_below"] for t in tw])
        else:
            val = np.array([hwindow(H, tl.index(t))[1] for t in tw])
            err = np.array([hwindow(H, tl.index(t))[2] for t in tw])
        m = val > 0
        st = dict(styles[role])
        ax.errorbar(tw[m], val[m], yerr=err[m], elinewidth=0.8, label=D[role]["label"], **st)
        arr.update({role + "_tw_meV": tw, role + "_density_per_eV_per_Cu": val, role + "_error": err})
        if 0.0 in tl:
            n0, v0, e0 = hwindow(H, tl.index(0.0))
            ax.errorbar([XZERO], [v0], yerr=[e0], elinewidth=0.8, color=st["color"], marker=st["marker"], ms=st["ms"] + 1.2, ls="none")
            arr.update({role + "_tw0_density_per_eV_per_Cu": v0, role + "_tw0_error": e0})
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.07, 90)
    ax.xaxis.set_major_locator(FixedLocator([XZERO, 0.3, 1, 3, 10, 30, 61]))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, p: "0" if abs(v - XZERO) < 1e-9 else "%g" % v))
    ax.set_xlabel("hop $t_w$ (meV)", fontsize=9, labelpad=1)
    ax.set_ylabel("density (per eV per Cu)", fontsize=9, labelpad=2)
    ylog_ticks(ax)
    ax.text(0.97, 0.93, "0.1 K to min(10 K, 2$t_w$)" if a.below2t else "counted between 0.1 and 10 K", transform=ax.transAxes,
            ha="right", va="top", fontsize=9, color=INK)
    ax.legend(frameon=False, fontsize=9, loc="lower left", handlelength=2.0, borderaxespad=0.2, labelspacing=0.2)
    save(fig, a.out, "dos_SD3_%s" % a.stamp, **arr)

    # ---- numbers
    names = D["main"]["M"]["type_names"].tolist()
    N = dict(stamp=a.stamp, units="densities per eV per Cu; energies K unless marked; 1 K = 8.617333e-5 eV",
             move_types_counted="the 20 moves of the draft's list: " + ", ".join(names), sets={})
    for role, d in D.items():
        M, H = d["M"], d["H"]
        tl = H["tw_meV"].tolist()
        kev = float(M["kev"])
        e = dict(label=d["label"], file_moves=d["fm"], file_hw=d["fh"], samples=int(M["nsamp"]), L=int(M["L"]),
                 table=str(M["table_name"]), table_md5=str(M["table_md5"]),
                 Uh_1_2_3_sites_meV=[round(1e3 * float(x), 4) for x in M["Uh_123_across_eV"][:3]])
        for v, nm in ((0, "0.1_to_10K"), (4, "0.1_to_1K"), (5, "1_to_10K")):
            if v < M["win"].shape[1]:
                n, dn, er = window(M, v)
                e["classical_" + nm] = dict(count=n, density=dn, error=er, density_per_K_per_Cu=dn * kev,
                                             count_by_type=[int(x) for x in M["win"][:, v]])
        e["classical_lowest_move_K"] = dict(median=float(np.median(M["lowest"][:, 0]) / kev), smallest=float(M["lowest"][:, 0].min() / kev),
                                            largest=float(M["lowest"][:, 0].max() / kev))
        e["moves_of_negative_energy_left"] = int(M["counts"][:, 2].sum())
        if "ext" in M.files:
            x = M["ext"]
            e["range_of_moves_0.1_to_10K"] = dict(same_wall_by_distance_1_to_12=[int(v) for v in x[0, 1:, 0]],
                                                  neighbouring_wall_by_shift_0_to_12=[int(v) for v in x[1, :, 0]],
                                                  second_neighbour_wall_by_shift_0_to_12=[int(v) for v in x[2, :, 0]],
                                                  draft_list=int(x[0, 1:4, 0].sum() + x[1, :4, 0].sum()),
                                                  same_wall_4_to_12=int(x[0, 4:, 0].sum()), neighbouring_wall_shift_4_to_12=int(x[1, 4:, 0].sum()),
                                                  second_neighbour_wall=int(x[2, :, 0].sum()))
        q = {}
        for t, tw in enumerate(tl):
            n, dn, er = hwindow(H, t)
            n2 = hwindow(H, t, key="win_two")
            na = hwindow(H, t, key="win_all")
            q["tw_%g_meV" % tw] = dict(count=n, density=dn, error=er, density_per_K_per_Cu=dn * float(H["kev"]),
                                       two_site_count=n2[0], two_site_density=n2[1], all_gaps_count=na[0], all_gaps_density=na[1],
                                       smallest_splitting_K=float(np.nanmin(H["gap_min_eV"][:, t]) / float(H["kev"])),
                                       median_over_samples_of_smallest_splitting_K=float(np.nanmedian(H["gap_min_eV"][:, t]) / float(H["kev"])))
        e["quantum_0.1_to_10K"] = q
        e["chain"] = dict(holes_per_sample=float(H["scalars"][:, 0].mean()), share_with_one_site=float(H["scalars"][:, 1].sum() / H["scalars"][:, 0].sum()),
                          mean_sites=float((np.arange(H["size_hist"].size) * H["size_hist"]).sum() / H["size_hist"].sum()))
        N["sets"][role] = e

    # ---- SD4: example
    if a.example:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import dos_common as dc
        import dos_hw as dh
        Z = np.load(a.example[1])
        li, lf = Z["li"], Z["lf"]
        tl = Z["tw_meV"].tolist()
        kev = float(Z["kev"])
        it = tl.index(a.example_tw)
        sel = np.flatnonzero((li[:, 3] == it) & (li[:, 8] == 1) & (li[:, 7] >= 2) & (lf[:, 0] > 0.5 * a.example_EK * kev) &
                             (lf[:, 0] < 2.0 * a.example_EK * kev))
        note = "two-site pair, at least 2 hops, E between %.2g and %.2g K" % (0.5 * a.example_EK, 2 * a.example_EK)
        if sel.size == 0:
            sel = np.flatnonzero((li[:, 3] == it) & (lf[:, 0] > 0.5 * a.example_EK * kev) & (lf[:, 0] < 2.0 * a.example_EK * kev))
            note = "any pair with E between %.2g and %.2g K (no two-site pair with 2 or more hops in that range)" % (0.5 * a.example_EK, 2 * a.example_EK)
        if sel.size == 0:
            print("SD4: no two-level system at t_w = %g meV near %g K in %s" % (a.example_tw, a.example_EK, a.example[1]))
            N["example"] = dict(found=False, searched=note, candidates=0)
        else:
            r = int(sel[np.argmax(lf[sel, 2])])                 # the candidate with the largest tunnel splitting
            note += "; of the candidates the one with the largest d_0"
            k, w, y0 = int(li[r, 0]), int(li[r, 1]), int(li[r, 2])
            old = a.example[0].endswith(".npz")
            states = dc.States(set_dir=None if old else a.example[0], old_npz=a.example[0] if old else None, nsamp=k + 1)
            if old and not a.tables:
                tab = dc.old_tables(a.wsdir, states.P)
            else:
                tab = dc.load_tables(a.tables or os.path.join(a.example[0], "tables.bin"))
            L, Uh, Us = tab["L"], tab["Uh"], tab["Us"]
            occ, px, py, Vst, ctab = states.get(k)
            nw = occ.shape[0]
            V = dc.wall_potential(occ, px, py, Uh, Us, L, nw)
            rows = np.flatnonzero(occ[w])
            i = int(np.flatnonzero(rows == y0)[0])
            dm = int((y0 - rows[i - 1]) % L)
            dp = int((rows[(i + 1) % rows.size] - y0) % L)
            eps = dh.chain_eps(V, Uh, L, w, y0, dm, dp)
            n = eps.size
            off = np.arange(-(dm - 1), dp)
            tw = a.example_tw * 1e-3
            ev, vec = np.linalg.eigh(np.diag(eps) - tw * (np.eye(n, k=1) + np.eye(n, k=-1)))
            jA = int((li[r, 5] - y0 + L // 2) % L - L // 2)
            jB = int((li[r, 6] - y0 + L // 2) % L - L // 2)
            sg = 1 if jB >= jA else -1
            hop = sg * (off - jA)                                  # hop index: 0 at A, |B - A| at B
            o = np.argsort(hop)
            VK = (eps - eps[jA + dm - 1]) / kev
            fig, ax = frame(top_axis=False)
            ax.plot(hop[o], VK[o], "o-", color=INK, lw=1.3, ms=3.2, zorder=3)
            xl = (hop.min() - 0.6, hop.max() + 0.6)
            e0 = (ev[0] - eps[jA + dm - 1]) / kev
            e1 = (ev[1] - eps[jA + dm - 1]) / kev
            ax.plot(xl, [e0, e0], color=SERIES[0], lw=1.2, zorder=2)
            ax.plot(xl, [e1, e1], color=SERIES[1], lw=1.2, ls="--", zorder=2)
            span = max(VK.max() - min(VK.min(), e0), 1e-9)
            ax.set_xlim(*xl)
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True, nbins=7))
            ax.set_ylim(min(VK.min(), e0) - 0.12 * span, VK.max() + 0.08 * span)
            ax.set_xlabel("site of the hole (hop index from A)", fontsize=9, labelpad=1)
            ax.set_ylabel("$V_i$ above A (K)", fontsize=9, labelpad=2)
            ax.annotate("A", (0, 0.0), xytext=(-8, 6), textcoords="offset points", ha="center", fontsize=9, color=INK)
            ax.annotate("B", (abs(jB - jA), VK[jB + dm - 1]), xytext=(8, 6), textcoords="offset points", ha="center", fontsize=9, color=INK)
            ax.text(0.5, 0.5, "$t_w$ = %g meV\n$E$ = %.2f K\n$d_0$ = %.2g K" % (a.example_tw, lf[r, 0] / kev, lf[r, 2] / kev),
                    transform=ax.transAxes, ha="center", va="center", fontsize=9, color=INK)
            save(fig, a.out, "dos_SD4_%s" % a.stamp, hop_index=hop[o], V_K_above_A=VK[o], E0_K=e0, E1_K=e1, weights0=vec[o, 0] ** 2,
                 weights1=vec[o, 1] ** 2)
            N["example"] = dict(found=True, chosen_as=note, candidates=int(sel.size), list_file=a.example[1], states=a.example[0],
                                sample_index=k, seed_or_id=int(Z["sample_ids"][k]), wall=w, column_x=4 * w, saved_site_y0=y0,
                                yA=int(li[r, 5]), yB=int(li[r, 6]), hops=int(li[r, 7]), chain_sites=n, neighbours_y=[int((y0 - dm) % L), int((y0 + dp) % L)],
                                tw_meV=a.example_tw, E_K=float(lf[r, 0] / kev), eps_K=float(lf[r, 1] / kev), d0_K=float(lf[r, 2] / kev),
                                bias_K=float(lf[r, 3] / kev), E21_K=float(lf[r, 4] / kev) if lf[r, 4] < 1e29 else None,
                                dist_a=float(lf[r, 5]), pA=float(lf[r, 6]), pB=float(lf[r, 7]), E_recomputed_K=float((ev[1] - ev[0]) / kev),
                                V_K_above_A=[float(v) for v in VK[o]], hop_index=[int(v) for v in hop[o]],
                                barrier_K=float(VK[o][(hop[o] >= 0) & (hop[o] <= abs(jB - jA))].max()))
            print("SD4 example:", json.dumps(N["example"]))
    # ---- table of all sets, one row each
    tws = [0.3, 1.0, 3.0, 10.0, 30.0, 61.0]
    T = ["# Stripe glass, one row per set: densities between 0.1 and 10 K per eV per Cu (%s)" % a.stamp, "",
         "Classical = the 20 one-hole moves of the draft's list; Eq. (Hw) = the two lowest levels of every hole between its two "
         "neighbouring holes, at the hop t_w; counts in brackets; errors sqrt(N). L = 200, 128 samples per set unless the column "
         "samples says otherwise. Lowest move = median over the samples of the lowest classical move.", "",
         "| set | samples | holes at 1, 2, 3 sites (meV) | classical | 0.1 to 1 K | 1 to 10 K | lowest move (K) | " +
         " | ".join("t_w = %g meV" % t for t in tws) + " |", "|---|---|---|---|---|---|---|" + "---|" * len(tws)]
    for role, e in N["sets"].items():
        c = e["classical_0.1_to_10K"]
        q = e["quantum_0.1_to_10K"]
        lo = e.get("classical_0.1_to_1K")
        hi = e.get("classical_1_to_10K")
        T.append("| %s | %d | %s | %.3f +- %.3f (%d) | %s | %s | %.3g | " % (
            e["label"], e["samples"], ", ".join("%.2f" % v for v in e["Uh_1_2_3_sites_meV"]), c["density"], c["error"], c["count"],
            "%.3f +- %.3f" % (lo["density"], lo["error"]) if lo else "", "%.3f +- %.3f" % (hi["density"], hi["error"]) if hi else "",
            e["classical_lowest_move_K"]["median"]) +
            " | ".join(("%.4f (%d)" % (q["tw_%g_meV" % t]["density"], q["tw_%g_meV" % t]["count"])) if ("tw_%g_meV" % t) in q else "not run"
                       for t in tws) + " |")
    T += ["", "Files: " + "; ".join("%s: %s, %s" % (e["label"], os.path.basename(e["file_moves"]), os.path.basename(e["file_hw"]))
                                     for e in N["sets"].values())]
    for folder in [a.out] + ([a.report] if a.report else []):
        os.makedirs(folder, exist_ok=True)
        p = os.path.join(folder, "dos_sets_%s.md" % a.stamp)
        if os.path.exists(p):
            sys.exit("refusing to overwrite " + p)
        with open(p, "w") as f:
            f.write("\n".join(T) + "\n")
        print("wrote", p)
    print("\n".join(T))
    for folder in [a.out] + ([a.report] if a.report else []):
        os.makedirs(folder, exist_ok=True)
        p = os.path.join(folder, "dos_numbers_%s.json" % a.stamp)
        if os.path.exists(p):
            sys.exit("refusing to overwrite " + p)
        with open(p, "w") as f:
            json.dump(N, f, indent=1)
        print("wrote", p)


if __name__ == "__main__":
    main()
