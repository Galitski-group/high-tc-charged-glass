"""fig_stripe_dos_three_panels.py: Fig. (label fig:dosstraight) of the paper.

Purpose   Stripe glass, Eq. (Ecl): three panels across the page, densities per K per Cu site.
          (a) One-hole moves against the energy of the move for six forms of the Coulomb interaction (Thomas-Fermi,
              nonlinear Thomas-Fermi pair energies, and four forms of the pseudopotential, Eq. (phipp)); L = 200,
              128 realizations each. The Thomas-Fermi curve of (a) is the set WT2.
          (b) Thomas-Fermi, L = 200, 1024 realizations, cooled with the schedule of the pseudopotential sets
              (WT2 + WT2x): one-hole moves (black, the 20 moves of the list) and quantum two-level systems of H_w,
              Eq. (Hw), against the splitting of the two lowest levels of each hole, t_w = 0.3, 1, 3 meV.
          (c) The same for the pseudopotential, L = 200, 1024 realizations (WB1 + WB1x).
          Cuts of the drawing: in (a) bins of a quarter decade with fewer than 15 moves and bins outside 0.008 K to
          12 K are left out. In (b) and (c) bins of the black curve with fewer than 15 moves are left out, and bins of
          the two-level curves with fewer than 10 systems (b) or 3 systems (c). The two-level curves are drawn only
          below 2 t_w, the smallest splitting of a hole on two neighbouring sites (bins whose centre lies above 2 t_w
          are left out).
Inputs    data/dos_moves_<set>_L200_R128_<stamp>/ for the six sets WB1, WB1rc, WB1rc47, WB1p4, WT2, WB1nl: the arrays
          edges_K.npy (161 bin edges in K), hist.npy (moves per move type and bin, [7, 162]) and ncu.npy (Cu sites of
          all samples) of the result file of dos_moves.py with that name;
          data/dos_SD1_20261126-143119.npz and data/dos_SD2a_20261126-143119.npz, written by dos_summary.py
          (ref_* = Thomas-Fermi, WT2 + WT2x; main_* = pseudopotential, WB1 + WB1x; densities per eV per Cu).
Outputs   output/fig_stripe_dos_three_panels.pdf and .png (the folder is created). Prints the points of each curve.
Usage     python3 src/fig_stripe_dos_three_panels.py   (from the folder 08_Fig9_SecIVA-B_stripe_glass_densities, or from anywhere)
Needs     numpy, matplotlib.
Authors: see the paper.
"""
import glob, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder 08_Fig9_SecIVA-B_stripe_glass_densities
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
F = os.path.join(ROOT, "data") + os.sep
KB = 8.617333e-5                                   # eV per K

# ---- (a) six forms
def curve(setname, rebin=5):
    fs = sorted(glob.glob(F + "dos_moves_%s_L200_R128_*" % setname))
    d = {k: np.load(os.path.join(fs[-1], k + ".npy")) for k in ("edges_K", "hist", "ncu")}
    ed = np.array(d["edges_K"], dtype=float)
    h = np.array(d["hist"], dtype=float).sum(axis=0)[1:-1]
    ncu = float(d["ncu"])
    n = (len(h) // rebin) * rebin
    hh = h[:n].reshape(-1, rebin).sum(axis=1)
    e2 = ed[:n + 1:rebin]
    return np.sqrt(e2[:-1] * e2[1:]), hh / ((e2[1:] - e2[:-1]) * ncu), hh
SETS = {"pp": "WB1", "rc258": "WB1rc", "rc471": "WB1rc47", "p4": "WB1p4", "tf": "WT2", "nl": "WB1nl"}
C = {k: curve(v) for k, v in SETS.items()}

# ---- (b) Thomas-Fermi and (c) pseudopotential, L = 200, 1024 realizations each (ref_* = Thomas-Fermi, main_* = pseudopotential)
cl = np.load(F + "dos_SD1_20261126-143119.npz")
q = np.load(F + "dos_SD2a_20261126-143119.npz")

plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.9, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True, "mathtext.fontset": "dejavusans"})
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.0, 2.4))
COL = {"0.3": "tab:green", "1": "tab:orange", "3": "tab:red"}

def one(key, style, col, lw, mk=None):
    x, y, n = C[key]
    m = (n >= 15) & (x >= 0.008) & (x <= 12)
    a.plot(x[m], y[m], style, color=col, lw=lw, marker=mk, ms=2.4)
one("tf", "--", "0.45", 1.1, "s"); one("nl", "-.", "tab:blue", 1.1, "^")
one("rc258", ":", "k", 0.9); one("rc471", ":", "k", 0.9); one("p4", "--", "k", 0.8); one("pp", "-", "k", 1.4, "o")
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(0.008, 12); a.set_ylim(3e-5, 2e-3)
a.text(0.012, 7.2e-4, "Thomas-Fermi, nonlinear TF", fontsize=7, color="0.3")
a.text(0.012, 5.0e-5, "pseudopotential, four forms", fontsize=7)
a.set_xlabel("energy of the move (K)"); a.set_ylabel("density per K per Cu")
a.set_title("(a)", fontsize=8, loc="left", pad=3.5)

def panel(ax, pre, xlo, ylim, title, ytop, ymid, nmin):
    x, y, n = cl[pre + "_E_K"], cl[pre + "_density_per_eV_per_Cu"] * KB, cl[pre + "_counts"]
    m = (n >= 15) & (x >= xlo) & (x <= 100)
    ax.plot(x[m], y[m], "o-", color="k", ms=2.0, lw=0.9)
    for tw in ("0.3", "1", "3"):
        k = "%s_tw%s_" % (pre, tw)
        x, y, n = q[k + "E_K"], q[k + "density_per_eV_per_Cu"] * KB, q[k + "counts"]
        m = (n >= nmin) & (x >= xlo) & (x < 2.0 * float(tw) * 1e-3 / KB)       # only below 2 t_w; bins with fewer than nmin systems left out
        ax.plot(x[m], y[m], "o-", color=COL[tw], ms=2.0, lw=0.9, label=(r"$t_w=0.3$ meV" if tw == "0.3" else "%s meV" % tw))
        print(title, "t_w =", tw, "meV: points", int(m.sum()), "first E_K %.3f" % x[m][0], "last E_K %.2f" % x[m][-1],
              "2t_w %.1f K" % (2.0 * float(tw) * 1e-3 / KB), "counts", n[m][:4])
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(xlo, 100); ax.set_ylim(*ylim)
    ax.text(xlo * 1.3, ytop, r"classical ($t_w=0$)", fontsize=7); ax.text(xlo * 1.3, ymid, "quantum TLSs", fontsize=7)
    ax.legend(fontsize=6.3, frameon=False, ncol=3, loc="lower center", handlelength=1.1, columnspacing=0.6, handletextpad=0.3)
    ax.set_xlabel("energy, level splitting (K)")
    ax.set_title(title, fontsize=8, loc="left", pad=3.5)
panel(b, "ref", 0.01, (1.5e-6, 2.5e-3), "(b) Thomas-Fermi", 9.0e-4, 9.0e-5, 10)
panel(c, "main", 0.1, (1.5e-7, 6e-4), "(c) pseudopotential", 2.0e-4, 1.1e-5, 3)
fig.tight_layout(pad=0.5, w_pad=1.0)
stem = OUT
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=350)
print(stem)
