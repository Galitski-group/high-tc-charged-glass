"""fig_coulomb_pseudopotential.py: Fig. (label fig:coulomb) of the paper.

Purpose   Energy of two wall holes against their distance: bare Coulomb e^2/(kappa r), Eq. (phi0); Thomas-Fermi,
          Eq. (phiscr), in real space; and the pseudopotential, Eq. (phipp). kappa = 30, a = 3.80 Angstrom,
          q_s a = 3.571, r_c = a/sqrt(0.075) = 3.65 a. The three curves are the closed forms of the infinite plane.
          The markers sit on the closed forms at the integer distances 1 .. 10 a. The script stops if a closed form
          differs there by 5e-3 meV or more from the tabulated value on the 200 x 200 periodic lattice.
Inputs    data/tables_L200_switch.npz (arrays Uh = pseudopotential and Uh_tf = Thomas-Fermi, eV, index [dy, dx]).
Outputs   output/fig_coulomb_pseudopotential.pdf and .png (the folder is created).
Usage     python3 src/fig_coulomb_pseudopotential.py     (from the folder 07_Fig8_SecIVA_coulomb_pseudopotential, or from anywhere)
Needs     numpy, scipy, matplotlib.
Authors: see the paper.
"""
import math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import struve, y0

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder 07_Fig8_SecIVA_coulomb_pseudopotential
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
R = os.path.join(ROOT, "data") + os.sep
A_LAT, KAPPA, QS = 3.80, 30.0, 0.9398
E2KA = 1e3 * 14.3996 / (KAPPA * A_LAT)           # e^2/(kappa a) in meV
QSA = QS * A_LAT
RC = 1.0 / math.sqrt(0.075)
sw = np.load(R + "tables_L200_switch.npz")
UH, UHT = 1e3 * sw["Uh"], 1e3 * sw["Uh_tf"]

def u_tf(r):
    x = QSA * r
    return E2KA * (1.0 / r - (math.pi * QSA / 2.0) * (struve(0, x) - y0(x)))

def u_pp(r):
    w = np.exp(-(r / RC) ** 2)
    return w * E2KA / r + (1.0 - w) * u_tf(r)

s = np.arange(1, 11)
assert np.abs(u_pp(s.astype(float)) - UH[0, s]).max() < 5e-3 and np.abs(u_tf(s.astype(float)) - UHT[0, s]).max() < 5e-3
plt.rcParams.update({"font.size": 9, "axes.linewidth": 1.0, "xtick.direction": "in", "ytick.direction": "in",
                     "xtick.top": True, "ytick.right": True, "mathtext.fontset": "dejavusans"})
fig, ax = plt.subplots(figsize=(3.4, 2.5))
r = np.linspace(0.6, 10.0, 600)
ax.plot(r, E2KA / r, ":", color="k", lw=1.3, label=r"bare Coulomb, $e^2/(\kappa r)$")
ax.plot(r, u_tf(r), "--", color="0.45", lw=1.3, marker="s", ms=3.0, markevery=[int(np.argmin(np.abs(r - i))) for i in s],
        label="Thomas-Fermi")
ax.plot(r, u_pp(r), "-", color="k", lw=1.6, marker="o", ms=3.2, markevery=[int(np.argmin(np.abs(r - i))) for i in s],
        label="pseudopotential")
ax.axvline(RC, color="tab:blue", lw=0.9)
ax.text(RC + 0.15, 0.0115, r"$r_c=3.65\,a$", color="tab:blue", fontsize=8.5)
ax.set_yscale("log")
ax.set_xlim(0.5, 10.4); ax.set_ylim(0.008, 3000)
ax.set_xticks(range(1, 11))
ax.legend(loc="upper right", frameon=False, fontsize=7.8, handlelength=2.2, borderaxespad=0.3)
ax.set_xlabel(r"distance between two holes, $r/a$")
ax.set_ylabel("energy of two holes (meV)")
fig.tight_layout(pad=0.3)
stem = OUT
fig.savefig(stem + ".pdf")
fig.savefig(stem + ".png", dpi=400)
print(stem)
