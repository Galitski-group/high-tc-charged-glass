"""Fig. fig:nuc of the paper: energy of an antiphase wall per wall site, f(N_h) = (E_wall - E_no wall)/L_x, against
the number of holes per wall site, on a 12 x 6 box with frozen frames: the t-J model against the t-Jz model
(density-matrix renormalization group; energies in units of t_1). The wall is favoured where f < 0.
Inputs: data/wall_energy_tJ_tJz_12x6.csv (model, holes on the wall, f, error).
Outputs: output/fig_nuc.pdf, output/fig_nuc.png.
Usage, from the folder that holds src/: python3 src/fig_nuc.py

Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder that holds src/
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})
rows = [l.strip().split(",") for l in open(os.path.join(DATA, "wall_energy_tJ_tJz_12x6.csv"))][1:]
col = lambda model, k: np.array([float(r[k]) for r in rows if r[0] == model])
nh = col("t-J", 1).astype(int); nu = nh / 12; tj = col("t-J", 2); tje = col("t-J", 3)
tjz_n = col("t-Jz", 1).astype(int); tjz = col("t-Jz", 2); tjze = col("t-Jz", 3)
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.errorbar(tjz_n / 12, tjz, tjze, fmt="o-", color="C0", ms=4, capsize=2, label=r"$t$-$J_z$ (DMRG, 12$\times$6)")
ax.errorbar(nu, tj, tje, fmt="s-", color="C3", ms=4, capsize=2, label=r"$t$-$J$ (DMRG, 12$\times$6)")
ax.axhline(0, color="k", lw=0.6); ax.axvline(0.316, color="C3", ls=":", lw=0.8); ax.axvline(0.36, color="C0", ls=":", lw=0.8)
ax.text(0.318, 0.045, r"$\nu_c\!=\!0.32$", color="C3", fontsize=8); ax.text(0.362, 0.03, r"$0.36$", color="C0", fontsize=8)
ax.set_xlabel(r"$\nu = N_h/L_x$ (holes per wall site)"); ax.set_ylabel("wall energy per wall site ($t_1$)\n$(E_{\\rm wall}-E_{\\rm no\\,wall})/L_x$")
ax.legend(fontsize=7, frameon=False); fig.tight_layout()
out = OUT + ".pdf"; fig.savefig(out); fig.savefig(out[:-4] + ".png", dpi=200); print(out)
