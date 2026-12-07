"""Fig. fig:fs of the paper: Fermi surface of the itinerant holes when nearest-neighbour hopping is blocked by the
Neel background: same-sublattice band of one hole, E_h(k) = 4 t2 cos kx cos ky + 2 t3 (cos 2kx + cos 2ky)
(hole hopping amplitude +t_ij), t1 = 0.43 eV, t2 = -0.17 t1, t3 = 0.10 t1. A hole on a site carries no free spin
index in the Neel background (the sublattice fixes the removed spin), so the occupied area over the full Brillouin
zone is x_f (2 pi/a)^2. x = 0.15; wall holes nu_c/4 = 1/12 per Cu (nu_c = 1/3, walls four lattice constants apart);
itinerant x_f = x - 1/12.
Solid: pockets holding x_f; dashed: the same band holding all x holes.
Method: the band on a grid of 1201 x 1201 momenta of the full zone; the Fermi level of a filling is the energy
below which that fraction of the grid points lies.
Inputs: none. Outputs: output/fig_fs.pdf, output/fig_fs.png, and one printed line: x_f, the two Fermi levels, the
band bottom, the distance of the band at (pi, 0) from the Fermi level in t1 and in eV.
Usage, from the folder that holds src/: python3 src/fig_fs.py

Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder that holds src/
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import os
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
t1, t2, t3 = 0.43, -0.17, 0.10
x, nu_c = 0.15, 1 / 3
xf = x - nu_c / 4
n = 1201
k = np.linspace(-np.pi, np.pi, n, endpoint=False) + np.pi / n
KX, KY = np.meshgrid(k, k)
E = 4 * t2 * np.cos(KX) * np.cos(KY) + 2 * t3 * (np.cos(2 * KX) + np.cos(2 * KY))      # units of t1
Es = np.sort(E.ravel())
mu = lambda frac: Es[int(round(frac * Es.size)) - 1]
mu_f, mu_x = mu(xf), mu(x)
Eant = 4 * t2 * np.cos(np.pi) * 1 + 2 * t3 * (np.cos(2 * np.pi) + 1)                  # E_h(pi, 0)
print(f"x_f = {xf:.4f}; mu_f = {mu_f:.4f} t1; mu_x = {mu_x:.4f} t1; band bottom {Es[0]:.4f} t1 at (pi/2, pi/2);"
      f" E(pi,0) - mu_f = {(Eant - mu_f):.3f} t1 = {(Eant - mu_f) * t1:.3f} eV; E(0,0) = {4*t2 + 4*t3:.3f} t1")
fig, ax = plt.subplots(figsize=(4.6, 4.4))
X, Y = KX / np.pi, KY / np.pi
ax.contourf(X, Y, E, levels=[Es[0] - 1, mu_f], colors=["#f4c7a1"])
ax.contour(X, Y, E, levels=[mu_f], colors="k", linewidths=1.6, linestyles="solid")
ax.contour(X, Y, E, levels=[mu_x], colors="k", linewidths=1.0, linestyles="--")
ax.plot([1, 0, -1, 0, 1], [0, 1, 0, -1, 0], ":", color="#555555", lw=1.0)
for (a, b, lab, ha) in ((1, 0, r"$(\pi,0)$", "right"), (0, 1, r"$(0,\pi)$", "left"), (0, 0, r"$(0,0)$", "left")):
    ax.plot(a, b, "o", color="#555555", ms=4); ax.text(a + (0.04 if ha == "left" else -0.04), b + 0.05, lab, ha=ha, fontsize=10)
ax.annotate("node", xy=(0.5, 0.5), xytext=(0.12, 0.86), fontsize=9, color="#7a3e00", arrowprops=dict(arrowstyle="-", color="#7a3e00", lw=0.8))
ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_aspect("equal")
ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.set_yticks([-1, -0.5, 0, 0.5, 1])
ax.set_xlabel(r"$k_x a/\pi$", fontsize=12); ax.set_ylabel(r"$k_y a/\pi$", fontsize=12)
fig.tight_layout()
stem = OUT
fig.savefig(stem + ".pdf"); fig.savefig(stem + ".png", dpi=200); print(stem + ".pdf")
