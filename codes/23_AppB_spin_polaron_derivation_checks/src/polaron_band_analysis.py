"""Analysis of the spin-polaron band: assembles E(k) from the runs of polaron_scba.py on shifted L x L grids into a fine
mesh, then velocity field v(k) = |grad E| (central differences), coherence mask, one-magnon emission test, doping
enclosed by constant-energy contours. Units t1 = 1, a = 1, hbar = 1.

The reference velocity is c = sqrt(2) J for the value of J given on the command line (key c_LSW of the output). Called
with J equal to the exchange constant, c is the spin-wave velocity of linear spin-wave theory. Called with 1.1728 J,
c is 1.6586 J a/hbar, the spin-wave velocity of Jiang and Wiese, Phys. Rev. B 83, 155120 (2011).

Inputs:  the files PREFIX_s{sx}_{sy}.npz written by polaron_scba.py, with sx, sy in {0, 1/NSUB, ...}
Outputs: ../output/numerics_scba_analysis_20261015-005500_<OUTTAG>.json, .npz and .png
Usage:   python3 src/polaron_band_analysis.py PREFIX L NSUB J OUTTAG      (from the folder that holds src/)
Authors: see the paper.
"""
import os, sys, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STAMP = "20261015-005500"
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "output"); os.makedirs(OUT, exist_ok=True)


def fmt(s):
    return f"{s:g}" if s != 0 else "0"


def assemble(prefix, L, nsub):
    M = L * nsub
    keys = ["E_peak", "E_root", "Z_root", "Z_lor", "Gam", "dem"]
    F = {k: np.full((M, M), np.nan) for k in keys}
    for a in range(nsub):
        for b in range(nsub):
            sx, sy = a / nsub, b / nsub
            d = np.load(f"{prefix}_s{fmt(sx)}_{fmt(sy)}.npz")
            ix = np.repeat(np.arange(L), L)
            iy = np.tile(np.arange(L), L)
            for k in keys:
                F[k][nsub * ix + a, nsub * iy + b] = d[k]
    k = 2 * np.pi * np.arange(M) / M
    return k, F


def main():
    prefix, L, nsub, J, tag = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    k, F = assemble(prefix, L, nsub)
    M = len(k)
    h = k[1] - k[0]
    E = F["E_peak"]
    Emin = np.nanmin(E)
    i0 = np.unravel_index(np.nanargmin(E), E.shape)
    gx = (np.roll(E, -1, 0) - np.roll(E, 1, 0)) / (2 * h)
    gy = (np.roll(E, -1, 1) - np.roll(E, 1, 1)) / (2 * h)
    v = np.hypot(gx, gy)
    # coherent quasiparticle: peak and root agree, Lorentzian weight agrees with residue
    coh = (np.abs(F["E_root"] - E) < 3e-3) & (np.abs(F["Z_lor"] / F["Z_root"] - 1) < 0.1) & np.isfinite(F["Gam"])
    c = np.sqrt(2) * J
    out = dict(stamp=STAMP, tag=tag, prefix=os.path.basename(prefix), L=L, nsub=nsub, mesh=M, J=J, c_LSW=c, c_x1p18=1.18 * c,
               E_min=float(Emin), k_min=(float(k[i0[0]]), float(k[i0[1]])),
               Z_root_at_min=float(F["Z_root"][i0]), E_max_peak=float(np.nanmax(E)),
               frac_coherent=float(np.mean(coh)))
    rows = []
    for eps in (0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.7):
        sel = (E - Emin <= eps)
        selc = sel & coh
        x = float(np.mean(E - Emin <= eps))               # holes per site enclosed (one state per k of the full zone)
        vm = float(np.nanmax(v[sel]))
        vmc = float(np.nanmax(v[selc])) if selc.any() else np.nan
        em = bool(np.any(F["dem"][sel] < 0))
        rows.append(dict(eps=eps, x_enclosed=x, v_max=vm, v_max_coherent=vmc, v_over_c=vm / c, emission_on_grid=em,
                         min_Z_root=float(np.nanmin(F["Z_root"][sel]))))
    out["windows"] = rows
    jv = np.unravel_index(np.nanargmax(np.where(coh, v, np.nan)), v.shape)
    out["v_max_coherent_zone"] = float(v[jv])
    out["k_at_v_max_coherent"] = (float(k[jv[0]]), float(k[jv[1]]))
    out["E_minus_Emin_at_v_max_coherent"] = float(E[jv] - Emin)
    out["Z_at_v_max_coherent"] = float(F["Z_root"][jv])
    out["v_max_all"] = float(np.nanmax(v))
    jall = np.unravel_index(np.nanargmax(v), v.shape)
    out["k_at_v_max_all"] = (float(k[jall[0]]), float(k[jall[1]]))
    out["E_minus_Emin_at_v_max_all"] = float(E[jall] - Emin)
    em = F["dem"] < 0
    out["E_minus_Emin_lowest_emitting_grid"] = float(np.nanmin(E[em]) - Emin) if em.any() else None
    # where v first exceeds c (lowest energy above the minimum among points with v > c)
    for name, cc in (("c_LSW", c), ("c_x1p18", 1.18 * c)):
        sel = (v > cc) & coh
        out[f"E_minus_Emin_lowest_with_v_gt_{name}"] = float(np.nanmin(E[sel]) - Emin) if sel.any() else None
        if sel.any():
            out[f"x_enclosed_below_first_v_gt_{name}"] = float(np.mean(E - Emin < np.nanmin(E[sel]) - Emin))
    # symmetry lines
    def line(pts):
        res = []
        for (i, j) in pts:
            i %= M; j %= M
            res.append((float(k[i]), float(k[j]), float(E[i, j]), float(F["Z_root"][i, j]), float(v[i, j]), bool(coh[i, j])))
        return res
    q = M // 4
    out["diag_pi2_to_0"] = line([(q - n, q - n) for n in range(q + 1)])
    out["pi2_to_pi0"] = line([(q + n, q - n) for n in range(q + 1)])
    out["pi0_to_00"] = line([(2 * q - n, 0) for n in range(2 * q + 1)])
    fn = os.path.join(OUT, f"numerics_scba_analysis_{STAMP}_{tag}")
    with open(fn + ".json.tmp", "w") as fh:
        json.dump(out, fh, indent=1)
    os.replace(fn + ".json.tmp", fn + ".json")
    np.savez(fn + ".tmp.npz", k=k, v=v, coh=coh, **F)
    os.replace(fn + ".tmp.npz", fn + ".npz")

    plt.rcParams.update({"font.size": 15, "axes.labelsize": 17, "legend.fontsize": 12})
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.6))
    ext = [0, 2, 0, 2]
    im = ax[0].imshow((E - Emin).T, origin="lower", extent=ext, cmap="viridis")
    ax[0].contour(k / np.pi, k / np.pi, (E - Emin).T, levels=[0.05, 0.1, 0.2, 0.3], colors="w", linewidths=0.8)
    plt.colorbar(im, ax=ax[0], label=r"$E(k)-E_{min}$ / $t_1$")
    ax[0].set_xlabel(r"$k_x/\pi$"); ax[0].set_ylabel(r"$k_y/\pi$")
    im = ax[1].imshow((v / c).T, origin="lower", extent=ext, cmap="magma", vmax=1.4)
    ax[1].contour(k / np.pi, k / np.pi, (v / c).T, levels=[1.0, 1.18], colors=["c", "w"], linewidths=1.0)
    ax[1].contour(k / np.pi, k / np.pi, coh.T.astype(float), levels=[0.5], colors="r", linewidths=0.8)
    plt.colorbar(im, ax=ax[1], label=r"$|\nabla E|/\hbar c_{LSW}$")
    ax[1].set_xlabel(r"$k_x/\pi$"); ax[1].set_title("cyan: v = c, white: v = 1.18 c, red: coherence edge", fontsize=11)
    d = np.array([r[2] for r in out["diag_pi2_to_0"]]) - Emin
    dv = np.array([r[4] for r in out["diag_pi2_to_0"]]) / c
    s = np.sqrt(2) * (np.pi / 2 - np.array([r[0] for r in out["diag_pi2_to_0"]]))
    ax[2].plot(s, d, "C0", label=r"$E-E_{min}$ ($t_1$), $(\pi/2,\pi/2)\to(0,0)$")
    ax[2].plot(s, dv, "C3", label=r"$v/c_{LSW}$")
    ax[2].axhline(1.0, color="C3", ls=":", lw=0.8)
    ax[2].axhline(1.18, color="C3", ls="--", lw=0.8)
    ax[2].set_xlabel(r"distance from $(\pi/2,\pi/2)$ along the diagonal")
    ax[2].legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(fn + ".tmp.png", dpi=110)
    os.replace(fn + ".tmp.png", fn + ".png")
    print(json.dumps({kk: out[kk] for kk in out if kk not in ("diag_pi2_to_0", "pi2_to_pi0", "pi0_to_00", "windows")}, indent=0))
    for r in rows:
        print(r)
    print("diagonal (pi/2,pi/2)->(0,0): kx/pi, E-Emin, Z, v/c, coherent")
    for r in out["diag_pi2_to_0"]:
        print(f"  {r[0]/np.pi:.4f}  {r[2]-Emin:.4f}  {r[3]:.4f}  {r[4]/c:.3f}  {r[5]}")


if __name__ == "__main__":
    main()
