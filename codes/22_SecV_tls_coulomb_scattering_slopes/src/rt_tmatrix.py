#!/usr/bin/env python3
"""rt_tmatrix.py <tables npz> <outdir> [--keys switch:Uh,tf:Uh_tf] [--M 500] [--MG 4000] [--eta 0.4e-3] [--rc 12] [--stamp S]

Coupling tables K(R) to all orders: an itinerant hole cannot enter the site of a localized hole. The
scattering of an itinerant hole by ONE localized hole is computed to all orders in the site potential

    u(R) = U_0 -> infinity at R = 0 (the excluded site),   u(R) = U_h(R) of the table on the other sites (|R| <= rc),

    T = (1 - u G_0)^(-1) u,     G_0(R, R') = (1/N) sum_k exp(i k.(R - R')) / (E_F - E_h(k) + i eta),

    tau(k, k') = sum_{R, R'} exp(-i k'.R) T(R, R') exp(i k.R')     (= N <k'|T|k>, eV; first order: tau = V(q)).

Exclusion alone: tau = t = -1/G_loc(E_F), G_loc = G_0(0, 0), Im G_loc = -pi N_F(band); |t| <= 1/(pi N_F): the unitary limit.
A localized hole moved by R: T_B(k, k') = exp(-i q.R) T_A(k, k'), q = k' - k, so the coupling keeps the form of the
first-order formulas with V(q)^2 replaced by |tau(k, k')|^2:

    K(R) = << |tau(k, k')|^2 cos(q.R) >>,   g^2 = [K(0) - K(R)]/2 for one hole moved by R with full weight,
    g_s^2 = sum_ij rho_i rho_j K(r_i - r_j) in general (each localized hole scatters by itself; scattering paths that
    visit two localized holes are left out).

Variants written (names of the tables K_<name>_<variant>, read by rt_set_v6.py and tls_transport_loop_set.py):
    excl            exclusion alone (U_h = 0)
    excl<pot>       exclusion and the table <pot> together, all orders
    <pot>T          the table alone to all orders (the site R = 0 open with u = 0): shows what unitarity does to the first order
    <pot>B          first order with the same sites (a check of the first order)
Checks printed: Im G_loc against -pi N_F of the band; optical theorem Im tau(k, k) = -pi N_F << |tau(k, k')|^2 >>_k'.
Cost: one Fourier transform of MG x MG, one inversion of n x n (n = sites within rc, 441 for rc = 12), tau on the pairs of
the line in chunks; seconds at M = 500.
"""
import argparse
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

PI = math.pi
T1 = 0.43
T2, T3 = -0.17 * T1, 0.10 * T1

ap = argparse.ArgumentParser()
ap.add_argument("tables")
ap.add_argument("outdir")
ap.add_argument("--keys", default="switch:Uh,tf:Uh_tf")
ap.add_argument("--M", type=int, default=500)
ap.add_argument("--MG", type=int, default=4000)
ap.add_argument("--eta", type=float, default=0.4e-3)
ap.add_argument("--smear", type=float, default=0.4e-3)
ap.add_argument("--nsig", type=float, default=3.0)
ap.add_argument("--xf", type=float, default=0.075)
ap.add_argument("--rc", type=float, default=12.0)
ap.add_argument("--U0", type=float, default=1.0e4)
ap.add_argument("--window", type=int, default=100)
ap.add_argument("--stamp", default=None)
args = ap.parse_args()
STAMP = args.stamp or time.strftime("%Y%m%d-%H%M%S")
OUTZ = os.path.join(args.outdir, "ktable_T_" + STAMP + ".npz")
OUTJ = OUTZ[:-4] + ".json"
if os.path.exists(OUTZ) or os.path.exists(OUTJ):
    sys.exit("output exists; use another stamp")
t0 = time.perf_counter()
M, MG, W = args.M, args.MG, args.window


def band(kx, ky):
    return 4 * T2 * np.cos(kx) * np.cos(ky) + 2 * T3 * (np.cos(2 * kx) + np.cos(2 * ky))


# ---- Fermi energy and lattice Green function on the MG grid ---------------------------------------------------------
kg = 2 * PI * np.arange(MG) / MG
Eg = band(kg[None, :], kg[:, None])
Es = np.sort(Eg.ravel())
nfill = int(round(args.xf * MG * MG))
mu = 0.5 * (Es[nfill - 1] + Es[nfill])
emin = Es[0]
del Es
G0 = np.fft.fft2(1.0 / (mu - Eg + 1j * args.eta)) / (MG * MG)     # G0[Ry, Rx]
gloc = complex(G0[0, 0])
del Eg

# ---- sites of the potential -----------------------------------------------------------------------------------------
r = int(math.floor(args.rc))
xs, ys = np.meshgrid(np.arange(-r, r + 1), np.arange(-r, r + 1), indexing="xy")
m = xs ** 2 + ys ** 2 <= args.rc ** 2
xs, ys = xs[m], ys[m]
n = len(xs)
i0 = int(np.nonzero((xs == 0) & (ys == 0))[0][0])
Gm = G0[(ys[:, None] - ys[None, :]) % MG, (xs[:, None] - xs[None, :]) % MG]     # n x n
z = np.load(args.tables)
UTAB = {}
for item in args.keys.split(","):
    name, key = item.split(":")
    U = z[key]
    L = U.shape[0]
    UTAB[name] = U[ys % L, xs % L].copy()
    UTAB[name][i0] = 0.0


def tmat(u):
    return np.linalg.solve(np.eye(n) - u[:, None] * Gm, np.diag(u).astype(complex))


CASES = {}
u = np.zeros(n)
u[i0] = args.U0
CASES["excl"] = ("T", tmat(u))
for name, ut in UTAB.items():
    u = ut.copy()
    u[i0] = args.U0
    CASES["excl" + name] = ("T", tmat(u))
    CASES[name + "T"] = ("T", tmat(ut))
    CASES[name + "B"] = ("B", np.diag(ut).astype(complex))

# ---- Fermi line on the M grid ---------------------------------------------------------------------------------------
ix = np.arange(M)
k = 2 * PI * ix / M
ky, kx = np.meshgrid(k, k, indexing="ij")
E = band(kx, ky)
vx = -4 * T2 * np.sin(kx) * np.cos(ky) - 4 * T3 * np.sin(2 * kx)
vy = -4 * T2 * np.cos(kx) * np.sin(ky) - 4 * T3 * np.sin(2 * ky)
wgt = np.exp(-0.5 * ((E - mu) / args.smear) ** 2) / (args.smear * math.sqrt(2 * PI))
sel = np.abs(E - mu) < args.nsig * args.smear
iy_s, ix_s = np.nonzero(sel)
w, vxs, vys = wgt[sel], vx[sel], vy[sel]
pocket = (iy_s >= M // 2).astype(int) * 2 + (ix_s >= M // 2).astype(int)
npts = len(w)
Wt = w.sum()
vx2, vy2 = (w * vxs * vxs).sum() / Wt, (w * vys * vys).sum() / Wt
nf_band = float(wgt.mean())
A = np.exp(1j * (k[ix_s][:, None] * xs[None, :] + k[iy_s][:, None] * ys[None, :]))     # [npts, n]

R = np.arange(-W, W + 1)
save, summ = {}, {}
SHIFTS = {"axis_1": (1, 0), "diagonal_11": (1, 1), "axis_2": (2, 0), "knight_21": (2, 1), "axis_3": (3, 0), "axis_4": (4, 0)}
chunk = 256
for cname, (ctype, Tm) in CASES.items():
    G = {v: np.zeros(M * M) for v in ("plain_all", "plain_in", "tr_all", "tr_in")}
    TA_ = Tm @ A.T                                              # [n, npts]: sum_R' T(R, R') exp(i k.R')
    fwd_im, fwd_abs2 = 0.0, 0.0
    for s0 in range(0, npts, chunk):
        sl = slice(s0, s0 + chunk)
        tau = np.conj(A[sl]) @ TA_                              # [chunk (k'), npts (k)]
        t2 = tau.real ** 2 + tau.imag ** 2
        dy = (iy_s[sl, None] - iy_s[None, :]) % M
        dx = (ix_s[sl, None] - ix_s[None, :]) % M
        ww = w[sl, None] * w[None, :]
        tr = 0.5 * ((vxs[sl, None] - vxs[None, :]) ** 2 / (2 * vx2) + (vys[sl, None] - vys[None, :]) ** 2 / (2 * vy2))
        same = pocket[sl, None] == pocket[None, :]
        flat = (dy * M + dx).ravel()
        a = (ww * t2).ravel()
        G["plain_all"] += np.bincount(flat, weights=a, minlength=M * M)
        G["plain_in"] += np.bincount(flat, weights=(ww * t2 * same).ravel(), minlength=M * M)
        G["tr_all"] += np.bincount(flat, weights=(ww * t2 * tr).ravel(), minlength=M * M)
        G["tr_in"] += np.bincount(flat, weights=(ww * t2 * tr * same).ravel(), minlength=M * M)
        idx = np.arange(s0, min(s0 + chunk, npts))
        fwd_im += float((w[idx] * tau[idx - s0, idx].imag).sum())
        fwd_abs2 += float(a.sum())
    d = {"kind": "all orders" if ctype == "T" else "first order",
         "optical_theorem_lhs_Im_tau_forward_meV": 1e3 * fwd_im / Wt,
         "optical_theorem_rhs_minus_pi_NF_mean_tau2_meV": -1e3 * PI * nf_band * fwd_abs2 / (Wt * Wt)}
    for v in G:
        F = np.real(np.fft.fft2(G[v].reshape(M, M) / (Wt * Wt)))
        Kt = F[np.ix_(R % M, R % M)]
        save["K_" + cname + "_" + v] = Kt
        if v == "plain_all":
            d["rms_tau_over_pairs_meV"] = float(1e3 * math.sqrt(max(Kt[W, W], 0.0)))
        for sn, (rx, ry) in SHIFTS.items():
            g2 = 0.5 * (Kt[W, W] - 0.5 * (Kt[W + ry, W + rx] + Kt[W + rx, W + ry]))
            d["g_meV_" + v + "_" + sn] = float(1e3 * math.sqrt(max(g2, 0.0)))
            d["g2_eV2_" + v + "_" + sn] = float(g2)
    for var in ("plain", "tr"):
        for sn in SHIFTS:
            a, b = d["g2_eV2_" + var + "_all_" + sn], d["g2_eV2_" + var + "_in_" + sn]
            d["share_within_one_pocket_" + var + "_" + sn] = float(b / a) if a > 0 else None
            d["g_meV_" + var + "_out_" + sn] = float(1e3 * math.sqrt(max(a - b, 0.0)))
    summ[cname] = d

tval = -1.0 / gloc
res = {"stamp": STAMP, "status": "not yet confirmed", "tables": os.path.abspath(args.tables), "keys": args.keys, "M": M, "MG": MG,
       "eta_eV": args.eta, "smear_eV": args.smear, "rc_sites": args.rc, "sites_of_the_potential": int(n), "U0_eV": args.U0,
       "E_F_above_band_bottom_meV": float(1e3 * (mu - emin)), "points_on_the_line": int(npts), "N_F_band_per_eV_per_Cu": nf_band,
       "G_loc_per_eV": [gloc.real, gloc.imag], "minus_pi_N_F_band_per_eV": -PI * nf_band,
       "t_exclusion_meV": [1e3 * tval.real, 1e3 * tval.imag], "abs_t_exclusion_meV": 1e3 * abs(tval),
       "unitary_limit_1_over_pi_NF_band_meV": 1e3 / (PI * nf_band), "unitary_limit_1_over_pi_4.5_meV": 1e3 / (PI * 4.5),
       "cases": summ, "seconds": time.perf_counter() - t0}
tmpz = OUTZ[:-4] + ".tmp.npz"
np.savez_compressed(tmpz, window=W, M=M, xf=args.xf, **save)
os.replace(tmpz, OUTZ)
with open(OUTJ + ".tmp", "w") as fh:
    json.dump(res, fh, indent=1)
os.replace(OUTJ + ".tmp", OUTJ)
print("E_F %.2f meV; %d points; N_F band %.3f; G_loc = %.3f %+.3f i per eV (-pi N_F = %.3f); t = -1/G_loc = %.2f %+.2f i meV, |t| = %.2f meV; unitary limit %.2f meV; %d sites"
      % (res["E_F_above_band_bottom_meV"], npts, nf_band, gloc.real, gloc.imag, -PI * nf_band, 1e3 * tval.real, 1e3 * tval.imag, 1e3 * abs(tval), 1e3 / (PI * nf_band), n))
print("case         kind         rms|tau|  | one site along an axis g [meV]: plain all, tr all, tr within, tr between | (1,1) tr | (2,0) tr | optical theorem lhs, rhs [meV]")
for cname, d in summ.items():
    print("%-12s %-11s %8.2f | %7.2f %7.2f %7.2f %7.2f | %7.2f | %7.2f | %8.3f %8.3f" % (
        cname, d["kind"], d["rms_tau_over_pairs_meV"], d["g_meV_plain_all_axis_1"], d["g_meV_tr_all_axis_1"], d["g_meV_tr_in_axis_1"],
        d["g_meV_tr_out_axis_1"], d["g_meV_tr_all_diagonal_11"], d["g_meV_tr_all_axis_2"],
        d["optical_theorem_lhs_Im_tau_forward_meV"], d["optical_theorem_rhs_minus_pi_NF_mean_tau2_meV"]))
print("wrote %s; %.1f s" % (OUTZ, res["seconds"]))
