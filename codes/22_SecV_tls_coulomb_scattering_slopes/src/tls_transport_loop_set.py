#!/usr/bin/env python3
"""tls_transport_loop_set.py <set folder> <ktable.npz> <outdir> [--column exclswitch_tr_all] [--seeds 1-128]

Transport of the itinerant holes from the quantum two-level systems of the loop glass, system by system.

Input (read only):
  set folder   stored lists of one loop set (here LB2: pseudopotential, with the wall term, 200 x 200 Cu, 128 samples):
               s<seed>.mv.info, s<seed>.mvq*.gaps (ih t nS E0 Ep E21 dist Delta bias tls spinonly kL kR pL pR iters),
               s<seed>.mvq*.psi (ih t dx dy P00 P11 P01): the two lowest levels of every localized hole hopping with
               amplitude t among its classical configurations, its spins following.
  ktable.npz   K(R) = Fermi-line average of the squared scattering amplitude of one localized hole times cos(q.R),
               key K_<column> (eV^2), index [Ry + window, Rx + window].

Formulas (k_B = 1):
  hbar/tau_tr - hbar/tau_0 = 2 pi N_F (1/N) sum_s g_s^2 F(E_s/T),  F(x) = x/sinh x
  g_s^2 = sum_ij rho_i rho_j K(r_i - r_j),  rho_i = P01 = psi_1(i) psi_0(i) on the positions i of the hole
  two-site form: g_s^2 = (Delta/E)^2 [K(0) - K(R)]/2
  alpha(T) = d(hbar/tau_tr)/dT
  class of record: moved charge of the hole between the two well states above 0.5.
  ktable.npz is written by rt_tmatrix.py. Authors: see the paper.

Output: one npz with the per-system arrays of every hop, one json with the numbers.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
import argparse, fnmatch, json, math, sys, time
import multiprocessing as mp
import numpy as np

KB = 8.617333262e-5          # eV per K
NF = 4.5                     # per eV per Cu
HOPS = [0.0003, 0.001, 0.003, 0.01, 0.03, 0.061]     # eV

ap = argparse.ArgumentParser()
ap.add_argument("folder"); ap.add_argument("ktable"); ap.add_argument("outdir")
ap.add_argument("--column", default="exclswitch_tr_all")
ap.add_argument("--seeds", default="1-128")
ap.add_argument("--stamp", default=time.strftime("%Y%m%d-%H%M%S"))
args = ap.parse_args()

z = np.load(args.ktable)
KW = int(z["window"])
K = z["K_" + args.column]
K = 0.5 * (K + K.T)

FILES = {}
for n_ in os.listdir(args.folder):
    if len(n_) > 6 and n_[0] == "s" and n_[1:5].isdigit() and n_[5] == ".":
        FILES.setdefault(int(n_[1:5]), []).append(n_)


def sfiles(seed, pattern):
    full = "s%04d.%s" % (seed, pattern)
    return sorted(os.path.join(args.folder, n_) for n_ in FILES.get(seed, []) if fnmatch.fnmatch(n_, full))


def decode(kc):
    dx = np.rint(kc / 100.0)
    return dx.astype(int), (kc - 100 * dx).astype(int)


def load(seed):
    fi = os.path.join(args.folder, "s%04d.mv.info" % seed)
    if not os.path.exists(fi):
        return None
    kv = dict(l.split()[:2] for l in open(fi) if len(l.split()) >= 2)
    L, holes = int(kv["L"]), float(kv["holes"])
    skip = []
    for tg in ("mvqp", "mvqxp"):
        parts = sfiles(seed, tg + "*of*.gaps") + sfiles(seed, tg + "*of*.done")
        if parts:
            npart = int(os.path.basename(parts[0]).split("of")[1].split(".")[0])
            if len(sfiles(seed, "%s*of%d.done" % (tg, npart))) != npart:
                if tg == "mvqp":
                    return None
                skip.append(".mvqxp")
    fl = [f for f in sorted(sfiles(seed, "mv.gaps") + sfiles(seed, "mvq*.gaps"))
          if os.path.getsize(f) > 0 and not any(t in os.path.basename(f) for t in skip)]
    pl = [f for f in sorted(sfiles(seed, "mv.psi") + sfiles(seed, "mvq*.psi"))
          if os.path.getsize(f) > 0 and not any(t in os.path.basename(f) for t in skip)]
    if not fl:
        return None
    A = np.concatenate([np.loadtxt(f, usecols=(0, 1, 4, 7, 8, 11, 12, 15), ndmin=2) for f in fl])   # ih t Ep Delta bias kL kR iters
    P = np.concatenate([np.loadtxt(f, usecols=(0, 1, 2, 3, 4, 5, 6), ndmin=2) for f in pl]) if pl else np.zeros((0, 7))
    out = {}
    for tw in HOPS:
        at = np.abs(A[:, 1] - tw) < 1e-9
        if not at.any():
            continue
        good = A[:, 7] >= 0
        nc = L * L * len(np.unique(A[at & good, 0])) / holes
        a = A[at & (A[:, 2] > 0) & good]
        ps = P[np.abs(P[:, 1] - tw) < 1e-9]
        rows = []
        if len(ps):
            ps = ps[np.argsort(ps[:, 0], kind="stable")]
            ihs, start, cnt = np.unique(ps[:, 0].astype(int), return_index=True, return_counts=True)
            pos = {int(h): (int(s), int(c)) for h, s, c in zip(ihs, start, cnt)}
            for r in range(len(a)):
                ih = int(a[r, 0])
                if ih not in pos:
                    continue
                s, c = pos[ih]
                blk = ps[s:s + c]
                X, Y, RHO = blk[:, 2].astype(int), blk[:, 3].astype(int), blk[:, 6]
                d = blk[:, 4] - blk[:, 5]
                Ax, Ay = (X * d).sum(), (Y * d).sum()
                Bx, By = 2 * (X * RHO).sum(), 2 * (Y * RHO).sum()
                th = 0.25 * math.atan2(2 * (Ax * Bx + Ay * By), (Ax * Ax + Ay * Ay) - (Bx * Bx + By * By))
                c_, s_ = math.cos(th), math.sin(th)
                pL = c_ * c_ * blk[:, 4] + s_ * s_ * blk[:, 5] + 2 * c_ * s_ * RHO
                pR = s_ * s_ * blk[:, 4] + c_ * c_ * blk[:, 5] - 2 * c_ * s_ * RHO
                q = 0.5 * np.abs(pL - pR).sum()
                if not q > 0.5:
                    continue
                DX = X[:, None] - X[None, :]; DY = Y[:, None] - Y[None, :]
                DX = (DX + L // 2) % L - L // 2; DY = (DY + L // 2) % L - L // 2
                g2 = max(float(RHO @ K[np.clip(DY, -KW, KW) + KW, np.clip(DX, -KW, KW) + KW] @ RHO), 0.0)
                kL, kR = a[r, 5], a[r, 6]
                g2two, dist = 0.0, 0.0
                if kL > -9000 and kR > -9000:
                    xl, yl = decode(np.array([kL])); xr, yr = decode(np.array([kR]))
                    dx = int((xr[0] - xl[0] + L // 2) % L - L // 2); dy = int((yr[0] - yl[0] + L // 2) % L - L // 2)
                    dist = math.hypot(dx, dy)
                    if dx or dy:
                        Wr = 0.5 * (K[KW, KW] - K[np.clip(dy, -KW, KW) + KW, np.clip(dx, -KW, KW) + KW])
                        g2two = (a[r, 3] / a[r, 2]) ** 2 * Wr
                rows.append((seed, a[r, 2] / KB, g2, g2two, a[r, 3], a[r, 4], q, dist, c))
        out[tw] = (nc, np.array(rows, float).reshape(-1, 9))
    return seed, out


def F(x):
    x = np.minimum(x, 700.0)
    return x / np.sinh(x)


def dF(x):                                   # T dF/dT = x (x coth x - 1)/sinh x
    x = np.minimum(x, 700.0)
    return x * (x / np.tanh(x) - 1.0) / np.sinh(x)


if __name__ == "__main__":
    t0 = time.perf_counter()
    lo, hi = (int(v) for v in args.seeds.split("-"))
    with mp.get_context("fork").Pool(18) as pool:
        res = [r for r in pool.imap(load, range(lo, hi + 1)) if r is not None]
    seeds = np.array([r[0] for r in res])
    T = np.concatenate([[0.1, 1.0, 10.0], np.linspace(0.05, 12.0, 240)])
    rng = np.random.default_rng(20261126)
    summary = {"stamp": args.stamp, "folder": args.folder, "ktable": args.ktable, "column": args.column, "N_F_per_eV_per_Cu": NF,
               "samples": len(res), "k_B_eV_per_K": KB, "hops": {}}
    arrays = {"seeds": seeds, "T_K": T}
    for tw in HOPS:
        nc = np.array([r[1][tw][0] for r in res if tw in r[1]])
        rows = np.concatenate([r[1][tw][1] for r in res if tw in r[1]])
        sd = np.array([r[0] for r in res if tw in r[1]])
        N = nc.sum()
        E, g2 = rows[:, 1], rows[:, 2]
        band = (E >= 0.1) & (E < 10.0)
        x = E[None, :] / T[:, None]
        rate_K = 2 * math.pi * NF * (F(x) @ g2) / N / KB                     # (hbar/tau_tr - hbar/tau_0)/k_B in K
        alpha = 2 * math.pi * NF * ((dF(x) / T[:, None]) @ g2) / N / KB      # pure number
        n0 = band.sum() / (N * 9.9 * KB)
        g2m = g2[band].mean() if band.any() else 0.0
        a_ph = 0.5 * math.pi ** 3 * NF * n0 * g2m
        # sampling error of alpha(1 K) and of the phenomenological slope: resampling of the samples
        per = np.zeros((len(sd), 3))                                        # per sample: sum g2 dF at 1 K, count in band, sum g2 in band
        idx = {int(s): i for i, s in enumerate(sd)}
        si = np.array([idx[int(s)] for s in rows[:, 0]], int) if len(rows) else np.zeros(0, int)
        np.add.at(per[:, 0], si, g2 * dF(E / 1.0))
        np.add.at(per[:, 1], si, band.astype(float))
        np.add.at(per[:, 2], si, g2 * band)
        draws = rng.integers(0, len(sd), size=(2000, len(sd)))
        bN = nc[draws].sum(axis=1)
        b_alpha = 2 * math.pi * NF * per[draws, 0].sum(axis=1) / bN / KB
        b_n0 = per[draws, 1].sum(axis=1) / (bN * 9.9 * KB)
        b_g2 = per[draws, 2].sum(axis=1) / np.maximum(per[draws, 1].sum(axis=1), 1)
        key = "%g" % tw
        summary["hops"][key] = {
            "hop_eV": tw, "N_Cu_total": float(N), "systems_listed_class_of_record": int(len(rows)),
            "systems_0.1_to_10_K": int(band.sum()), "n0_counted_per_eV_per_Cu": float(n0), "n0_error": float(b_n0.std()),
            "g_rms_meV_in_window": float(1e3 * math.sqrt(g2m)), "g_rms_error_meV": float(1e3 * np.sqrt(b_g2).std()),
            "g_rms_two_site_form_meV": float(1e3 * math.sqrt(rows[band, 3].mean())) if band.any() else 0.0,
            "mean_(Delta/E)^2_in_window": float(((rows[band, 4] / (E[band] * KB)) ** 2).mean()) if band.any() else 0.0,
            "alpha_exact_sum_at_0.1_1_10_K": [float(v) for v in alpha[:3]], "alpha_1K_error": float(b_alpha.std()),
            "alpha_phenomenological_(pi^3/2)N_F_n0_g2": float(a_ph),
            "rate_K_at_0.1_1_10_K": [float(v) for v in rate_K[:3]],
        }
        arrays["sys_%s" % key] = rows                 # seed, E (K), g2 (eV^2), g2 two-site form, Delta (eV), bias (eV), moved charge, distance, sites
        arrays["nc_%s" % key] = nc
        arrays["sd_%s" % key] = sd
        arrays["rate_K_%s" % key] = rate_K
        arrays["alpha_%s" % key] = alpha
    summary["seconds"] = time.perf_counter() - t0
    oz = os.path.join(args.outdir, "tls_transport_LB2_%s.npz" % args.stamp)
    oj = os.path.join(args.outdir, "tls_transport_LB2_%s.json" % args.stamp)
    if os.path.exists(oz) or os.path.exists(oj):
        sys.exit("output exists")
    np.savez_compressed(oz + ".tmp.npz", **arrays); os.replace(oz + ".tmp.npz", oz)
    with open(oj + ".tmp", "w") as fh:
        json.dump(summary, fh, indent=1)
    os.replace(oj + ".tmp", oj)
    for k, v in summary["hops"].items():
        print(k, v["systems_0.1_to_10_K"], "n0 %.4f" % v["n0_counted_per_eV_per_Cu"], "g_rms %.2f meV" % v["g_rms_meV_in_window"],
              "alpha(0.1,1,10 K)", ["%.5f" % a for a in v["alpha_exact_sum_at_0.1_1_10_K"]], "+- %.5f" % v["alpha_1K_error"],
              "pheno %.5f" % v["alpha_phenomenological_(pi^3/2)N_F_n0_g2"])
    print("seconds %.1f" % summary["seconds"], oz)
