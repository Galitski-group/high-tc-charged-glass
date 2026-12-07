#!/usr/bin/env python
"""coul_cool.py: cooling and quench of the stripe glass with the Coulomb terms alone (sets WN1, WN1m).

Model:  E = (1/2) sum_{i != j} h_i h_j U_ij - sum_{i,l} h_i Us_il
    h_i = 0, 1: hole on wall site i;  l: Sr ions;  U_ij, Us_il from the table file (eV, e^2/kappa included).
    Eq. (Ecl) of the paper without its wall term (lam = 0). L/4 fixed straight walls of L sites, four lattice constants
    apart; every wall starts with nu0 L = 0.42 L holes at random sites; the number of holes is fixed.

Procedure: that of sw_cool.py (the cooling program of the stripe glass with the wall term), whose routines cool(),
finish(), run_sample(), _work(), summarize() are used unedited (imported from the folder
06_Fig7_SecIVA_stripe_glass_annealing/src through the path lines of coul_run.py) with lam = 0:
    mode 0: Metropolis cooling, one sweep = one attempted move per hole, moves = hops by 1, 2, 3 sites along the wall
            and hops to either neighbouring wall with a shift of up to 3 sites; T_MC lowered geometrically from T0 to
            T1 over NSWEEPS sweeps; then the quench (every hole takes its first energy-lowering move until none is left);
    mode 1: in addition, in half of the attempts and in the quench, a hole may go to ANY empty wall site.
Output files and their contents: FORMAT.md of the stripe programs (sNNNN.npz, sNNNN.done, summary.npz, set.json).

Why this driver exists beside sw_cool.main(): main() compiles by running one sample on a 24 x 24 corner cut of the
table, which is not periodic; with the switch table the quench of that sample never ends. Here the small table for
the compilation is folded by minimum image (periodic, U(R) = U(-R)).

usage: python coul_cool.py --table tables.bin --out <set folder> [--mode 0] [--nsweeps 26073] [--T0 0.33] [--T1 1e-4]
                           [--nsamp 128] [--seed0 1] [--cores 128]
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import argparse
import json
import multiprocessing as mp
import socket
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import coul_run

STAMP = "coul_cool 20261126-0140 (lam = 0)"


def folded(tab, Ls):
    """Periodic Ls x Ls table from the big one: entry at the minimum-image displacement of the small lattice."""
    idx = np.array([d if d <= Ls // 2 else d - Ls for d in range(Ls)]) % tab["L"]
    return dict(L=Ls, Uh=np.ascontiguousarray(tab["Uh"][np.ix_(idx, idx)]), Us=np.ascontiguousarray(tab["Us"][np.ix_(idx, idx)]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", type=int, default=0)
    ap.add_argument("--nsweeps", type=int, default=26073)
    ap.add_argument("--nsamp", type=int, default=128)
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--T0", type=float, default=0.33)
    ap.add_argument("--T1", type=float, default=1e-4)
    a = ap.parse_args()
    t0 = time.time()
    sw, dc = coul_run.switch_off_wall_term()
    import sw_cool
    tab = sw.load_tables(a.table)
    geo = sw.Geometry(tab)
    if geo.c2 != 0.0 or sw.LAM != 0.0:
        sys.exit("wall term not switched off")
    L = geo.L
    os.makedirs(a.out, exist_ok=True)
    opts = dict(L=L, mode=a.mode, nsweeps=a.nsweeps, T0=a.T0, T1=a.T1, table=tab["name"], table_md5=tab["md5"],
                lam=sw.LAM, nu0=sw.NU0, xdop=sw.XDOP, program=STAMP, cooling=sw_cool.STAMP, core=sw.STAMP,
                model="Coulomb terms alone (no wall term)")
    sj = os.path.join(a.out, "set.json")
    if os.path.exists(sj):
        old = json.load(open(sj))
        for k in ("L", "mode", "nsweeps", "T0", "T1", "table_md5", "lam"):
            if old.get(k) != opts[k]:
                sys.exit("set folder holds a set with other options (%s: %s against %s): %s" % (k, old.get(k), opts[k], a.out))
    else:
        tmp = sj + ".tmp"
        with open(tmp, "w") as f:
            json.dump(dict(opts, seed0=a.seed0, nsamp=a.nsamp), f, indent=1)
        os.replace(tmp, sj)
    meta = ["%s=%s" % (k, v) for k, v in opts.items()] + ["host=%s" % socket.gethostname(), "EC=%.8f" % sw.EC]
    print("%s, %s, %s; numpy %s; table %s md5 %s; L = %d; lam = %g eV" %
          (STAMP, sw_cool.STAMP, sw.STAMP, np.__version__, tab["name"], tab["md5"], L, sw.LAM))
    print("U_h along the wall, meV: " + "  ".join("n=%d: %.4f" % (n, 1e3 * geo.K[0, n]) for n in (1, 2, 3, 4, 5, 6, 8)))
    print("U_h across walls (4 a): %.4f meV; Sr at the nearest and next plaquette centre: %.3f, %.3f meV; sum of U_h along "
          "one wall %.4f eV" % (1e3 * geo.K[1, 0], 1e3 * tab["Us"][0, 0], 1e3 * tab["Us"][0, 2], geo.K[0, :].sum()))
    print("table symmetry violations, eV: %s" % sw.table_symmetry(tab))
    seeds = [a.seed0 + n for n in range(a.nsamp)]
    todo = [s for s in seeds if not os.path.exists(os.path.join(a.out, "s%04d.done" % s))]
    gs = sw.Geometry(folded(tab, 24))
    sw_cool.run_sample(12345, a.mode, 2, a.T0, a.T1, gs, sw.LAM, sw.NU0, sw.XDOP)
    print("tables and compilation %.1f s; mode %d, sweeps %d, T0 %g eV, T1 %g eV, samples %d (to do %d), cores %d" %
          (time.time() - t0, a.mode, a.nsweeps, a.T0, a.T1, a.nsamp, len(todo), a.cores))
    sys.stdout.flush()
    sw_cool._G["args"] = a
    sw_cool._G["geo"] = geo
    sw_cool._G["meta"] = meta
    t1 = time.time()
    if todo:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=min(a.cores, len(todo))) as pool:
            n = 0
            for r in pool.imap_unordered(sw_cool._work, todo):
                n += 1
                if n % max(1, a.cores // 8) == 0 or n == len(todo) or n == 1:
                    print("[%d/%d] wall %.0fs  seed %d: cooling %.1f s, total %.1f s, accepted share at the start %.4f" %
                          (n, len(todo), time.time() - t1, r[0], r[1][18], r[1][19], r[5][3]))
                    sys.stdout.flush()
    sw_cool.summarize(a.out, seeds, L)
    # holes per wall and energy parts (the wall part must be exactly 0)
    nws, parts = [], []
    for s in seeds:
        p = os.path.join(a.out, "s%04d.npz" % s)
        if os.path.exists(os.path.join(a.out, "s%04d.done" % s)):
            z = np.load(p)
            nws.append(z["Nw"])
            parts.append(z["Eparts"])
    if nws:
        nws = np.array(nws, dtype=float)
        parts = np.array(parts)
        print("holes per wall after the quench: mean %.3f, standard deviation %.3f (over %d walls of %d samples), min %d, "
              "max %d; filling N_w/L: mean %.4f, standard deviation %.4f" %
              (nws.mean(), nws.std(), nws.size, nws.shape[0], nws.min(), nws.max(), nws.mean() / L, nws.std() / L))
        print("energy parts per sample, eV: hole-hole %.4f, hole-Sr %.4f, wall part %.3e (largest size)" %
              (parts[:, 0].mean(), parts[:, 1].mean(), np.abs(parts[:, 2]).max()))
    print("set %s done; total wall %.0f s" % (a.out, time.time() - t0))


if __name__ == "__main__":
    main()
