#!/usr/bin/env python
"""multi_devstate.py: random start and quench only, without cooling. Module of multi_quench.py and program for timing tests.

Purpose
    multi_quench.py imports the function quench of this file to prepare a small quenched state on which its routines
    are compiled. Run as a program, this file writes states for timing tests of multi_moves.py. These states are not
    results: no number of the paper comes from them.

Random start of sw_core.make_sample, then the quench of the paper with the 20 moves (each hole takes its first move
that lowers the energy, until none does). No cooling. Files sNNNN.npz with the keys of FORMAT.md that multi_moves.py
reads (L, nw, seed, mode, sr, occ, pos, Nw, V, E) and a key meta that says what the file is.

Usage     python3 src/stripes/multi_devstate.py --table tables.bin --out <folder> [--nsamp 16] [--seed0 1] [--cores 16]

Inputs    --table: a table file of 07_Fig8_SecIVA_coulomb_pseudopotential.  Outputs   sNNNN.npz in --out.
Needs     numpy, numba. sw_core.py is imported from ../../../06_Fig7_SecIVA_stripe_glass_annealing/src (path line below).
In comments and output strings of this file the word "draft" means the paper.
Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import argparse
import multiprocessing as mp
import sys
import time

import numpy as np
from numba import njit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# sw_core.py (core of the cooling program) is published once, in the folder 06_Fig7_SecIVA_stripe_glass_annealing of the folder codes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "06_Fig7_SecIVA_stripe_glass_annealing", "src"))
import sw_core as sw

G = {}


@njit(cache=False)
def quench(pos, occ, V, K, L, nw, Nw, c2, n0, mdw, mdy, maxpass):
    nq = 0
    npass = 0
    changed = True
    while changed and npass < maxpass:
        changed = False
        npass += 1
        for h in range(pos.size):
            i = pos[h]
            for m in range(20):
                j = sw.target(i, m, L, nw, mdw, mdy)
                if occ[j] == 1:
                    continue
                if sw.d_move(i, j, V, K, L, nw, Nw, c2, n0) < -1e-12:
                    sw.apply_move(h, i, j, V, K, L, nw, Nw, occ, pos)
                    changed = True
                    nq += 1
                    break
    return nq, npass, changed


def one(job):
    seed, out = job
    geo = G["geo"]
    t = time.time()
    sr, pos, occ, Nw = sw.make_sample(seed, geo.L, sw.NU0, sw.XDOP)
    Vsr = sw.sr_potential(geo, sr)
    V = sw.potential(geo, Vsr, pos)
    nq, npass, changed = quench(pos, occ, V, geo.K, geo.L, geo.nw, Nw, geo.c2, geo.n0, sw.MDW, sw.MDY, 100000)
    V = sw.potential(geo, Vsr, pos)
    E, parts = sw.energy(geo, Vsr, V, pos, Nw)
    sw.save_state(os.path.join(out, "s%04d.npz" % seed), L=geo.L, nw=geo.nw, seed=seed, mode=0, sr=sr.astype(np.int32),
                  occ=occ.reshape(geo.nw, geo.L), pos=pos.astype(np.int32), Nw=Nw.astype(np.int32), V=V.reshape(geo.nw, geo.L),
                  E=E, meta=np.array(["development state: random start and quench only, no cooling; for timing tests",
                                      "table=" + G["tab"]["name"], "md5=" + G["tab"]["md5"], "quench_moves=%d" % nq,
                                      "quench_passes=%d" % npass, "not_converged=%d" % int(changed)]))
    return seed, nq, npass, int(changed), time.time() - t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nsamp", type=int, default=16)
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    a = ap.parse_args()
    tab = sw.load_tables(a.table)
    geo = sw.Geometry(tab)
    G.update(tab=tab, geo=geo)
    print("table symmetry violations, eV: %s" % sw.table_symmetry(tab))
    os.makedirs(a.out, exist_ok=True)
    pos = np.array([0], dtype=np.int64)          # compile on one hole of the real lattice: nothing moves twice
    occ = np.zeros(geo.nsite, np.int8)
    occ[0] = 1
    Nw = np.zeros(geo.nw, np.int64)
    Nw[0] = 1
    quench(pos, occ, np.zeros(geo.nsite), geo.K, geo.L, geo.nw, Nw, geo.c2, geo.n0, sw.MDW, sw.MDY, 2)
    t0 = time.time()
    jobs = [(s, a.out) for s in range(a.seed0, a.seed0 + a.nsamp) if not os.path.exists(os.path.join(a.out, "s%04d.npz" % s))]
    with mp.get_context("fork").Pool(processes=max(1, min(a.cores, len(jobs)))) as pool:
        for n, r in enumerate(pool.imap_unordered(one, jobs), 1):
            print("[%d/%d] wall %.0fs  seed %d: quench moves %d, passes %d, not converged %d, %.1f s" % ((n, len(jobs), time.time() - t0) + r))
            sys.stdout.flush()


if __name__ == "__main__":
    main()
