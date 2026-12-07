#!/usr/bin/env python3
"""dos_moves.py: classical one-hole moves out of the quenched states of the stripe glass and their density
against energy.

Purpose
    Model, tables, geometry, move energy: header of dos_common.py and FORMAT.md (folder 06_Fig7_SecIVA_stripe_glass_annealing/src).
    For every hole of a quenched state: each of the 20 moves of the paper whose target site is empty
    (same wall by 1, 2, 3 sites either way; either neighbouring wall with a shift of -3 .. 3 sites), its energy dE.
    Density of moves = number of moves / (energy interval * number of Cu sites of all samples).
Inputs    --set: a set folder written by sw_cool.py (sNNNN.npz, sNNNN.done, tables.bin, set.json).
Outputs   file dos_moves_<tag>_L<L>_R<samples>_<stamp>.npz in the folder --out:
  hist[type, col]        number of moves per move type and energy bin (bins of dos_common: 20 per decade in K
                         from 1e-4 K to 1e4 K; col 0 below the range, col 161 above)
  type_names             along1, along2, along3 (same wall), across_shift0..3 (to a neighbouring wall)
  win[type, v]           number of moves in the exact windows win_lo_eV[v] <= dE < win_hi_eV[v]
                         (0.1 to 10 K, 0.01 to 10 K, 1 to 30 K, 0 to 1 meV, 0.1 to 1 K, 1 to 10 K)
  ext[kind, dist, v]     the same windows for a longer list of moves, for the convergence of the count with the
                         range of the moves (not part of the paper's list beyond the 20): kind 0 = same wall,
                         dist = number of sites hopped (1 .. REXT, either way); kind 1 = either neighbouring wall,
                         dist = size of the shift along it (0 .. REXT); kind 2 = either second-neighbour wall
                         (8 a away), dist likewise. The 20 moves of the paper are kind 0, dist 1..3 and kind 1,
                         dist 0..3.
  per sample (row = sample): lowest[.., 0..4] = lowest dE (eV), wall, y, move number, type;
      counts[.., 0..5] = holes, allowed moves (empty target), moves with dE < -1e-12 eV, with -1e-12 <= dE <= 0,
      moves in the list, largest |potential here - potential stored in the state file| (eV, nan if none stored);
      cmp_table[.., 0..2] = moves below 2 meV here, rows of the table of the cooling program, largest difference
      of the sorted energies (eV) (nan when the state file has no table)
  list_*                 every move of the 20 with 0 < dE < elist (default 600 K): sample index, dE (eV), wall and y of the hole,
                         move number, wall and y of the target (lattice site: x = 4 wall, y)
  check_direct           largest |fast dE - (E_cl(B) - E_cl(A)) by direct double sums| over the test moves (eV)
Usage     python3 src/dos_moves.py --set <set folder> --cores 16 --tag <set name> --out <folder>
          (the options --old and --wsdir read results of an earlier program that is not part of this folder)
Needs     numpy, numba, dos_common.py in the same folder.
Authors: see the paper.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
           "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import multiprocessing as mp
import sys
import time

import numpy as np
from numba import njit

import dos_common as dc
from dos_common import SP, NB, NTYPE, kbin

G = {}
REXT = 12


@njit(cache=False)
def census(occ, V, Uh, L, nw, c2, n0, mdw, mdy, mtype, kev, win_lo, win_hi, elist):
    Nw = np.zeros(nw, np.int64)
    nh = 0
    for w in range(nw):
        for y in range(L):
            if occ[w, y] == 1:
                Nw[w] += 1
                nh += 1
    hist = np.zeros((NTYPE, NB + 2), np.int64)
    nwin = win_lo.size
    win = np.zeros((NTYPE, nwin), np.int64)
    maxl = nh * 20
    l_d = np.empty(maxl)
    l_w = np.empty(maxl, np.int32)
    l_y = np.empty(maxl, np.int32)
    l_m = np.empty(maxl, np.int32)
    nl = 0
    nallowed = 0
    nneg = 0
    nzero = 0
    emin = 1.0e30
    loc = np.zeros(4, np.int64)
    u0 = Uh[0, 0]
    for w in range(nw):
        for y in range(L):
            if occ[w, y] != 1:
                continue
            for m in range(20):
                w2 = (w + mdw[m]) % nw
                y2 = (y + mdy[m]) % L
                if occ[w2, y2] == 1:
                    continue
                nallowed += 1
                d = V[w2, y2] - Uh[(y2 - y) % L, (SP * (w2 - w)) % L] - V[w, y] + u0
                if mdw[m] != 0:
                    a = Nw[w] - n0
                    b = Nw[w2] - n0
                    d += c2 * ((a - 1.0) ** 2 - a * a + (b + 1.0) ** 2 - b * b)
                if d < -1.0e-12:
                    nneg += 1
                    continue
                if d <= 0.0:
                    nzero += 1
                    continue
                t = mtype[m]
                hist[t, kbin(d / kev)] += 1
                for v in range(nwin):
                    if d >= win_lo[v] and d < win_hi[v]:
                        win[t, v] += 1
                if d < emin:
                    emin = d
                    loc[0] = w
                    loc[1] = y
                    loc[2] = m
                    loc[3] = t
                if d < elist:
                    l_d[nl] = d
                    l_w[nl] = w
                    l_y[nl] = y
                    l_m[nl] = m
                    nl += 1
    # longer list of moves, counted in the windows only
    ext = np.zeros((3, REXT + 1, nwin), np.int64)
    for w in range(nw):
        for y in range(L):
            if occ[w, y] != 1:
                continue
            for kind in range(3):
                for sw_ in range(2):
                    dw = kind if sw_ == 0 else -kind
                    if kind == 0 and sw_ == 1:
                        continue
                    w2 = (w + dw) % nw
                    for dy in range(-REXT, REXT + 1):
                        if kind == 0 and dy == 0:
                            continue
                        y2 = (y + dy) % L
                        if occ[w2, y2] == 1:
                            continue
                        d = V[w2, y2] - Uh[(y2 - y) % L, (SP * (w2 - w)) % L] - V[w, y] + u0
                        if kind != 0:
                            a = Nw[w] - n0
                            b = Nw[w2] - n0
                            d += c2 * ((a - 1.0) ** 2 - a * a + (b + 1.0) ** 2 - b * b)
                        if d <= 0.0:
                            continue
                        for v in range(nwin):
                            if d >= win_lo[v] and d < win_hi[v]:
                                ext[kind, abs(dy), v] += 1
    return hist, win, emin, loc, l_d[:nl], l_w[:nl], l_y[:nl], l_m[:nl], nh, nallowed, nneg, nzero, ext


def one(k):
    tab = G["tab"]
    L, Uh, Us = tab["L"], tab["Uh"], tab["Us"]
    occ, px, py, Vst, ctab = G["states"].get(k)
    nw = occ.shape[0]
    V = dc.wall_potential(occ, px, py, Uh, Us, L, nw)
    vdiff = np.nan
    if Vst is not None:
        vdiff = float(np.abs(V - occ * Uh[0, 0] - Vst).max())
    res = census(occ, V, Uh, L, nw, G["lam"] / (2.0 * L), G["nu0"] * L, dc.MDW, dc.MDY, dc.MTYPE, G["kev"],
                 G["win_lo"], G["win_hi"], G["elist"])
    cmp_ = np.full(3, np.nan)
    if ctab is not None:
        mine = np.sort(res[4][res[4] < 2.0e-3])
        ref = np.sort(ctab[:, 0])
        cmp_[0], cmp_[1] = mine.size, ref.size
        if mine.size == ref.size and mine.size > 0:
            cmp_[2] = float(np.abs(mine - ref).max())
    return (k,) + res + (vdiff, cmp_)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="", help="set folder of FORMAT.md (sNNNN.npz, tables.bin)")
    ap.add_argument("--tables", default="", help="table file (default: tables.bin of the set folder; with --old: the tables of that program rebuilt)")
    ap.add_argument("--old", default="", help="result npz of wallsea_v2.py, mode walls (test against earlier numbers)")
    ap.add_argument("--wsdir", default="", help="folder that holds wallsea_v2.py (with --old)")
    ap.add_argument("--nsamp", type=int, default=0, help="number of samples, 0 = all")
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--elistK", type=float, default=600.0, help="moves below this energy (K) go into the list")
    ap.add_argument("--lam", type=float, default=-1.0, help="stiffness lam of the wall term in eV (default: set.json of the set, else 0.37)")
    ap.add_argument("--evk", type=float, default=0.0, help="kelvin per eV (default 1/8.617333e-5)")
    ap.add_argument("--tag", default="run")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    t0 = time.time()
    kev = dc.K_EV if a.evk <= 0 else 1.0 / a.evk
    states = dc.States(set_dir=a.set or None, old_npz=a.old or None, nsamp=a.nsamp)
    if a.old and not a.tables:
        tab = dc.old_tables(a.wsdir, states.P)
    else:
        tab = dc.load_tables(a.tables or os.path.join(a.set, "tables.bin"))
    L, nw, ns = states.L, states.nw, states.n
    if tab["L"] != L:
        sys.exit("table L %d, states L %d" % (tab["L"], L))
    Uh, Us = tab["Uh"], tab["Us"]
    win_lo = np.array([0.1 * kev, 0.01 * kev, 1.0 * kev, 0.0, 0.1 * kev, 1.0 * kev])
    win_hi = np.array([10.0 * kev, 10.0 * kev, 30.0 * kev, 1.0e-3, 1.0 * kev, 10.0 * kev])
    lam, nu0 = dc.set_params(a.set, a.lam)
    G.update(tab=tab, states=states, kev=kev, win_lo=win_lo, win_hi=win_hi, elist=a.elistK * kev, lam=lam, nu0=nu0)
    print("dos_moves: source %s (%s), samples %d, L %d, walls %d, table %s md5 %s" %
          (states.source, states.kind, ns, L, nw, tab["name"], tab["md5"]))
    print("two holes at 1, 2, 3 sites along a wall: %.4f, %.4f, %.4f meV; across walls (4 a): %.4f meV; Uh[0,0] = %.4e eV; "
          "nearest Sr: %.4f meV; lam = %g eV, nu0 = %g, lam/L = %.4f meV; 1 K = %.6e eV" %
          (1e3 * Uh[1, 0], 1e3 * Uh[2, 0], 1e3 * Uh[3, 0], 1e3 * Uh[0, 4], Uh[0, 0], 1e3 * Us[0, 0], lam, nu0, 1e3 * lam / L, kev))
    occ, px, py, Vst, ctab = states.get(0)
    V = dc.wall_potential(occ, px, py, Uh, Us, L, nw)
    worst, ndone, E0 = dc.check_moves_direct(occ, px, py, V, tab, 12, 7, lam, nu0)
    print("check, sample 0: E_cl by direct double sums %.9f eV; largest |fast dE - direct difference| over %d moves "
          "(6 along, 6 across) = %.3e eV" % (E0, ndone, worst))
    if states.kind == "set":
        cw, cn, note = dc.check_against_core(states.files[0], tab["path"], lam, nu0)
        print("check, sample 0, against the core of the cooling program (%s): largest |dE here - dE there| over %d "
              "moves = %.3e eV" % (note, cn, cw))
    else:
        cw, cn = float("nan"), 0
    one(0)                                                    # compile before the fork
    print("setup and compilation %.1f s; cores %d" % (time.time() - t0, a.cores))
    sys.stdout.flush()
    os.makedirs(a.out, exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    path = os.path.join(a.out, "dos_moves_%s_L%d_R%d_%s.npz" % (a.tag, L, ns, stamp))
    hist = np.zeros((NTYPE, NB + 2), np.int64)
    win = np.zeros((NTYPE, win_lo.size), np.int64)
    ext = np.zeros((3, REXT + 1, win_lo.size), np.int64)
    lowest = np.full((ns, 5), np.nan)
    counts = np.full((ns, 6), np.nan)
    cmp_table = np.full((ns, 3), np.nan)
    lists = [None] * ns
    t1 = time.time()
    with mp.get_context("fork").Pool(processes=min(a.cores, ns)) as pool:
        for done, r in enumerate(pool.imap_unordered(one, range(ns), chunksize=1), 1):
            k, h, wn, emin, loc, l_d, l_w, l_y, l_m, nh, nallowed, nneg, nzero, ex, vdiff, cmp_ = r
            hist += h
            ext += ex
            win += wn
            lowest[k] = (emin, loc[0], loc[1], loc[2], loc[3])
            counts[k] = (nh, nallowed, nneg, nzero, l_d.size, vdiff)
            cmp_table[k] = cmp_
            lists[k] = (np.full(l_d.size, k, np.int32), l_d, l_w, l_y, l_m)
            if done % max(1, ns // 16) == 0 or done == ns:
                print("[%d/%d] wall %.0fs" % (done, ns, time.time() - t1))
                sys.stdout.flush()
    ncu = ns * L * L
    lw = np.concatenate([x[2] for x in lists])
    ly = np.concatenate([x[3] for x in lists])
    lm = np.concatenate([x[4] for x in lists])
    dc.save_npz(path, hist=hist, win=win, ext=ext, rext=REXT, list_wall2=((lw + dc.MDW[lm]) % nw).astype(np.int32),
                list_y2=((ly + dc.MDY[lm]) % L).astype(np.int32), win_lo_eV=win_lo, win_hi_eV=win_hi, type_names=np.array(dc.TYPE_NAMES),
                edges_K=dc.EDGES_K, kev=kev, L=L, nw=nw, nsamp=ns, ncu=ncu, sample_ids=states.ids,
                lowest=lowest, counts=counts, cmp_table=cmp_table,
                list_sample=np.concatenate([x[0] for x in lists]), list_dE_eV=np.concatenate([x[1] for x in lists]),
                list_wall=lw, list_y=ly, list_move=lm, mdw=dc.MDW, mdy=dc.MDY, mtype=dc.MTYPE,
                elist_eV=a.elistK * kev, lam_eV=lam, nu0=nu0, check_direct=worst, check_core=cw, check_core_moves=cn,
                prog_md5=dc.prog_md5("dos_common.py", "dos_moves.py"), source=states.source, table_name=tab["name"],
                table_md5=tab["md5"], Uh_123_across_eV=np.array([Uh[1, 0], Uh[2, 0], Uh[3, 0], Uh[0, 4]]),
                Us_nearest_eV=Us[0, 0])
    print("saved %s" % path)
    # summary
    tot = hist.sum(axis=0)
    print("holes per sample %.1f; allowed moves per sample %.1f; moves with dE < -1e-12 eV: %d; with -1e-12 <= dE <= 0: %d; "
          "largest potential difference to the state files %.3e eV" %
          (counts[:, 0].mean(), counts[:, 1].mean(), counts[:, 2].sum(), counts[:, 3].sum(),
           np.nanmax(counts[:, 5]) if np.isfinite(counts[:, 5]).any() else float("nan")))
    if np.isfinite(cmp_table[:, 0]).any():
        ok = cmp_table[:, 0] == cmp_table[:, 1]
        print("moves below 2 meV against the table of the cooling program: equal number in %d of %d samples; largest "
              "difference of the sorted energies %.3e eV" % (ok.sum(), ns, np.nanmax(cmp_table[:, 2])))
    names = ["0.1 to 10 K", "0.01 to 10 K", "1 to 30 K", "0 to 1 meV", "0.1 to 1 K", "1 to 10 K"]
    for v in range(win_lo.size):
        width = win_hi[v] - win_lo[v]
        n = win[:, v].sum()
        print("window %-12s: %8d moves, %.4f +- %.4f per eV per Cu = %.4e per K per Cu; by type %s" %
              (names[v], n, n / (width * ncu), np.sqrt(max(n, 1)) / (width * ncu), n / (width * ncu) * kev,
               win[:, v].tolist()))
    print("range of the moves, number between 0.1 and 10 K by distance (not all in the draft's list):")
    print("  same wall, hop of 1 .. %d sites: %s" % (REXT, ext[0, 1:, 0].tolist()))
    print("  neighbouring wall, shift 0 .. %d: %s" % (REXT, ext[1, :, 0].tolist()))
    print("  second-neighbour wall, shift 0 .. %d: %s" % (REXT, ext[2, :, 0].tolist()))
    print("  the 20 moves of the draft: %d; same wall 4 .. %d sites: %d; neighbouring wall, shift 4 .. %d: %d; second-neighbour "
          "wall, any shift to %d: %d" % (ext[0, 1:4, 0].sum() + ext[1, :4, 0].sum(), REXT, ext[0, 4:, 0].sum(), REXT,
                                         ext[1, 4:, 0].sum(), REXT, ext[2, :, 0].sum()))
    print("lowest move: median over samples %.4e K, smallest %.4e K, largest %.4e K" %
          (np.median(lowest[:, 0]) / kev, lowest[:, 0].min() / kev, lowest[:, 0].max() / kev))
    print("density per eV per Cu by half decade (all 20 moves; along the wall only):")
    along = hist[:3].sum(axis=0)
    for b in range(0, NB, 10):
        lo, hi = dc.EDGES_K[b], dc.EDGES_K[b + 10]
        if hi <= 1.0e-3 * 1.0001 or lo >= 1000.0:
            continue
        n = tot[b + 1:b + 11].sum()
        na = along[b + 1:b + 11].sum()
        wd = (hi - lo) * kev * ncu
        print("  %9.3e to %9.3e K   %10.4f +- %-8.4f   %10.4f   (%d, %d moves)" % (lo, hi, n / wd, np.sqrt(max(n, 1)) / wd, na / wd, n, na))
    print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
