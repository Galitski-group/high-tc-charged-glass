#!/usr/bin/env python
"""multi_quench.py: further quench of the stripe glass against moves of one, two and three holes.

Purpose
    The quench of the paper removes the energy-lowering moves of one hole only, so a quenched state can still have
    energy-lowering moves of two or three holes. This program takes the quenched state A of every sample of a set and
    lowers it further:

    repeat:  list every move of 1, 2 or 3 holes that lowers the energy   (the same moves as multi_moves.py: each hole
             one allowed move of the list of the paper onto an empty site; two holes within R2; one hole plus two within R3)
             apply the most negative one, update the state, recompute every move of the list on the new state
             (sw_core.d_multi), apply the most negative again, until no move of the list lowers the energy; then list again
    until a complete new list is empty.

Model, tables, geometry, state files: sw_core.py and FORMAT.md of the folder 06_Fig7_SecIVA_stripe_glass_annealing/src. Energies of the moves: the formula of
multi_moves.py (one-hole energies plus pair terms, the pair part of the parabola term included) in the search, and
sw_core.d_multi on the current state for every move that is applied.
Only moves that are below each of their own partial moves are kept in a list: the most negative move of any state is
always such a move (a partial move with lower energy would itself be more negative), so nothing is lost, and an empty
list of these means that no move of 1, 2 or 3 holes lowers the energy.

Output: a new set folder with the same file names and keys as the source set (FORMAT.md): sNNNN.npz holds the further
quenched state (sr, occ, pos, Nw, E, Eparts, V, lev, L, nw, seed, mode) and the record of the further quench:
    q3_applied [k, 9]: pass, number of holes n, energy change (eV), source sites i1 i2 i3, target sites j1 j2 j3 (-1 unused)
    q3_E_before, q3_E_after, q3_check (E_after from scratch minus E_before minus the sum of the applied changes),
    q3_passes (number of complete lists made, the last one empty), q3_moved (holes whose site differs from A),
    q3_nlist [pass, 3] (moves of 1, 2, 3 holes in each list), q3_seconds, occ_before (the state A), meta
Units: eV, lattice constant a, k_B = 1.

Usage     python3 src/stripes/multi_quench.py --set <source set folder> --out <new set folder> [--R2 99] [--R3 12] [--lam 0.37] [--nsamp 128] [--cores 128]
Inputs    --set: a set folder written by sw_cool.py of 06_Fig7_SecIVA_stripe_glass_annealing (tables.bin, set.json, sNNNN.npz).
Outputs   the new set folder --out: tables.bin (copy), set.json (with the entry further_quench, which holds the absolute
          path of the source set), sNNNN.npz, sNNNN.done, set.done.
Needs     numpy, numba. sw_core.py is imported from ../../../06_Fig7_SecIVA_stripe_glass_annealing/src (path line below).
          multi_moves.py and multi_devstate.py of this folder.
In comments and output strings of this file the word "draft" means the paper.
Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import argparse
import json
import math
import multiprocessing as mp
import sys
import time

import numpy as np
from numba import njit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# sw_core.py (core of the cooling program) is published once, in the folder 06_Fig7_SecIVA_stripe_glass_annealing of the folder codes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "06_Fig7_SecIVA_stripe_glass_annealing", "src"))
import sw_core as sw
import multi_moves as mm

STAMP = "multi_quench 20261126-0300"
TOL = 1e-12          # eV; a move is applied when its energy change is below -TOL (the threshold of the draft's quench)
MAXNEG = 400000


@njit(cache=False)
def neg_search(pos, occ, hid, V, K, L, nw, Nw, c2, n0, mdw, mdy, R2, R3, tol, ne, nn, ns, nd):
    """Lists the moves of 1, 2, 3 holes with energy below -tol that are below each of their partial moves (identity
    assignment). Fills ne (energy), nn (holes), ns[k, 3], nd[k, 3] (sites). Returns the number found, -1 on overflow."""
    nh = pos.size
    cap = ne.size
    cnt = 0
    tgt = np.full((nh, 20), -1, np.int64)
    d1 = np.zeros((nh, 20))
    for h in range(nh):
        i = pos[h]
        for m in range(20):
            j = sw.target(i, m, L, nw, mdw, mdy)
            if occ[j] == 0:
                tgt[h, m] = j
                d1[h, m] = sw.d_move(i, j, V, K, L, nw, Nw, c2, n0)
                if d1[h, m] < -tol:
                    if cnt >= cap:
                        return -1
                    ne[cnt] = d1[h, m]
                    nn[cnt] = 1
                    ns[cnt, 0] = i
                    nd[cnt, 0] = j
                    ns[cnt, 1] = -1
                    nd[cnt, 1] = -1
                    ns[cnt, 2] = -1
                    nd[cnt, 2] = -1
                    cnt += 1
    c22 = 2.0 * c2
    # ---- two holes
    dw2 = int(math.floor(R2 / 4.0 + 1e-9))
    for a in range(nh):
        ia = pos[a]
        wa = ia // L
        ya = ia - wa * L
        for dwi in range(-dw2, dw2 + 1):
            wb = (wa + dwi) % nw
            dx2 = 16.0 * dwi * dwi
            dym = int(math.floor(math.sqrt(R2 * R2 - dx2) + 1e-9))
            for dyi in range(-dym, dym + 1):
                if dwi == 0 and dyi == 0:
                    continue
                ib = wb * L + (ya + dyi) % L
                if occ[ib] == 0:
                    continue
                bh = hid[ib]
                if bh <= a:
                    continue
                uab = sw.pair_u(ia, ib, K, L, nw)
                sab = 1.0 if wa == wb else 0.0
                for ma in range(20):
                    ja = tgt[a, ma]
                    if ja < 0:
                        continue
                    ujaib = sw.pair_u(ja, ib, K, L, nw)
                    wja = ja // L
                    da = d1[a, ma]
                    for mb in range(20):
                        jb = tgt[bh, mb]
                        if jb < 0 or jb == ja:
                            continue
                        wjb = jb // L
                        x = sab
                        if wja == wjb:
                            x += 1.0
                        if wja == wb:
                            x -= 1.0
                        if wa == wjb:
                            x -= 1.0
                        db = d1[bh, mb]
                        e = da + db + sw.pair_u(ja, jb, K, L, nw) + uab - ujaib - sw.pair_u(ia, jb, K, L, nw) + c22 * x
                        if e >= -tol or e >= da or e >= db:
                            continue
                        if cnt >= cap:
                            return -1
                        ne[cnt] = e
                        nn[cnt] = 2
                        ns[cnt, 0] = ia
                        nd[cnt, 0] = ja
                        ns[cnt, 1] = ib
                        nd[cnt, 1] = jb
                        ns[cnt, 2] = -1
                        nd[cnt, 2] = -1
                        cnt += 1
    # ---- three holes
    dw3 = int(math.floor(R3 / 4.0 + 1e-9))
    nbh = np.zeros(4096, np.int64)
    hh = np.zeros(3, np.int64)
    ii = np.zeros(3, np.int64)
    wi = np.zeros(3, np.int64)
    nf = np.zeros(3, np.int64)
    tj = np.zeros((3, 20), np.int64)
    tw = np.zeros((3, 20), np.int64)
    dd = np.zeros((3, 20))
    T01 = np.zeros((20, 20))
    T02 = np.zeros((20, 20))
    T12 = np.zeros((20, 20))
    if R3 > 0.0:
        for c in range(nh):
            ic = pos[c]
            wc = ic // L
            yc = ic - wc * L
            nb = 0
            for dwi in range(-dw3, dw3 + 1):
                wb = (wc + dwi) % nw
                dx2 = 16.0 * dwi * dwi
                dym = int(math.floor(math.sqrt(R3 * R3 - dx2) + 1e-9))
                for dyi in range(-dym, dym + 1):
                    if dwi == 0 and dyi == 0:
                        continue
                    s = wb * L + (yc + dyi) % L
                    if occ[s] == 1:
                        nbh[nb] = hid[s]
                        nb += 1
            for p in range(nb):
                a = nbh[p]
                for q in range(p + 1, nb):
                    bq = nbh[q]
                    if mm.dist2(pos[a], pos[bq], L, nw) <= (R3 + 1e-9) ** 2:
                        if not (c < a and c < bq):
                            continue
                    hh[0] = c
                    hh[1] = a
                    hh[2] = bq
                    for k in range(3):
                        ii[k] = pos[hh[k]]
                        wi[k] = ii[k] // L
                        nf[k] = 0
                        for m in range(20):
                            if tgt[hh[k], m] >= 0:
                                tj[k, nf[k]] = tgt[hh[k], m]
                                tw[k, nf[k]] = tgt[hh[k], m] // L
                                dd[k, nf[k]] = d1[hh[k], m]
                                nf[k] += 1
                    for k in range(3):
                        for l in range(k + 1, 3):
                            ukl = sw.pair_u(ii[k], ii[l], K, L, nw)
                            skl = 1.0 if wi[k] == wi[l] else 0.0
                            for fk in range(nf[k]):
                                jk = tj[k, fk]
                                wk = tw[k, fk]
                                ujkil = sw.pair_u(jk, ii[l], K, L, nw)
                                xk = skl - (1.0 if wk == wi[l] else 0.0)
                                for fl in range(nf[l]):
                                    jl = tj[l, fl]
                                    wl = tw[l, fl]
                                    x = xk
                                    if wk == wl:
                                        x += 1.0
                                    if wi[k] == wl:
                                        x -= 1.0
                                    v = sw.pair_u(jk, jl, K, L, nw) + ukl - ujkil - sw.pair_u(ii[k], jl, K, L, nw) + c22 * x
                                    if k == 0 and l == 1:
                                        T01[fk, fl] = v
                                    elif k == 0:
                                        T02[fk, fl] = v
                                    else:
                                        T12[fk, fl] = v
                    for f0 in range(nf[0]):
                        j0 = tj[0, f0]
                        a0 = dd[0, f0]
                        for f1 in range(nf[1]):
                            j1 = tj[1, f1]
                            if j1 == j0:
                                continue
                            a1 = dd[1, f1]
                            e01 = a0 + a1 + T01[f0, f1]
                            m01 = min(min(a0, a1), e01)
                            for f2 in range(nf[2]):
                                j2 = tj[2, f2]
                                if j2 == j0 or j2 == j1:
                                    continue
                                a2 = dd[2, f2]
                                t02 = T02[f0, f2]
                                t12 = T12[f1, f2]
                                e = e01 + a2 + t02 + t12
                                if e >= -tol or e >= m01 or e >= a2:
                                    continue
                                if e >= a0 + a2 + t02 or e >= a1 + a2 + t12:
                                    continue
                                if cnt >= cap:
                                    return -1
                                ne[cnt] = e
                                nn[cnt] = 3
                                ns[cnt, 0] = ii[0]
                                nd[cnt, 0] = j0
                                ns[cnt, 1] = ii[1]
                                nd[cnt, 1] = j1
                                ns[cnt, 2] = ii[2]
                                nd[cnt, 2] = j2
                                cnt += 1
    return cnt


@njit(cache=False)
def apply_list(cnt, ne, nn, ns, nd, pos, occ, hid, V, K, L, nw, Nw, c2, n0, tol, ipass, rec, nrec):
    """Applies moves of one list until none of it lowers the energy: before every application the energy of every move
    of the list is recomputed on the current state with sw_core.d_multi (moves whose sources or targets are no longer
    as listed are dropped), and the most negative one is applied. Returns the new number of records and the largest
    difference between the energy of the search formula and d_multi on the state of the search."""
    alive = np.ones(cnt, np.bool_)
    napp = 0
    worst = 0.0
    src = np.zeros(3, np.int64)
    dst = np.zeros(3, np.int64)
    hs = np.zeros(3, np.int64)
    while True:
        k = -1
        best = -tol
        for q in range(cnt):
            if not alive[q]:
                continue
            n = nn[q]
            ok = True
            for r in range(n):
                src[r] = ns[q, r]
                dst[r] = nd[q, r]
                if occ[src[r]] != 1 or occ[dst[r]] != 0:
                    ok = False
            if not ok:
                alive[q] = False
                continue
            e = sw.d_multi(src, dst, n, V, K, L, nw, Nw, c2, n0)
            if napp == 0:
                worst = max(worst, abs(e - ne[q]))
            ne[q] = e
            if e < best:
                best = e
                k = q
        if k < 0:
            break
        n = nn[k]
        for r in range(n):
            src[r] = ns[k, r]
            dst[r] = nd[k, r]
            hs[r] = hid[src[r]]
        sw.apply_multi(hs, dst, n, V, K, L, nw, Nw, occ, pos)
        for r in range(n):
            hid[src[r]] = -1
        for r in range(n):
            hid[dst[r]] = hs[r]
        rec[nrec, 0] = ipass
        rec[nrec, 1] = n
        rec[nrec, 2] = ne[k]
        for r in range(3):
            rec[nrec, 3 + r] = ns[k, r] if r < n else -1
            rec[nrec, 6 + r] = nd[k, r] if r < n else -1
        nrec += 1
        napp += 1
        alive[k] = False
    return nrec, worst


G = {}


def quench_state(geo, st, R2, R3, maxpass=200, log=None):
    """Further quench of one state. Returns the dict of arrays of the new sample file (without the snapshots)."""
    L, nw = geo.L, geo.nw
    pos = np.asarray(st["pos"]).astype(np.int64).copy()
    occ = np.ascontiguousarray(st["occ"]).reshape(-1).astype(np.int8).copy()
    Nw = np.asarray(st["Nw"]).astype(np.int64).copy()
    occ0 = occ.copy()
    Vsr = sw.sr_potential(geo, st["sr"])
    V = sw.potential(geo, Vsr, pos)
    E0, parts0 = sw.energy(geo, Vsr, V, pos, Nw)
    ne = np.zeros(MAXNEG)
    nn = np.zeros(MAXNEG, np.int64)
    ns = np.zeros((MAXNEG, 3), np.int64)
    nd = np.zeros((MAXNEG, 3), np.int64)
    rec = np.zeros((200000, 9))
    nrec = 0
    nlist = []
    worst = 0.0
    t0 = time.time()
    ipass = 0
    while True:
        hid = np.full(geo.nsite, -1, np.int64)
        hid[pos] = np.arange(pos.size)
        V = sw.potential(geo, Vsr, pos)          # rebuilt from scratch at every pass
        cnt = neg_search(pos, occ, hid, V, geo.K, L, nw, Nw, geo.c2, geo.n0, sw.MDW, sw.MDY, float(R2), float(R3), TOL,
                         ne, nn, ns, nd)
        if cnt < 0:
            raise RuntimeError("list of energy-lowering moves longer than %d" % MAXNEG)
        nlist.append([int((nn[:cnt] == n).sum()) for n in (1, 2, 3)])
        ipass += 1
        if cnt == 0:
            break
        if ipass > maxpass:
            raise RuntimeError("no end of the further quench after %d passes" % maxpass)
        nrec, w = apply_list(cnt, ne, nn, ns, nd, pos, occ, hid, V, geo.K, L, nw, Nw, geo.c2, geo.n0, TOL, ipass, rec, nrec)
        worst = max(worst, w)
        if log:
            log("pass %d: listed %s, applied so far %d, %.0f s" % (ipass, nlist[-1], nrec, time.time() - t0))
    V = sw.potential(geo, Vsr, pos)
    E1, parts1 = sw.energy(geo, Vsr, V, pos, Nw)
    rec = rec[:nrec]
    lev = sw.levels(occ, V, Nw, L, nw, geo.c2, geo.n0)
    return dict(L=L, nw=nw, seed=int(st.get("seed", -1)), mode=int(st.get("mode", 0)), sr=np.asarray(st["sr"]),
                occ=occ.reshape(nw, L), pos=pos.astype(np.int32), Nw=Nw.astype(np.int32), E=E1, Eparts=parts1,
                V=V.reshape(nw, L), lev=lev.reshape(nw, L), occ_before=occ0.reshape(nw, L),
                q3_applied=rec, q3_E_before=E0, q3_E_after=E1, q3_check=E1 - E0 - rec[:, 2].sum(),
                q3_passes=ipass, q3_moved=int((occ0 != occ).sum() // 2), q3_nlist=np.array(nlist),
                q3_formula_check=worst, q3_seconds=time.time() - t0)


def small_quenched(tsm, lam, seed=1):
    """Random start on the small lattice, quenched against one-hole moves (the draft's quench): input for the compilation."""
    import multi_devstate as md
    g = sw.Geometry(tsm, lam=lam)
    sr, pos, occ, Nw = sw.make_sample(seed, g.L, sw.NU0, sw.XDOP)
    V = sw.potential(g, sw.sr_potential(g, sr), pos)
    md.quench(pos, occ, V, g.K, g.L, g.nw, Nw, g.c2, g.n0, sw.MDW, sw.MDY, 100000)
    return dict(sr=sr, pos=pos, occ=occ, Nw=Nw)


def _work(job):
    seed, setdir, outdir, R2, R3 = job
    path = os.path.join(outdir, "s%04d.npz" % seed)
    done = os.path.join(outdir, "s%04d.done" % seed)
    if os.path.exists(done) and os.path.exists(path):
        return seed, "skipped"
    st = sw.load_state(os.path.join(setdir, "s%04d.npz" % seed))
    st["seed"] = seed
    out = quench_state(G["geo"], st, R2, R3)
    meta = np.array(["stamp=" + STAMP, "core=" + sw.STAMP, "moves=" + mm.STAMP, "source=" + setdir, "table=" + G["tab"]["name"],
                     "md5=" + G["tab"]["md5"], "lam=%g" % G["geo"].lam, "R2=%g" % R2, "R3=%g" % R3, "tol_eV=%g" % TOL,
                     "state quenched further against moves of one, two and three holes",
                     "q3_applied columns: pass n dE_eV i1 i2 i3 j1 j2 j3 (wall-site index i = w L + y, -1 unused)"])
    sw.save_state(path, meta=meta, **out)
    open(done, "w").close()
    a = out["q3_applied"]
    return seed, "passes %d, applied %d (n = 1, 2, 3: %d, %d, %d), holes moved %d, dE %.4f meV, check %.1e, formula %.1e, %.0f s" % (
        out["q3_passes"], a.shape[0], (a[:, 1] == 1).sum(), (a[:, 1] == 2).sum(), (a[:, 1] == 3).sum(), out["q3_moved"],
        1e3 * (out["q3_E_after"] - out["q3_E_before"]), out["q3_check"], out["q3_formula_check"], out["q3_seconds"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--nsamp", type=int, default=128)
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--R2", type=float, default=99.0)
    ap.add_argument("--R3", type=float, default=12.0)
    ap.add_argument("--lam", type=float, default=sw.LAM)
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    tab = sw.load_tables(os.path.join(a.set, "tables.bin"))
    geo = sw.Geometry(tab, lam=a.lam)
    G.update(tab=tab, geo=geo)
    if not os.path.exists(os.path.join(a.out, "tables.bin")):
        import shutil
        shutil.copyfile(os.path.join(a.set, "tables.bin"), os.path.join(a.out, "tables.bin.tmp"))
        os.replace(os.path.join(a.out, "tables.bin.tmp"), os.path.join(a.out, "tables.bin"))
    sj = {}
    if os.path.exists(os.path.join(a.set, "set.json")):
        sj = json.load(open(os.path.join(a.set, "set.json")))
    sj.update(further_quench=dict(program=STAMP, source=os.path.abspath(a.set), R2=a.R2, R3=a.R3, lam=a.lam, tol_eV=TOL,
                                  rule="most negative move of 1, 2 or 3 holes applied until none lowers the energy"))
    if not os.path.exists(os.path.join(a.out, "set.json")):
        with open(os.path.join(a.out, "set.json.tmp"), "w") as f:
            json.dump(sj, f, indent=1)
        os.replace(os.path.join(a.out, "set.json.tmp"), os.path.join(a.out, "set.json"))
    seeds = [s for s in range(a.seed0, a.seed0 + a.nsamp) if os.path.exists(os.path.join(a.set, "s%04d.npz" % s))]
    print("%s; %s; %s; table %s md5 %s; L %d; samples %d; cores %d; R2 %g R3 %g lam %g" %
          (STAMP, sw.STAMP, mm.STAMP, tab["name"], tab["md5"], geo.L, len(seeds), a.cores, a.R2, a.R3, a.lam))
    # compile before the fork on a small random state (nearest-image fold of the table)
    Ls = 24
    dd = np.arange(Ls)
    mi = np.where(dd <= Ls // 2, dd, dd - Ls) % tab["L"]
    ms = np.where(dd < Ls // 2 + 1, dd, dd - Ls) % tab["L"]
    tsm = dict(L=Ls, Uh=np.ascontiguousarray(tab["Uh"][np.ix_(mi, mi)]), Us=np.ascontiguousarray(tab["Us"][np.ix_(ms, ms)]))
    o = quench_state(sw.Geometry(tsm, lam=a.lam), small_quenched(tsm, a.lam), 8.0, 8.0)
    print("compiled %.1f s (small random state: %d moves applied in %d passes, check %.1e eV)" %
          (time.time() - t0, o["q3_applied"].shape[0], o["q3_passes"], o["q3_check"]))
    sys.stdout.flush()
    t1 = time.time()
    n = 0
    with mp.get_context("fork").Pool(processes=min(a.cores, len(seeds))) as pool:
        for seed, note in pool.imap_unordered(_work, [(s, a.set, a.out, a.R2, a.R3) for s in seeds], chunksize=1):
            n += 1
            print("[%d/%d] wall %.0fs  seed %d: %s" % (n, len(seeds), time.time() - t1, seed, note))
            sys.stdout.flush()
    nd = sum(os.path.exists(os.path.join(a.out, "s%04d.done" % s)) for s in seeds)
    print("done: %d of %d samples complete, total wall %.0f s" % (nd, len(seeds), time.time() - t0))
    if nd == len(seeds):
        open(os.path.join(a.out, "set.done"), "w").close()


if __name__ == "__main__":
    main()
