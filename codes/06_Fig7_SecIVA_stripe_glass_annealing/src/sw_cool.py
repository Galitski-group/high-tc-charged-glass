#!/usr/bin/env python
"""sw_cool.py: Monte-Carlo cooling and zero-temperature quench of the stripe glass, Eq. (Ecl) of the paper, with the
interaction of a table file.

Purpose
    Procedure of the paper (--mode 0): Metropolis cooling, one sweep = one attempted move per hole, moves = hops by
    1, 2, 3 sites along the wall and hops to either neighbouring wall with a shift of up to 3 sites (20 moves), T_MC
    lowered geometrically from T0 to T1 over NSWEEPS sweeps. Then the quench: every hole takes its first
    energy-lowering local move, repeated until none is left.
    --mode 1 (not used in the paper): one more kind of move in cooling and quench, a hole goes to ANY empty wall site.
    The random numbers are drawn in a fixed order (sw_core.make_sample, then the sweeps), so a set is reproduced from
    its table and its seeds.

Inputs    --table: table file of the interaction (binary format PWTB, or npz with Uh, Us), see FORMAT.md.
Outputs   in the set folder --out: set.json (options), one file sNNNN.npz per sample (FORMAT.md), a marker sNNNN.done,
          summary.npz at the end. A set started again skips the samples whose marker exists.
Usage     python3 sw_cool.py --table tables.bin --out <set folder> [--mode 0] [--nsweeps 20000] [--T0 0.05] [--T1 1e-4]
                             [--nsamp 128] [--seed0 1] [--cores 128]
          The sets of the paper: --nsweeps 26073 --T0 0.33 --T1 1e-4, seeds 1 to 1024 (README.md).
Needs     numpy, numba, the module sw_core.py in the same folder.
Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import argparse
import json
import math
import multiprocessing as mp
import socket
import sys
import time

import numpy as np
from numba import njit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sw_core as sw

STAMP = "sw_cool 20261126-0125"
NMOVE = sw.NMOVE
SPACING = sw.SPACING
NB = sw.NB
LOG0 = sw.LOG0
ECUT = sw.ECUT
NTAB = sw.NTAB
make_sample = sw.make_sample
_sr_potential = sw._sr_potential
_potential = sw._potential
_energy = sw._energy
d_move = sw.d_move
apply_move = sw.apply_move
target = sw.target
levels = sw.levels
pair_u = sw.pair_u


@njit(cache=False)
def cool(seed, mode, nsweeps, T0, T1, L, K, Us, mdw, mdy, lam, nu0, xdop, snapT, block):
    """Random start and the cooling. snapT: snapshot temperatures in eV, descending."""
    sr, pos, occ, Nw = make_sample(seed, L, nu0, xdop)
    nw = L // SPACING
    nsite = nw * L
    nh = pos.size
    n0 = nu0 * L
    c2 = lam / (2.0 * L)
    Vsr = _sr_potential(L, nw, sr[:, 0].copy(), sr[:, 1].copy(), Us)
    V = _potential(Vsr, pos, K, L, nw)
    E, e1, e2, e3 = _energy(Vsr, V, pos, Nw, c2, n0)
    init_occ = occ.copy()
    init_pos = pos.copy()
    init_E = E
    nsnap = snapT.size
    snap_occ = np.zeros((nsnap, nsite), dtype=np.int8)
    snap_E = np.full(nsnap, np.nan)
    snap_T = np.full(nsnap, np.nan)
    snap_sweep = np.full(nsnap, -1, dtype=np.int64)
    ksnap = 0
    ntr = nsweeps // block
    if nsweeps % block:
        ntr += 1
    trace = np.zeros((ntr, 5))
    itr = 0
    nacc = 0
    bacc = 0
    bwall = 0
    batt = 0
    ratio = T1 / T0
    for s in range(nsweeps):
        T = T0 * ratio ** (s / (nsweeps - 1.0)) if nsweeps > 1 else T1
        for n in range(nh):
            h = np.random.randint(nh)
            i = pos[h]
            if mode == 1 and np.random.random() < 0.5:
                j = np.random.randint(nsite)
            else:
                j = target(i, np.random.randint(NMOVE), L, nw, mdw, mdy)
            batt += 1
            if occ[j] == 1:
                continue
            d = d_move(i, j, V, K, L, nw, Nw, c2, n0)
            if d <= 0.0 or np.random.random() < math.exp(-d / T):
                if i // L != j // L:
                    bwall += 1
                apply_move(h, i, j, V, K, L, nw, Nw, occ, pos)
                nacc += 1
                bacc += 1
                E += d
        while ksnap < nsnap and T <= snapT[ksnap]:
            snap_occ[ksnap, :] = occ
            snap_E[ksnap] = E
            snap_T[ksnap] = T
            snap_sweep[ksnap] = s
            ksnap += 1
        if (s + 1) % block == 0 or s == nsweeps - 1:
            trace[itr, 0] = s
            trace[itr, 1] = T
            trace[itr, 2] = E
            trace[itr, 3] = bacc / max(batt, 1)
            trace[itr, 4] = bwall / max(bacc, 1)
            itr += 1
            bacc = 0
            bwall = 0
            batt = 0
    return (sr, pos, occ, Nw, Vsr, V, E, init_occ, init_pos, init_E, snap_occ, snap_E, snap_T, snap_sweep,
            trace[:itr], nacc)


@njit(cache=False)
def finish(seed, mode, L, K, mdw, mdy, lam, nu0, pos, occ, Nw, Vsr, V, E):
    """Quench, then the levels and the lists of moves of the quenched state. pos, occ, Nw, V are changed in place."""
    nw = L // SPACING
    nsite = nw * L
    nh = pos.size
    n0 = nu0 * L
    c2 = lam / (2.0 * L)
    npass = 0
    nq = 0
    changed = True
    while changed and npass < 1000000:
        changed = False
        npass += 1
        for h in range(nh):
            i = pos[h]
            moved = False
            for m in range(NMOVE):
                j = target(i, m, L, nw, mdw, mdy)
                if occ[j] == 1:
                    continue
                d = d_move(i, j, V, K, L, nw, Nw, c2, n0)
                if d < -1e-12:
                    apply_move(h, i, j, V, K, L, nw, Nw, occ, pos)
                    E += d
                    moved = True
                    changed = True
                    nq += 1
                    break
            if mode == 1 and not moved:
                best = -1e-12
                jb = -1
                for j in range(nsite):
                    if occ[j] == 0:
                        d = d_move(i, j, V, K, L, nw, Nw, c2, n0)
                        if d < best:
                            best = d
                            jb = j
                if jb >= 0:
                    apply_move(h, i, jb, V, K, L, nw, Nw, occ, pos)
                    E += best
                    changed = True
                    nq += 1
    # potential and energy recomputed from scratch
    Vc = _potential(Vsr, pos, K, L, nw)
    check = 0.0
    for kk in range(nsite):
        check = max(check, abs(Vc[kk] - V[kk]))
    Ef, ehh, esr, epar = _energy(Vsr, Vc, pos, Nw, c2, n0)
    echeck = E - Ef
    lev = levels(occ, Vc, Nw, L, nw, c2, n0)
    smax = -1e9
    amin = 1e9
    ssum = 0.0
    asum = 0.0
    for kk in range(nsite):
        if occ[kk] == 1:
            ssum += lev[kk]
            if lev[kk] > smax:
                smax = lev[kk]
        else:
            asum += lev[kk]
            if lev[kk] < amin:
                amin = lev[kk]
    hl = np.zeros(NB, dtype=np.int64)
    hp = np.zeros(NB, dtype=np.int64)
    tab = np.zeros((NTAB, 6))
    ntab = 0
    nlow = 0
    nneg = 0
    ident = 0.0
    for h in range(nh):
        i = pos[h]
        wi = i // L
        for m in range(NMOVE):
            j = target(i, m, L, nw, mdw, mdy)
            if occ[j] == 1:
                continue
            d = d_move(i, j, Vc, K, L, nw, Nw, c2, n0)
            U = pair_u(i, j, K, L, nw)
            if wi == j // L:
                U += 2.0 * c2
            ident = max(ident, abs(d - (lev[j] - lev[i] - U)))
            if d > 0.0:
                if d < 1e-7:
                    nlow += 1
                else:
                    b = int(math.floor((math.log10(d) - LOG0) * 4.0))
                    if b < NB:
                        hl[b] += 1
                if d < ECUT and ntab < NTAB:
                    tab[ntab, 0] = d
                    tab[ntab, 1] = mdw[m]
                    tab[ntab, 2] = mdy[m]
                    tab[ntab, 3] = U
                    tab[ntab, 4] = lev[i]
                    tab[ntab, 5] = lev[j]
                    ntab += 1
        for j in range(nsite):
            if occ[j] == 0:
                d = d_move(i, j, Vc, K, L, nw, Nw, c2, n0)
                if d < 0.0:
                    nneg += 1
                elif d >= 1e-7:
                    b = int(math.floor((math.log10(d) - LOG0) * 4.0))
                    if b < NB:
                        hp[b] += 1
    scal = np.array([float(seed), 0.0, float(npass), float(nq), check, ident, smax, amin, ssum / nh,
                     asum / (nsite - nh), float(nneg), float(nlow), float(ntab), float(Nw.min()), float(Nw.max()),
                     float(nh), echeck, Ef, 0.0, 0.0])
    return scal, hl, hp, tab[:ntab], Vc, lev, np.array([ehh, esr, epar])


def run_sample(seed, mode, nsweeps, T0, T1, geo, lam, nu0, xdop, snap_TK=sw.SNAP_TK, ntrace=200):
    """One sample; returns the dict of arrays of a sample file (FORMAT.md) without meta."""
    L, nw = geo.L, geo.nw
    block = max(1, nsweeps // ntrace)
    t0 = time.time()
    (sr, pos, occ, Nw, Vsr, V, E, init_occ, init_pos, init_E, snap_occ, snap_E, snap_T, snap_sweep, trace, nacc) = cool(
        seed, mode, nsweeps, T0, T1, L, geo.K, geo.Us, sw.MDW, sw.MDY, lam, nu0, xdop, snap_TK * sw.KELVIN, block)
    t1 = time.time()
    cooled_occ = occ.copy()
    cooled_E = E
    scal, hl, hp, tab, Vc, lev, parts = finish(seed, mode, L, geo.K, sw.MDW, sw.MDY, lam, nu0, pos, occ, Nw, Vsr, V, E)
    t2 = time.time()
    scal[1] = nacc
    scal[18] = t1 - t0
    scal[19] = t2 - t0
    return dict(L=np.int64(L), nw=np.int64(nw), seed=np.int64(seed), mode=np.int64(mode),
                sr=sr.astype(np.int32), occ=occ.reshape(nw, L).copy(), pos=pos.astype(np.int32), Nw=Nw.astype(np.int32),
                E=np.float64(scal[17]), Eparts=parts, V=Vc.reshape(nw, L), lev=lev.reshape(nw, L),
                snap_TK=np.asarray(snap_TK, dtype=float), snap_T=snap_T, snap_sweep=snap_sweep,
                snap_occ=snap_occ.reshape(-1, nw, L), snap_E=snap_E,
                cooled_occ=cooled_occ.reshape(nw, L), cooled_E=np.float64(cooled_E),
                init_occ=init_occ.reshape(nw, L), init_pos=init_pos.astype(np.int32), init_E=np.float64(init_E),
                trace=trace, scal=scal, scal_names=np.array(sw.SCAL_NAMES), hist_local=hl, hist_pairs=hp, table=tab)


def small_geometry(tab, Ls=24):
    """Periodic Ls x Ls table cut from tab, for the compilation run before the fork. Uh is folded to the nearest image
    so that Uh(R) = Uh(-R) holds (a plain corner cut is not symmetric, the energy is then not a function of the state
    and the quench can run for ever)."""
    ax = np.arange(Ls)
    m = np.minimum(ax, Ls - ax)
    uh = np.ascontiguousarray(tab["Uh"][m[:, None], m[None, :]])
    us = np.ascontiguousarray(tab["Us"][:Ls, :Ls])
    return sw.Geometry(dict(L=Ls, Uh=uh, Us=us))


_G = {}


def _work(seed):
    a = _G["args"]
    st = run_sample(seed, a.mode, a.nsweeps, a.T0, a.T1, _G["geo"], sw.LAM, sw.NU0, sw.XDOP)
    st["meta"] = np.array(_G["meta"])
    path = os.path.join(a.out, "s%04d.npz" % seed)
    sw.save_state(path, **st)
    open(os.path.join(a.out, "s%04d.done" % seed), "w").close()
    return seed, st["scal"], st["hist_local"], st["hist_pairs"], st["table"], st["trace"][0]


def summarize(out, seeds, L, log=print):
    """Summary over the finished samples of a set folder; writes summary.npz and prints the numbers of record."""
    rows = []
    hl = np.zeros(NB, dtype=np.int64)
    hp = np.zeros(NB, dtype=np.int64)
    tabs = []
    tr0 = []
    nwall = []
    for seed in seeds:
        p = os.path.join(out, "s%04d.npz" % seed)
        if not os.path.exists(os.path.join(out, "s%04d.done" % seed)):
            continue
        z = np.load(p)
        rows.append(z["scal"])
        hl += z["hist_local"]
        hp += z["hist_pairs"]
        t = z["table"]
        tabs.append(np.column_stack([np.full(len(t), float(seed)), t]))
        tr0.append(z["trace"][0])
        nwall.append(np.mean(z["init_pos"] // L != z["pos"] // L))
    if not rows:
        log("no finished samples")
        return None
    scal = np.array(rows)
    tab = np.vstack(tabs)
    tr0 = np.array(tr0)
    ns = len(rows)
    ncu = L * L * ns
    edges = 10.0 ** (LOG0 + 0.25 * np.arange(NB + 1))
    lo, hi = 0.1 * sw.KELVIN, 10.0 * sw.KELVIN
    sel = (tab[:, 1] >= lo) & (tab[:, 1] < hi)
    per = np.array([np.sum(sel & (tab[:, 0] == s)) for s in scal[:, 0]]) / ((hi - lo) * L * L)
    dens = sel.sum() / ((hi - lo) * ncu)
    derr = per.std(ddof=1) / math.sqrt(ns) if ns > 1 else float("nan")
    gap = scal[:, 7] - scal[:, 6]
    tmp = os.path.join(out, "summary.npz.tmp")
    with open(tmp, "wb") as f:
        np.savez_compressed(f, scal=scal, scal_names=np.array(sw.SCAL_NAMES), hist_local=hl, hist_pairs=hp, table=tab,
                            trace_first=tr0, share_changed_wall=np.array(nwall), density_per_sample=per)
    os.replace(tmp, os.path.join(out, "summary.npz"))
    log("samples %d; checks: potential %.2e eV, identity %.2e eV, energy kept minus recomputed %.2e eV" %
        (ns, scal[:, 4].max(), scal[:, 5].max(), np.abs(scal[:, 16]).max()))
    log("start of the cooling (first block of sweeps): accepted share of attempted moves %.4f; share of accepted moves that change wall %.4f" %
        (tr0[:, 3].mean(), tr0[:, 4].mean()))
    log("energy after the quench: %.6f eV per sample = %.4f meV per Cu = %.4f meV per hole" %
        (scal[:, 17].mean(), 1e3 * scal[:, 17].mean() / (L * L), 1e3 * scal[:, 17].mean() / scal[0, 15]))
    log("holes per wall min %d max %d; quench passes mean %.1f, quench moves mean %.1f; share of holes that changed wall %.4f" %
        (scal[:, 13].min(), scal[:, 14].max(), scal[:, 2].mean(), scal[:, 3].mean(), np.mean(nwall)))
    log("pairs (occupied, empty on any wall) with negative energy per sample: mean %.1f" % scal[:, 10].mean())
    log("gap = lowest empty minus highest occupied level, meV: mean %.3f  min %.3f  max %.3f" %
        (1e3 * gap.mean(), 1e3 * gap.min(), 1e3 * gap.max()))
    log("density of local moves per eV per Cu by quarter decade (local; all pairs):")
    for b in range(NB):
        if edges[b + 1] <= 0.2:
            w = edges[b + 1] - edges[b]
            log("  %.3e to %.3e eV   local %10.4f +- %-9.4f   pairs %12.4f" %
                (edges[b], edges[b + 1], hl[b] / (w * ncu), math.sqrt(max(hl[b], 1)) / (w * ncu), hp[b] / (w * ncu)))
    log("local moves between 0.1 K and 10 K: %d; density %.4f +- %.4f per eV per Cu (error = spread over samples / sqrt(samples))" %
        (sel.sum(), dens, derr))
    if sel.sum():
        same = tab[sel, 2] == 0
        log("share along the same wall %.3f; shifts 1, 2, 3 on the same wall: %s" %
            (same.mean(), [int(((np.abs(tab[sel, 3]) == n) & same).sum()) for n in (1, 2, 3)]))
    log("seconds per sample: cooling mean %.1f max %.1f; total mean %.1f" % (scal[:, 18].mean(), scal[:, 18].max(), scal[:, 19].mean()))
    return dict(density=dens, density_err=derr, n=int(sel.sum()), samples=ns)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", type=int, default=0)
    ap.add_argument("--nsweeps", type=int, default=20000)
    ap.add_argument("--nsamp", type=int, default=128)
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--T0", type=float, default=0.05)
    ap.add_argument("--T1", type=float, default=1e-4)
    a = ap.parse_args()
    t0 = time.time()
    tab = sw.load_tables(a.table)
    geo = sw.Geometry(tab)
    L = geo.L
    os.makedirs(a.out, exist_ok=True)
    opts = dict(L=L, mode=a.mode, nsweeps=a.nsweeps, T0=a.T0, T1=a.T1, table=tab["name"], table_md5=tab["md5"],
                lam=sw.LAM, nu0=sw.NU0, xdop=sw.XDOP, program=STAMP, core=sw.STAMP)
    sj = os.path.join(a.out, "set.json")
    if os.path.exists(sj):
        old = json.load(open(sj))
        for k in ("L", "mode", "nsweeps", "T0", "T1", "table_md5"):
            if old.get(k) != opts[k]:
                sys.exit("set folder holds a set with other options (%s: %s against %s): %s" % (k, old.get(k), opts[k], a.out))
    else:
        tmp = sj + ".tmp"
        with open(tmp, "w") as f:
            json.dump(dict(opts, seed0=a.seed0, nsamp=a.nsamp), f, indent=1)
        os.replace(tmp, sj)
    meta = ["%s=%s" % (k, v) for k, v in opts.items()] + ["host=%s" % socket.gethostname(), "EC=%.8f" % sw.EC]
    sym = sw.table_symmetry(tab)
    print("%s, %s; numpy %s; table %s md5 %s; L = %d" % (STAMP, sw.STAMP, np.__version__, tab["name"], tab["md5"], L))
    print("U_h along the wall, meV: " + "  ".join("n=%d: %.4f" % (n, 1e3 * geo.K[0, n]) for n in (1, 2, 3, 4, 5, 6, 8)))
    print("U_h across walls (4 a): %.4f meV; lam/L = %.4f meV; Sr at the nearest and next plaquette centre: %.3f, %.3f meV" %
          (1e3 * geo.K[1, 0], 1e3 * sw.LAM / L, 1e3 * tab["Us"][0, 0], 1e3 * tab["Us"][0, 2]))
    print("table symmetry violations, eV: %s" % sym)
    seeds = [a.seed0 + n for n in range(a.nsamp)]
    todo = [s for s in seeds if not os.path.exists(os.path.join(a.out, "s%04d.done" % s))]
    # compile before the fork, on a small lattice cut from the table
    run_sample(12345, a.mode, 2, a.T0, a.T1, small_geometry(tab), sw.LAM, sw.NU0, sw.XDOP)
    print("tables and compilation %.1f s; mode %d, sweeps %d, T0 %g eV, T1 %g eV, samples %d (to do %d), cores %d" %
          (time.time() - t0, a.mode, a.nsweeps, a.T0, a.T1, a.nsamp, len(todo), a.cores))
    sys.stdout.flush()
    _G["args"] = a
    _G["geo"] = geo
    _G["meta"] = meta
    t1 = time.time()
    if todo:
        ctx = mp.get_context("fork")
        with ctx.Pool(processes=min(a.cores, len(todo))) as pool:
            n = 0
            for r in pool.imap_unordered(_work, todo):
                n += 1
                if n % max(1, a.cores // 8) == 0 or n == len(todo):
                    print("[%d/%d] wall %.0fs  seed %d: %.1f s, accepted share at the start %.4f" %
                          (n, len(todo), time.time() - t1, r[0], r[1][19], r[5][3]))
                    sys.stdout.flush()
    summarize(a.out, seeds, L)
    print("set %s done; total wall %.0f s" % (a.out, time.time() - t0))


if __name__ == "__main__":
    main()
