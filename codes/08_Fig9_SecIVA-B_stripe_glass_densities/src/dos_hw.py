#!/usr/bin/env python3
"""dos_hw.py: quantum two-level systems of one wall hole in the quenched states of the stripe glass
(Eq. (Hw) of the paper).

Purpose
    Classical model, tables, geometry: header of dos_common.py and FORMAT.md (folder 06_Fig7_SecIVA_stripe_glass_annealing/src).
    For every wall hole (saved site y0 on wall w), all other holes fixed:
        H_w = sum_i V_i |i><i| - t_w sum_i ( |i><i+1| + |i+1><i| )
        i:    the sites of the wall strictly between the two neighbouring holes of the same wall (open chain; the
              neighbouring holes are hard ends). n sites.
        V_i:  E_cl(hole at i) - E_cl(hole at y0) = (Vf[i] - Uh(i - y0)) - (Vf[y0] - Uh[0, 0])   (dos_common).
        t_w:  hop amplitude along the wall, a parameter; values of --tw in meV (default 0, 0.3, 1, 3, 10, 30, 61).
              t_w = 0 is the classical limit: the levels are the V_i.
    Levels E_0 < E_1 < ... of each chain. The two lowest levels of each hole form a two-level system with
    splitting E = E_1 - E_0 (the definition of the paper; holes with a chain of one site have none).

    Pair analysis: y = site offset from y0. In the space of the two lowest states the rotation
    psi_L = cos(th) psi_0 + sin(th) psi_1, psi_R = -sin(th) psi_0 + cos(th) psi_1 that makes
    <psi_L|y|psi_R> = 0 (largest distance between the two mean positions), tan(2 th) = 2 y01 / (y00 - y11):
        dist = sqrt((y00 - y11)^2 + 4 y01^2)    distance between the mean positions of psi_L and psi_R, in a
        d_0  = E |sin 2 th| = E * 2 |y01| / dist  tunnel splitting (twice the matrix element of H_w between them)
        bias = E |cos 2 th|                       difference of their mean energies;  E^2 = bias^2 + d_0^2 exactly
        A, B = the site of largest weight of the rotated state of lower and of higher mean energy; pA, pB the weights
        eps  = V_B - V_A                          classical energy of the move A -> B (equal to bias at t_w = 0)
        hops = |B - A|;  E21 = E_2 - E_1 (1e30 for n = 2)
        two_site = 1 when pA > 1/2, pB > 1/2, A != B and E21 >= 5 E (recorded; not used in the density of the paper)
Inputs    --set: a set folder written by sw_cool.py (sNNNN.npz, sNNNN.done, tables.bin, set.json).
Outputs   file dos_hw_<tag>_L<L>_R<samples>_<stamp>.npz in the folder --out (bins of dos_common: 20 per decade in K,
          1e-4 K to 1e4 K):
  cnt_low[t, col]   holes by the bin of E                         -> density of two-level systems (paper)
  cnt_two[t, col]   the same, only two_site = 1
  cnt_all[t, col]   all gaps E_m - E_0, m >= 1 (at t_w = 0: every classical move of the hole inside its chain)
  F_low[t, col]     sum of y01^2 over the entries of cnt_low
  win_*[t, v]       the same three counts in the exact windows 0.1 to 10 K, 0.01 to 10 K, 1 to 30 K, 0.1 to 1 K,
                    1 to 10 K
  size_hist[n]      number of holes whose chain has n sites
  per sample: gap_min_eV[k, t], gap_min_loc[k, t, 0..2] = wall, y0, n; scalars[k, 0..4] = holes, chains of one
      site, chain sites with V_i < 0, smallest V_i off the saved site (eV), chains whose ground state at each t_w is
      centred off the saved site are in gs_off[t]
          file tls_list_<tag>_L<L>_R<samples>_<stamp>.npz: one row per hole and t_w with E < elist (default 600 K):
  li[row, 0..10] = sample index, wall, y0, index of t_w, n, yA, yB (rows on the wall, 0 .. L-1), hops, two_site,
                   pstart, plen
  lf[row, 0..8] = E, eps, d_0, bias, E21 (eV), dist (a), pA, pB, y01 (a)
  for rows with E < eprod (default 100 K) the two lowest states site by site, entries prod_*[pstart : pstart + plen]
  (plen = 0 otherwise): prod_y = row of the site on the wall (0 .. L-1; lattice site x = 4 wall, y = prod_y),
  prod_val = psi_1(i) psi_0(i), prod_diff = psi_1(i)^2 - psi_0(i)^2; only sites where one of the two exceeds 1e-4
  in size. The overall sign of prod_val of a row is arbitrary.
  tw_meV, sample_ids (seed of each sample index), columns named in li_names, lf_names.
  Densities: counts / (samples * L^2 * bin width), per K per Cu; divide by 8.617333e-5 for per eV per Cu.
Usage     python3 src/dos_hw.py --set <set folder> --cores 16 --tag <set name> --out <folder> [--tw 0,0.3,1,3,10,30,61]
          (the options --old and --wsdir read results of an earlier program that is not part of this folder)
Needs     numpy, numba, dos_common.py in the same folder.
Authors: see the paper.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
           "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse
import math
import multiprocessing as mp
import sys
import time

import numpy as np
from numba import njit

import dos_common as dc
from dos_common import NB, kbin

G = {}
NLI, NLF = 11, 9
LI_NAMES = ["sample", "wall", "y0", "itw", "n", "yA", "yB", "hops", "two_site", "pstart", "plen"]
LF_NAMES = ["E_eV", "eps_eV", "d0_eV", "bias_eV", "E21_eV", "dist_a", "pA", "pB", "y01_a"]


@njit(cache=False)
def chain_eps(V, Uh, L, w, y0, dm, dp):
    """V_i on the chain of the hole at (w, y0). Offsets j = -(dm-1) .. dp-1 from y0."""
    n = dm + dp - 1
    eps = np.empty(n)
    u0 = V[w, y0] - Uh[0, 0]
    for s in range(n):
        j = s - (dm - 1)
        eps[s] = V[w, (y0 + j) % L] - Uh[j % L, 0] - u0
    return eps


@njit(cache=False)
def pair(ev, vec, n, j0):
    """Pair analysis of the two lowest states. j0 = index of the saved site in the chain.
    Returns E, d0, bias, dist, sA, sB (chain indices), pA, pB, y01, E21, c0 (mean offset of the ground state)."""
    E = ev[1] - ev[0]
    y00 = 0.0
    y11 = 0.0
    y01 = 0.0
    for s in range(n):
        j = s - j0
        y00 += j * vec[s, 0] ** 2
        y11 += j * vec[s, 1] ** 2
        y01 += j * vec[s, 0] * vec[s, 1]
    dist = math.sqrt((y00 - y11) ** 2 + 4.0 * y01 * y01)
    if dist > 1.0e-300:
        s2 = 2.0 * y01 / dist
        c2 = (y00 - y11) / dist
    else:
        s2 = 0.0
        c2 = 1.0
    th = 0.5 * math.atan2(s2, c2)
    c = math.cos(th)
    s_ = math.sin(th)
    eL = c * c * ev[0] + s_ * s_ * ev[1]
    eR = s_ * s_ * ev[0] + c * c * ev[1]
    kL = 0
    kR = 0
    pL = -1.0
    pR = -1.0
    for s in range(n):
        a = (c * vec[s, 0] + s_ * vec[s, 1]) ** 2
        b = (-s_ * vec[s, 0] + c * vec[s, 1]) ** 2
        if a > pL:
            pL = a
            kL = s
        if b > pR:
            pR = b
            kR = s
    if eL <= eR:
        sA, sB, pA, pB = kL, kR, pL, pR
    else:
        sA, sB, pA, pB = kR, kL, pR, pL
    E21 = ev[2] - ev[1] if n >= 3 else 1.0e30
    return E, E * abs(s2), E * abs(c2), dist, sA, sB, pA, pB, y01, E21, y00


@njit(cache=False)
def process(occ, V, Uh, tws, kev, win_lo, win_hi, elist, eprod, L, nw):
    nt = tws.size
    nwin = win_lo.size
    cnt_low = np.zeros((nt, NB + 2), np.int64)
    cnt_two = np.zeros((nt, NB + 2), np.int64)
    cnt_all = np.zeros((nt, NB + 2), np.int64)
    F_low = np.zeros((nt, NB + 2))
    win_low = np.zeros((nt, nwin), np.int64)
    win_two = np.zeros((nt, nwin), np.int64)
    win_all = np.zeros((nt, nwin), np.int64)
    size_hist = np.zeros(L + 1, np.int64)
    gmin = np.full(nt, 1.0e9)
    gloc = np.zeros((nt, 3), np.int64)
    sc = np.zeros(4)
    sc[3] = 1.0e9
    gs_off = np.zeros(nt, np.int64)
    nh = 0
    for w in range(nw):
        for y in range(L):
            if occ[w, y] == 1:
                nh += 1
    li = np.zeros((nh * nt, NLI), np.int32)
    lf = np.zeros((nh * nt, NLF))
    nl = 0
    pr_y = np.zeros(2 * nw * L * nt, np.int32)
    pr_v = np.zeros(2 * nw * L * nt)
    pr_d = np.zeros(2 * nw * L * nt)
    npr = 0
    rows = np.zeros(L, np.int64)
    for w in range(nw):
        nhw = 0
        for y in range(L):
            if occ[w, y] == 1:
                rows[nhw] = y
                nhw += 1
        for k in range(nhw):
            y0 = rows[k]
            if nhw == 1:
                dm = L // 2
                dp = L - L // 2 + 1
            else:
                dm = (y0 - rows[(k - 1) % nhw]) % L
                dp = (rows[(k + 1) % nhw] - y0) % L
            n = dm + dp - 1
            sc[0] += 1
            size_hist[n] += 1
            if n == 1:
                sc[1] += 1
                continue
            eps = chain_eps(V, Uh, L, w, y0, dm, dp)
            j0 = dm - 1
            for s in range(n):
                if s != j0:
                    if eps[s] < 0.0:
                        sc[2] += 1
                    if eps[s] < sc[3]:
                        sc[3] = eps[s]
            for t in range(nt):
                H = np.zeros((n, n))
                for s in range(n):
                    H[s, s] = eps[s]
                    if s + 1 < n:
                        H[s, s + 1] = -tws[t]
                        H[s + 1, s] = -tws[t]
                ev, vec = np.linalg.eigh(H)
                for m in range(1, n):
                    gap = ev[m] - ev[0]
                    cnt_all[t, kbin(gap / kev)] += 1
                    for v in range(nwin):
                        if gap >= win_lo[v] and gap < win_hi[v]:
                            win_all[t, v] += 1
                E, d0, bias, dist, sA, sB, pA, pB, y01, E21, c0 = pair(ev, vec, n, j0)
                two = 1 if (pA > 0.5 and pB > 0.5 and sA != sB and E21 >= 5.0 * E) else 0
                b = kbin(E / kev)
                cnt_low[t, b] += 1
                F_low[t, b] += y01 * y01
                if two == 1:
                    cnt_two[t, b] += 1
                for v in range(nwin):
                    if E >= win_lo[v] and E < win_hi[v]:
                        win_low[t, v] += 1
                        if two == 1:
                            win_two[t, v] += 1
                if abs(c0) > 0.5:
                    gs_off[t] += 1
                if E < gmin[t]:
                    gmin[t] = E
                    gloc[t, 0] = w
                    gloc[t, 1] = y0
                    gloc[t, 2] = n
                if E < elist:
                    li[nl, 0] = 0
                    li[nl, 1] = w
                    li[nl, 2] = y0
                    li[nl, 3] = t
                    li[nl, 4] = n
                    li[nl, 5] = (y0 + sA - j0) % L
                    li[nl, 6] = (y0 + sB - j0) % L
                    li[nl, 7] = abs(sB - sA)
                    li[nl, 8] = two
                    lf[nl, 0] = E
                    lf[nl, 1] = eps[sB] - eps[sA]
                    lf[nl, 2] = d0
                    lf[nl, 3] = bias
                    lf[nl, 4] = E21
                    lf[nl, 5] = dist
                    lf[nl, 6] = pA
                    lf[nl, 7] = pB
                    lf[nl, 8] = y01
                    li[nl, 9] = npr
                    if E < eprod:
                        for s in range(n):
                            pv = vec[s, 1] * vec[s, 0]
                            pd = vec[s, 1] ** 2 - vec[s, 0] ** 2
                            if abs(pv) > 1.0e-4 or abs(pd) > 1.0e-4:
                                pr_y[npr] = (y0 + s - j0) % L
                                pr_v[npr] = pv
                                pr_d[npr] = pd
                                npr += 1
                    li[nl, 10] = npr - li[nl, 9]
                    nl += 1
    return (cnt_low, cnt_two, cnt_all, F_low, win_low, win_two, win_all, size_hist, gmin, gloc, sc, gs_off, li[:nl], lf[:nl],
            pr_y[:npr], pr_v[:npr], pr_d[:npr])


def one(k):
    tab = G["tab"]
    L, Uh, Us = tab["L"], tab["Uh"], tab["Us"]
    occ, px, py, Vst, ctab = G["states"].get(k)
    nw = occ.shape[0]
    V = dc.wall_potential(occ, px, py, Uh, Us, L, nw)
    res = process(occ, V, Uh, G["tws"], G["kev"], G["win_lo"], G["win_hi"], G["elist"], G["eprod"], L, nw)
    res[12][:, 0] = k
    return (k,) + res


def test_case(k, w):
    """Sample k, wall w, the hole at the lowest row: rows of its chain, V_i, levels per t_w."""
    tab = G["tab"]
    L, Uh, Us = tab["L"], tab["Uh"], tab["Us"]
    occ, px, py, Vst, ctab = G["states"].get(k)
    nw = occ.shape[0]
    V = dc.wall_potential(occ, px, py, Uh, Us, L, nw)
    rows = np.flatnonzero(occ[w])
    y0 = int(rows[0])
    dm = int((y0 - rows[-1]) % L) if rows.size > 1 else L // 2
    dp = int((rows[1] - y0) % L) if rows.size > 1 else L - L // 2 + 1
    eps = chain_eps(V, Uh, L, w, y0, dm, dp)
    site_rows = (y0 + np.arange(-(dm - 1), dp)) % L
    n = eps.size
    lev = np.zeros((G["tws"].size, n))
    for t, tw in enumerate(G["tws"]):
        lev[t] = np.linalg.eigvalsh(np.diag(eps) - tw * (np.eye(n, k=1) + np.eye(n, k=-1)))
    # the classical energies against E_cl by direct double sums
    E0 = dc.energy_direct(occ, px, py, Uh, Us, L, nw, G["lam"], G["nu0"])
    worst = 0.0
    for s in range(n):
        o2 = occ.copy()
        o2[w, y0] = 0
        o2[w, site_rows[s]] = 1
        worst = max(worst, abs(dc.energy_direct(o2, px, py, Uh, Us, L, nw, G["lam"], G["nu0"]) - E0 - eps[s]))
    return y0, site_rows, eps, lev, worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="", help="set folder of FORMAT.md (sNNNN.npz, tables.bin)")
    ap.add_argument("--tables", default="", help="table file (default: tables.bin of the set folder; with --old: the tables of that program rebuilt)")
    ap.add_argument("--old", default="", help="result npz of wallsea_v2.py, mode walls (test against earlier numbers)")
    ap.add_argument("--wsdir", default="", help="folder that holds wallsea_v2.py (with --old)")
    ap.add_argument("--nsamp", type=int, default=0, help="number of samples, 0 = all")
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--tw", default="0,0.3,1,3,10,30,61", help="hop amplitudes in meV")
    ap.add_argument("--elistK", type=float, default=600.0, help="pairs with E below this (K) go into the list")
    ap.add_argument("--lam", type=float, default=-1.0, help="stiffness lam of the wall term in eV (default: set.json of the set, else 0.37); "
                    "it does not enter V_i (moves along one wall), only the check against the direct sums")
    ap.add_argument("--eprodK", type=float, default=100.0, help="listed pairs with E below this (K) get their states site by site")
    ap.add_argument("--evk", type=float, default=0.0, help="kelvin per eV (default 1/8.617333e-5)")
    ap.add_argument("--tag", default="run")
    ap.add_argument("--out", default="results")
    a = ap.parse_args()
    t0 = time.time()
    kev = dc.K_EV if a.evk <= 0 else 1.0 / a.evk
    tw_meV = np.array([float(x) for x in a.tw.split(",")])
    states = dc.States(set_dir=a.set or None, old_npz=a.old or None, nsamp=a.nsamp)
    if a.old and not a.tables:
        tab = dc.old_tables(a.wsdir, states.P)
    else:
        tab = dc.load_tables(a.tables or os.path.join(a.set, "tables.bin"))
    L, nw, ns = states.L, states.nw, states.n
    if tab["L"] != L:
        sys.exit("table L %d, states L %d" % (tab["L"], L))
    Uh, Us = tab["Uh"], tab["Us"]
    win_lo = np.array([0.1 * kev, 0.01 * kev, 1.0 * kev, 0.1 * kev, 1.0 * kev])
    win_hi = np.array([10.0 * kev, 10.0 * kev, 30.0 * kev, 1.0 * kev, 10.0 * kev])
    nwin = win_lo.size
    G.update(tab=tab, states=states, kev=kev, win_lo=win_lo, win_hi=win_hi, elist=a.elistK * kev,
             eprod=min(a.eprodK, a.elistK) * kev, tws=tw_meV * 1.0e-3)
    G["lam"], G["nu0"] = dc.set_params(a.set, a.lam)
    print("dos_hw: source %s (%s), samples %d, L %d, walls %d, table %s md5 %s, t_w (meV) %s" %
          (states.source, states.kind, ns, L, nw, tab["name"], tab["md5"], tw_meV.tolist()))
    print("two holes at 1, 2, 3 sites along a wall: %.4f, %.4f, %.4f meV; nearest Sr: %.4f meV; 1 K = %.6e eV" %
          (1e3 * Uh[1, 0], 1e3 * Uh[2, 0], 1e3 * Uh[3, 0], 1e3 * Us[0, 0], kev))
    y0, site_rows, eps, lev, worst = test_case(0, 0)
    print("test case: sample 0, wall 0, hole at row %d, chain of %d sites; largest |V_i - direct double sums| = %.3e eV" %
          (y0, eps.size, worst))
    for r, e in zip(site_rows, eps):
        print("  row %4d  V_i = %.9f meV" % (int(r), e * 1e3))
    for t, tw in enumerate(tw_meV):
        print("  t_w = %6.2f meV: levels minus E_0 (meV): " % tw + " ".join("%.6f" % ((x - lev[t, 0]) * 1e3) for x in lev[t]))
    one(0)                                                    # compile before the fork
    print("setup and compilation %.1f s; cores %d" % (time.time() - t0, a.cores))
    sys.stdout.flush()
    os.makedirs(a.out, exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    stem = "%s_L%d_R%d_%s" % (a.tag, L, ns, stamp)
    path = os.path.join(a.out, "dos_hw_" + stem + ".npz")
    lpath = os.path.join(a.out, "tls_list_" + stem + ".npz")
    nt = tw_meV.size
    acc = dict(cnt_low=np.zeros((nt, NB + 2), np.int64), cnt_two=np.zeros((nt, NB + 2), np.int64),
               cnt_all=np.zeros((nt, NB + 2), np.int64), F_low=np.zeros((nt, NB + 2)),
               win_low=np.zeros((nt, nwin), np.int64), win_two=np.zeros((nt, nwin), np.int64),
               win_all=np.zeros((nt, nwin), np.int64), size_hist=np.zeros(L + 1, np.int64),
               gs_off=np.zeros(nt, np.int64))
    gap_min = np.full((ns, nt), np.nan)
    gap_loc = np.zeros((ns, nt, 3), np.int64)
    scal = np.full((ns, 4), np.nan)
    lis = [None] * ns
    lfs = [None] * ns
    prs = [None] * ns
    keys = ["cnt_low", "cnt_two", "cnt_all", "F_low", "win_low", "win_two", "win_all", "size_hist"]
    t1 = time.time()
    with mp.get_context("fork").Pool(processes=min(a.cores, ns)) as pool:
        for done, r in enumerate(pool.imap_unordered(one, range(ns), chunksize=1), 1):
            k = r[0]
            for i, key in enumerate(keys):
                acc[key] += r[1 + i]
            gap_min[k] = r[9]
            gap_loc[k] = r[10]
            scal[k] = r[11]
            acc["gs_off"] += r[12]
            lis[k] = r[13]
            lfs[k] = r[14]
            prs[k] = (r[15], r[16], r[17])
            if done % max(1, ns // 16) == 0 or done == ns:
                print("[%d/%d] wall %.0fs" % (done, ns, time.time() - t1))
                sys.stdout.flush()
    ncu = ns * L * L
    meta = dict(tw_meV=tw_meV, edges_K=dc.EDGES_K, kev=kev, L=L, nw=nw, nsamp=ns, ncu=ncu, sample_ids=states.ids,
                source=states.source, table_name=tab["name"], table_md5=tab["md5"], win_lo_eV=win_lo, win_hi_eV=win_hi,
                elist_eV=a.elistK * kev, lam_eV=G["lam"], nu0=G["nu0"], eprod_eV=min(a.eprodK, a.elistK) * kev, prog_md5=dc.prog_md5("dos_common.py", "dos_hw.py"))
    dc.save_npz(path, gap_min_eV=gap_min, gap_min_loc=gap_loc, scalars=scal, test_row0=y0, test_rows=site_rows,
                test_V_eV=eps, test_levels_eV=lev, test_direct=worst, **acc, **meta)
    print("saved %s" % path)
    off = 0
    for k in range(ns):                                       # offsets of the site-by-site entries in the joined arrays
        lis[k][:, 9] += off
        off += prs[k][0].size
    dc.save_npz(lpath, li=np.concatenate(lis), lf=np.concatenate(lfs), li_names=np.array(LI_NAMES),
                lf_names=np.array(LF_NAMES), prod_y=np.concatenate([x[0] for x in prs]),
                prod_val=np.concatenate([x[1] for x in prs]), prod_diff=np.concatenate([x[2] for x in prs]),
                holes_per_sample=scal[:, 0].astype(np.int64), **meta)
    print("saved %s" % lpath)
    sh = acc["size_hist"]
    nn = np.arange(L + 1)
    print("holes per sample %.1f; chains of one site %.4f of all; mean chain %.3f sites; longest %d; chain sites with "
          "V_i < 0: %d; smallest V_i off the saved site %.6f meV" %
          (scal[:, 0].mean(), scal[:, 1].sum() / scal[:, 0].sum(), (nn * sh).sum() / sh.sum(), int(nn[sh > 0].max()),
           int(scal[:, 2].sum()), scal[:, 3].min() * 1e3))
    n2 = int(sh[2:].sum())
    print("share of chains of 2 or more sites with the ground state centred off the saved site: " +
          "  ".join("%g meV: %.4f" % (tw, acc["gs_off"][t] / n2) for t, tw in enumerate(tw_meV)))
    names = ["0.1 to 10 K", "0.01 to 10 K", "1 to 30 K", "0.1 to 1 K", "1 to 10 K"]
    for v in range(nwin):
        wd = (win_hi[v] - win_lo[v]) * ncu
        print("window %s: two-level systems (lowest pair of every hole) per eV per Cu [per K per Cu] (counts); two-site "
              "pairs only; all gaps" % names[v])
        for t, tw in enumerate(tw_meV):
            n = acc["win_low"][t, v]
            print("  t_w = %6.2f meV   %9.4f [%.4e] (%d)   %9.4f (%d)   %9.4f (%d)" %
                  (tw, n / wd, n / wd * kev, n, acc["win_two"][t, v] / wd, acc["win_two"][t, v],
                   acc["win_all"][t, v] / wd, acc["win_all"][t, v]))
    for t, tw in enumerate(tw_meV):
        g = gap_min[:, t]
        j = int(np.argmin(g))
        print("t_w = %6.2f meV: smallest splitting %.5e K (sample index %d, wall %d, row %d, chain of %d sites); "
              "median over samples of the smallest %.4e K" %
              (tw, g[j] / kev, j, gap_loc[j, t, 0], gap_loc[j, t, 1], gap_loc[j, t, 2], np.median(g) / kev))
    print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
