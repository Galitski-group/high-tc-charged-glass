#!/usr/bin/env python
"""multi_moves.py: moves and two-level systems of n = 1, 2, 3 holes in the stripe glass.

Purpose
    For every sample of a set of quenched states of the stripe glass: the classical moves of one, two and three holes
    with their energies, and the two lowest levels of every group of one, two and three neighbouring holes of one wall
    for six values of the hop t_w. Definitions, counted classes and cuts follow.

Model (Eq. (Ecl) of the paper; tables, geometry and state files: FORMAT.md and sw_core.py of 06_Fig7_SecIVA_stripe_glass_annealing/src):
    E_cl = (1/2) sum_{i != j} h_i h_j U_ij - sum_{i,l} h_i Us_il + sum_w (lam/2L) (N_w - nu0 L)^2
    h_i = 0, 1: hole on wall site i = w L + y (wall w is the column x = 4 w);  l: Sr ions;  N_w: holes on wall w.
    A = the quenched arrangement read from a sample file.  V_i = -sum_l Us_il + sum_{j != i} h_j U_ij (all wall sites).
    Allowed move of one hole (the list of the annealing of the paper, 20 per hole): 1, 2, 3 sites along its wall either way, or to either
    neighbouring wall with a shift of up to 3 sites, onto an empty site.

CLASSICAL
    n-hole move: an arrangement B that differs from A in the sites of exactly n holes: n sites emptied (sources
    i_1..i_n), n sites filled (targets j_1..j_n, all empty in A and all different), each hole having made one allowed
    move. Energy
        eps_n = sum_k [V(j_k) - V(i_k) - U(i_k, j_k)] + sum_{k<l} [U(j_k, j_l) + U(i_k, i_l) - U(j_k, i_l) - U(i_k, j_l)]
                + change of the parabola term                       (identical to sw_core.d_multi; asserted)
    Holes are identical: B is the set of occupied sites. When the same B is reached by several assignments of the
    sources to the targets (every hop allowed), it is counted once.
    Rule "not a sum of cheaper smaller moves": eps_n < energy of every arrangement obtained from A by making some but
    not all of the n displacements, for every assignment (computed with sw_core.d_move and sw_core.d_multi).
    Groups tried (cuts, not definitions): n = 2: every two holes at minimum-image distance <= R2; n = 3: one hole plus
    two holes within R3 of it, each group once. The distance is stored: for n = 2 the distance of the two holes, for
    n = 3 the smallest range at which the group is found (the median of its three distances).
    Counted: kind 0 = all joint moves = every combination of one allowed move per hole of the group (targets empty and
    different; a final arrangement reached by two assignments is counted twice in this kind only), |eps_n| < ECAPALL_K;
    kind 1 = the arrangements B that pass the rule, each once, |eps_n| < ECAP_K; kind 2 = kind 1 with eps < 0;
    kind 3 = kind 0 with eps < 0; kind 4 = kind 1 that are below their parts through the Coulomb interaction of the
    moved holes ("local", defined below). Histograms against |eps_n| (bins below).
    Parabola term and range: the change of sum_w (lam/2L)(N_w - nu0 L)^2 is (lam/2L) sum_w [2 (N_w - nu0 L) dN_w + dN_w^2].
    The linear part is a level of each wall and adds over the moved holes. The quadratic part couples every two holes
    that change the number of holes of the same wall, at any distance along the wall (for example two holes exchanged
    between neighbouring walls gain 2 lam/L against the sum of their one-hole moves). Moves that pass the rule only
    through this part are not local: their number grows with the range R up to the length of the wall and their
    weight per hole falls as 1/L. Kind 4 and the flag `local` of the list leave them out. Local: B passes the rule, and
    in at least one assignment of the holes to the new sites it also passes it when the mutual part of the parabola
    term is left out, that is with eps_n - wp and, for the partial moves of two holes, eps_2 - wp_2, where
    wp = (lam/2L) [sum_w dN_w^2 - sum over the moved holes of their own dN_w^2 (2 per hop between walls)];
    the one-hole energies are unchanged (A is stable against them). List: n = 1 all with |eps_1| < ELIST1_K; n = 2, 3 those that pass the rule, |eps_n| < ELIST_K.

QUANTUM
    n neighbouring holes of one wall (every start hole k: holes k .. k+n-1 in order along the wall), hopping between
    the two holes that bound them (kept fixed), all other holes and the Sr ions frozen:
        H_n = sum_C eps(C) |C><C| - t_w sum_{<C,C'>} ( |C><C'| + |C'><C| )
        C = (s_1 < ... < s_n): sites of the n holes on the segment of M sites strictly between the bounding holes;
        eps(C) = sum_k u(s_k) + sum_{k<l} U(s_l - s_k along the wall) - the same for A,
        u(s) = V(s) - sum_{k in group} U(s, i_k): potential of all other holes and of the Sr ions;
        <C,C'>: one hole moved by one site.  n = 1 is Eq. (Hw) of the paper.
    For each t_w: the two lowest levels E_0, E_1; splitting E = E_1 - E_0.
    Measure of "the two states differ in the positions of n holes": a, b = the two most localized combinations of the
    two levels = the rotation in their span that maximizes sum_k (<s_k>_a - <s_k>_b)^2 (for one hole: the eigenvectors
    of its position in the span); the holes of one wall keep their order, so hole k has its own density rho^k.
    m_k = (1/2) sum_s |rho^k_a(s) - rho^k_b(s)| = moved charge of hole k; m = (1/2) sum_s |rho_a(s) - rho_b(s)| with
    rho = sum_k rho^k. Two columns: "m > n - 0.7" (total moved charge) and
    "every hole moves" (m_k > MKMIN = 0.5 for each of the n holes; the number of record). Also: p_a, p_b = weights of level 0 on a, b; d_0 = E 2 sqrt(p_a p_b);
    asymmetry = E |p_a - p_b|; <1|Y|0>; shift of the mean position of each hole between a and b;
    transition density rho_01(s) = <1|n_s|0> and rho_1(s) - rho_0(s). These details are listed (q_list, q_rho) for the
    pairs with E < ELISTQ_K: every pair for n = 1, only the n-hole systems (either column) for n = 2, 3. The array q_all
    holds E, m and the smallest m_k of every group for every hop (single precision), without any cut.
    Groups with more than DMAX arrangements are skipped and counted. Groups with one arrangement have no second level.

Bins: energy in K (1 K = 8.617333e-5 eV), PER_DEC per decade from 10^LOGK_MIN to 10^LOGK_MAX; column 0 below,
columns 1..NB the bins, column NB+1 above. Densities: counts / (samples * L^2 * bin width).
Output per sample: <out>/mNNNN.npz (written once, atomically) and mNNNN.done. Units: eV, lattice constant a, k_B = 1.

Inputs    --set: a set folder of FORMAT.md (tables.bin and the sample files sNNNN.npz). For the numbers of record these
          are the states written by multi_quench.py. --R2, --R3: ranges of the group searches in lattice constants.
          --dmax: largest number of arrangements of a quantum group. --lam: lambda of the parabola term in eV.
          --qchunks, --qchunk: division of the quantum part of every sample over jobs. --qfrom, --cfrom: an earlier
          output folder of the same set whose quantum or classical part is reused.
Outputs   per sample <out>/mNNNN.npz and the marker mNNNN.done; checkpoints cNNNN.npz (classical part) and
          qNNNN_kofK.npz (pieces of the quantum part).
Usage     python3 src/stripes/multi_moves.py --set <set folder> --out <folder> --R2 99 --R3 12 --dmax 1500 --cores 128
Needs     numpy, numba. sw_core.py is imported from ../../../06_Fig7_SecIVA_stripe_glass_annealing/src (path line below).
In comments and output strings of this file the word "draft" means the paper.
Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import argparse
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

STAMP = "multi_moves 20261126-0330"
KELVIN = 8.617333e-5
TW_MEV = np.array([0.3, 1.0, 3.0, 10.0, 30.0, 61.0])
LOGK_MIN, LOGK_MAX, PER_DEC = -3.0, 4.0, 8
NB = int(round((LOGK_MAX - LOGK_MIN) * PER_DEC))
ECAP_K = 1000.0               # moves of 2, 3 holes are tested by the rule (and binned when they pass) below this |eps|
ECAPALL_K = 10.0 ** 2.5       # 316 K: all joint moves (no rule) are binned below this |eps|
ELIST_K = 600.0               # classical list: moves of 2, 3 holes that pass the rule with |eps| below this
ELIST1_K = 100.0              # classical list: one-hole moves below this (to 600 K they are in the files of dos_moves.py)
ELISTQ_K = 100.0              # quantum list with densities: splittings below this; q_all holds every splitting
WINDOWS_K = np.array([[0.1, 10.0], [0.01, 10.0], [1.0, 30.0]])
NCC = 15                      # columns of the classical list
NQC = 25                      # columns of the quantum list
MKMIN = 0.5                   # a hole "moves" between the two states when its own moved charge exceeds this
CLASSICAL_COLS = ("n eps_eV submin_eV range_a nassign i1 j1 i2 j2 i3 j3 check_eV move_index wallquad_eV local").split()
QUANTUM_COLS = ("n tw_index E_eV d0_eV asym_eV m Y01 wall yL M dim sA1 sA2 sA3 shift1 shift2 shift3 wA0 E0_eV "
                "rho_ptr dY0 p_a mk1 mk2 mk3").split()
PERMS = np.array([[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]], dtype=np.int64)


@njit(cache=False)
def ebin(e):
    """Bin of an energy e >= 0 (eV)."""
    ek = e / KELVIN
    if ek <= 0.0:
        return 0
    b = int(math.floor((math.log10(ek) - LOGK_MIN) * PER_DEC))
    if b < 0:
        return 0
    if b >= NB:
        return NB + 1
    return b + 1


@njit(cache=False)
def allowed(i, j, L, nw):
    """True when i -> j is one of the 20 moves of the draft (geometry only)."""
    wi = i // L
    wj = j // L
    dw = wj - wi
    if dw < 0:
        dw += nw
    dy = (j - wj * L) - (i - wi * L)
    if dy < 0:
        dy = -dy
    if dy > L - dy:
        dy = L - dy
    if dw == 0:
        return dy >= 1 and dy <= 3
    if dw == 1 or dw == nw - 1:
        return dy <= 3
    return False


@njit(cache=False)
def dist2(i, j, L, nw):
    """Squared minimum-image distance of two wall sites, in a^2 (walls 4 a apart)."""
    wi = i // L
    wj = j // L
    dw = wj - wi
    if dw < 0:
        dw = -dw
    if dw > nw - dw:
        dw = nw - dw
    dy = (j - wj * L) - (i - wi * L)
    if dy < 0:
        dy = -dy
    if dy > L - dy:
        dy = L - dy
    return 16.0 * dw * dw + 1.0 * dy * dy


@njit(cache=False)
def wall_term(ws, wd, n, Nw, c2, n0):
    """Change of the parabola term for n displacements from walls ws[k] to walls wd[k]."""
    d = 0.0
    for k in range(2 * n):
        w = ws[k] if k < n else wd[k - n]
        first = True
        for q in range(k):
            wq = ws[q] if q < n else wd[q - n]
            if wq == w:
                first = False
                break
        if first:
            dn = 0
            for q in range(n):
                if ws[q] == w:
                    dn -= 1
                if wd[q] == w:
                    dn += 1
            if dn != 0:
                a = Nw[w] - n0
                d += c2 * ((a + dn) ** 2 - a * a)
    return d


@njit(cache=False)
def wall_quad(ws, wd, n):
    """sum over walls of (change of the number of holes)^2 for n displacements from walls ws[k] to walls wd[k]."""
    q = 0.0
    for k in range(2 * n):
        w = ws[k] if k < n else wd[k - n]
        first = True
        for p in range(k):
            wp = ws[p] if p < n else wd[p - n]
            if wp == w:
                first = False
                break
        if first:
            dn = 0
            for p in range(n):
                if ws[p] == w:
                    dn -= 1
                if wd[p] == w:
                    dn += 1
            q += dn * dn
    return q


@njit(cache=False)
def wcount(win, n, kind, e):
    ek = e / KELVIN
    for v in range(WINDOWS_K.shape[0]):
        if ek >= WINDOWS_K[v, 0] and ek < WINDOWS_K[v, 1]:
            win[n - 1, kind, v] += 1


@njit(cache=False)
def classical(pos, occ, hid, V, K, L, nw, Nw, c2, n0, mdw, mdy, R2, R3, maxlist):
    nh = pos.size
    ecap = ECAP_K * KELVIN
    ecapall = ECAPALL_K * KELVIN
    elist = ELIST_K * KELVIN
    elist1 = ELIST1_K * KELVIN
    hist = np.zeros((3, 5, NB + 2), np.int64)
    win = np.zeros((3, 5, WINDOWS_K.shape[0]), np.int64)
    conv = np.zeros((3, 4, 128), np.int64)     # [n-1, 0: rule, |eps| < ecap; 1: rule, 0.1 to 10 K; 2, 3: the same, local; ceil(range)]
    lst = np.zeros((maxlist, NCC))
    nl = 0
    lost = 0
    cnt = np.zeros(12, np.int64)   # 0 pairs, 1 joint2 tried, 2 joint2 in range (each B once), 3 triples, 4 joint3 tried,
    #                                5 joint3 in range (each B once), 6 n=1 moves, 7 n=1 moves with eps <= 0,
    #                                8 duplicates dropped n=2, 9 duplicates dropped n=3, 10 checked against d_multi
    chk = 0.0
    # ---- free moves of every hole
    tgt = np.full((nh, 20), -1, np.int64)
    dC = np.zeros((nh, 20))
    d1 = np.zeros((nh, 20))
    for h in range(nh):
        i = pos[h]
        for m in range(20):
            j = sw.target(i, m, L, nw, mdw, mdy)
            if occ[j] == 0:
                tgt[h, m] = j
                dC[h, m] = V[j] - V[i] - sw.pair_u(i, j, K, L, nw)
                d1[h, m] = sw.d_move(i, j, V, K, L, nw, Nw, c2, n0)
    # ---- n = 1
    for h in range(nh):
        for m in range(20):
            if tgt[h, m] < 0:
                continue
            e = d1[h, m]
            cnt[6] += 1
            ae = abs(e)
            b = ebin(ae)
            hist[0, 0, b] += 1
            hist[0, 1, b] += 1
            hist[0, 4, b] += 1
            wcount(win, 1, 0, ae)
            wcount(win, 1, 1, ae)
            wcount(win, 1, 4, ae)
            if e <= 0.0:
                cnt[7] += 1
                hist[0, 2, b] += 1
                hist[0, 3, b] += 1
            if ae < elist1:
                if nl < maxlist:
                    lst[nl, 0] = 1
                    lst[nl, 1] = e
                    lst[nl, 2] = 1e30
                    lst[nl, 4] = 1
                    lst[nl, 5] = pos[h]
                    lst[nl, 6] = tgt[h, m]
                    lst[nl, 7:11] = -1
                    lst[nl, 12] = m
                    lst[nl, 13] = 0.0 if m < 6 else 2.0 * c2
                    lst[nl, 14] = 1
                    nl += 1
                else:
                    lost += 1
    # ---- n = 2
    # Joint energy without any wall routine in the loops: eps = sum_k d1_k + sum_{k<l} T_kl, with
    # T_kl = U(j_k, j_l) + U(i_k, i_l) - U(j_k, i_l) - U(i_k, j_l) + 2 c2 [d(wd_k, wd_l) + d(ws_k, ws_l) - d(wd_k, ws_l) - d(ws_k, wd_l)]
    # (d = 1 for equal walls, else 0; ws, wd = wall of the source and of the target): the parabola term is quadratic in
    # the changes of N_w, so its part beyond the one-hole terms is a sum over pairs of moves. Asserted against d_multi.
    src = np.zeros(3, np.int64)
    dst = np.zeros(3, np.int64)
    ws = np.zeros(3, np.int64)
    wd = np.zeros(3, np.int64)
    c22 = 2.0 * c2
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
                r = math.sqrt(dx2 + dyi * dyi)
                cnt[0] += 1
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
                        cnt[1] += 1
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
                        ae = abs(e)
                        if ae < ecapall:
                            cnt[2] += 1
                            b = ebin(ae)
                            hist[1, 0, b] += 1
                            wcount(win, 2, 0, ae)
                            if e < 0.0:
                                hist[1, 3, b] += 1
                                wcount(win, 2, 3, ae)
                        if e >= da or e >= db or ae >= ecap:
                            continue
                        smin = min(da, db)
                        alt = allowed(ia, jb, L, nw) and allowed(ib, ja, L, nw)
                        na = 1
                        ws[0] = wa
                        ws[1] = wb
                        wd[0] = wja
                        wd[1] = wjb
                        qb = c2 * wall_quad(ws, wd, 2)
                        # local: in one assignment the move is below its one-hole parts also without the mutual part of the
                        # parabola term, wp = (quadratic part of B) - (quadratic parts of the one-hole moves, 2 c2 per cross-wall hop)
                        wp = qb - (c22 if wja != wa else 0.0) - (c22 if wjb != wb else 0.0)
                        loc = (e - wp) < smin
                        if alt:
                            if ja > jb:
                                cnt[8] += 1
                                continue
                            na = 2
                            x1 = sw.d_move(ia, jb, V, K, L, nw, Nw, c2, n0)
                            x2 = sw.d_move(ib, ja, V, K, L, nw, Nw, c2, n0)
                            wpa = qb - (c22 if wjb != wa else 0.0) - (c22 if wja != wb else 0.0)
                            if (e - wpa) < min(x1, x2):
                                loc = True
                            smin = min(smin, min(x1, x2))
                            if e >= smin:
                                continue
                        src[0] = ia
                        src[1] = ib
                        dst[0] = ja
                        dst[1] = jb
                        ref = sw.d_multi(src, dst, 2, V, K, L, nw, Nw, c2, n0)
                        cnt[10] += 1
                        chk = max(chk, abs(ref - e))
                        b = ebin(ae)
                        hist[1, 1, b] += 1
                        wcount(win, 2, 1, ae)
                        if e < 0.0:
                            hist[1, 2, b] += 1
                            wcount(win, 2, 2, ae)
                        rb = min(int(math.ceil(r - 1e-9)), 127)
                        conv[1, 0, rb] += 1
                        if ae >= 0.1 * KELVIN and ae < 10.0 * KELVIN:
                            conv[1, 1, rb] += 1
                        if loc:
                            hist[1, 4, b] += 1
                            wcount(win, 2, 4, ae)
                            conv[1, 2, rb] += 1
                            if ae >= 0.1 * KELVIN and ae < 10.0 * KELVIN:
                                conv[1, 3, rb] += 1
                        if ae < elist:
                            if nl < maxlist:
                                lst[nl, 0] = 2
                                lst[nl, 1] = e
                                lst[nl, 2] = smin
                                lst[nl, 3] = r
                                lst[nl, 4] = na
                                lst[nl, 5] = ia
                                lst[nl, 6] = ja
                                lst[nl, 7] = ib
                                lst[nl, 8] = jb
                                lst[nl, 9] = -1
                                lst[nl, 10] = -1
                                lst[nl, 11] = ref - e
                                lst[nl, 12] = -1
                                lst[nl, 13] = qb
                                lst[nl, 14] = 1 if loc else 0
                                nl += 1
                            else:
                                lost += 1
    # ---- n = 3
    dw3 = int(math.floor(R3 / 4.0 + 1e-9))
    nbh = np.zeros(4096, np.int64)
    nbd = np.zeros(4096)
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
    jt = np.zeros(3, np.int64)
    al = np.zeros((3, 3), np.bool_)
    s2 = np.zeros(2, np.int64)
    t2 = np.zeros(2, np.int64)
    ws2 = np.zeros(2, np.int64)
    wd2 = np.zeros(2, np.int64)
    q1 = np.zeros(3)
    if R3 > 0.0:
        for c in range(nh):
            ic = pos[c]
            wc = ic // L
            yc = ic - wc * L
            nn = 0
            for dwi in range(-dw3, dw3 + 1):
                wb = (wc + dwi) % nw
                dx2 = 16.0 * dwi * dwi
                dym = int(math.floor(math.sqrt(R3 * R3 - dx2) + 1e-9))
                for dyi in range(-dym, dym + 1):
                    if dwi == 0 and dyi == 0:
                        continue
                    s = wb * L + (yc + dyi) % L
                    if occ[s] == 1:
                        nbh[nn] = hid[s]
                        nbd[nn] = math.sqrt(dx2 + dyi * dyi)
                        nn += 1
            for p in range(nn):
                a = nbh[p]
                for q in range(p + 1, nn):
                    bq = nbh[q]
                    dab = math.sqrt(dist2(pos[a], pos[bq], L, nw))
                    if dab <= R3 + 1e-9:
                        if not (c < a and c < bq):
                            continue
                    # smallest range at which the group is found: the median of the three distances
                    x1 = nbd[p]
                    x2 = nbd[q]
                    x3 = dab
                    rstar = max(min(x1, x2), min(max(x1, x2), x3))
                    cnt[3] += 1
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
                            m01 = min(a0, a1)
                            for f2 in range(nf[2]):
                                j2 = tj[2, f2]
                                if j2 == j0 or j2 == j1:
                                    continue
                                cnt[4] += 1
                                a2 = dd[2, f2]
                                e = e01 + a2 + T02[f0, f2] + T12[f1, f2]
                                ae = abs(e)
                                if ae < ecapall:
                                    cnt[5] += 1
                                    b = ebin(ae)
                                    hist[2, 0, b] += 1
                                    wcount(win, 3, 0, ae)
                                    if e < 0.0:
                                        hist[2, 3, b] += 1
                                        wcount(win, 3, 3, ae)
                                if e >= m01 or e >= a2 or ae >= ecap:
                                    continue
                                jt[0] = j0
                                jt[1] = j1
                                jt[2] = j2
                                for k in range(3):
                                    for t in range(3):
                                        al[k, t] = (k == t) or allowed(ii[k], jt[t], L, nw)
                                dup = False
                                na = 1
                                for ip in range(1, 6):
                                    p0 = PERMS[ip, 0]
                                    p1 = PERMS[ip, 1]
                                    p2 = PERMS[ip, 2]
                                    if al[0, p0] and al[1, p1] and al[2, p2]:
                                        na += 1
                                        if jt[p0] < j0 or (jt[p0] == j0 and jt[p1] < j1):
                                            dup = True
                                if dup:
                                    cnt[9] += 1
                                    continue
                                smin = min(m01, a2)
                                for k in range(3):
                                    ws[k] = wi[k]
                                    wd[k] = jt[k] // L
                                qb = c2 * wall_quad(ws, wd, 3)
                                loc = False
                                # all sub-moves of every valid assignment, with the routines of sw_core; per assignment the same
                                # test without the mutual part of the parabola term (sC, for the class "local")
                                for ip in range(6):
                                    p0 = PERMS[ip, 0]
                                    p1 = PERMS[ip, 1]
                                    p2 = PERMS[ip, 2]
                                    if not (al[0, p0] and al[1, p1] and al[2, p2]):
                                        continue
                                    sC = 1e30
                                    q1s = 0.0
                                    for k in range(3):
                                        pk = PERMS[ip, k]
                                        x1 = sw.d_move(ii[k], jt[pk], V, K, L, nw, Nw, c2, n0)
                                        smin = min(smin, x1)
                                        sC = min(sC, x1)
                                        q1[k] = c22 if jt[pk] // L != wi[k] else 0.0
                                        q1s += q1[k]
                                    for k in range(3):
                                        for l in range(k + 1, 3):
                                            s2[0] = ii[k]
                                            s2[1] = ii[l]
                                            t2[0] = jt[PERMS[ip, k]]
                                            t2[1] = jt[PERMS[ip, l]]
                                            x1 = sw.d_multi(s2, t2, 2, V, K, L, nw, Nw, c2, n0)
                                            smin = min(smin, x1)
                                            ws2[0] = wi[k]
                                            ws2[1] = wi[l]
                                            wd2[0] = t2[0] // L
                                            wd2[1] = t2[1] // L
                                            sC = min(sC, x1 - (c2 * wall_quad(ws2, wd2, 2) - q1[k] - q1[l]))
                                    if (e - (qb - q1s)) < sC:
                                        loc = True
                                if e >= smin:
                                    continue
                                ref = sw.d_multi(ii, jt, 3, V, K, L, nw, Nw, c2, n0)
                                cnt[10] += 1
                                chk = max(chk, abs(ref - e))
                                b = ebin(ae)
                                hist[2, 1, b] += 1
                                wcount(win, 3, 1, ae)
                                if e < 0.0:
                                    hist[2, 2, b] += 1
                                    wcount(win, 3, 2, ae)
                                rb = min(int(math.ceil(rstar - 1e-9)), 127)
                                conv[2, 0, rb] += 1
                                if ae >= 0.1 * KELVIN and ae < 10.0 * KELVIN:
                                    conv[2, 1, rb] += 1
                                if loc:
                                    hist[2, 4, b] += 1
                                    wcount(win, 3, 4, ae)
                                    conv[2, 2, rb] += 1
                                    if ae >= 0.1 * KELVIN and ae < 10.0 * KELVIN:
                                        conv[2, 3, rb] += 1
                                if ae < elist:
                                    if nl < maxlist:
                                        lst[nl, 0] = 3
                                        lst[nl, 1] = e
                                        lst[nl, 2] = smin
                                        lst[nl, 3] = rstar
                                        lst[nl, 4] = na
                                        lst[nl, 5] = ii[0]
                                        lst[nl, 6] = j0
                                        lst[nl, 7] = ii[1]
                                        lst[nl, 8] = j1
                                        lst[nl, 9] = ii[2]
                                        lst[nl, 10] = j2
                                        lst[nl, 11] = ref - e
                                        lst[nl, 12] = -1
                                        lst[nl, 13] = qb
                                        lst[nl, 14] = 1 if loc else 0
                                        nl += 1
                                    else:
                                        lost += 1
    return hist, win, conv, lst[:nl], lost, cnt, chk


# ---- quantum ---------------------------------------------------------------------------------------------------
@njit(cache=False)
def ncomb(M, n):
    if M < n:
        return 0
    if n == 1:
        return M
    if n == 2:
        return M * (M - 1) // 2
    return M * (M - 1) * (M - 2) // 6


@njit(cache=False)
def seg_build(u, rep, M, n):
    """Arrangements of n holes on M sites (lexicographic), their energies sum u + sum rep(distance), and the list of
    pairs of arrangements joined by one hop of one hole by one site."""
    dim = ncomb(M, n)
    conf = np.zeros((dim, 3), np.int64)
    e = np.zeros(dim)
    idx = np.full(M * M * M if n == 3 else (M * M if n == 2 else M), -1, np.int64)
    k = 0
    if n == 1:
        for s in range(M):
            conf[k, 0] = s
            e[k] = u[s]
            idx[s] = k
            k += 1
    elif n == 2:
        for s1 in range(M):
            for s2 in range(s1 + 1, M):
                conf[k, 0] = s1
                conf[k, 1] = s2
                e[k] = u[s1] + u[s2] + rep[s2 - s1]
                idx[s1 * M + s2] = k
                k += 1
    else:
        for s1 in range(M):
            for s2 in range(s1 + 1, M):
                for s3 in range(s2 + 1, M):
                    conf[k, 0] = s1
                    conf[k, 1] = s2
                    conf[k, 2] = s3
                    e[k] = u[s1] + u[s2] + u[s3] + rep[s2 - s1] + rep[s3 - s2] + rep[s3 - s1]
                    idx[(s1 * M + s2) * M + s3] = k
                    k += 1
    hi = np.zeros(dim * n, np.int64)
    hj = np.zeros(dim * n, np.int64)
    nhop = 0
    c = np.zeros(3, np.int64)
    for k in range(dim):
        for q in range(n):
            # hop of hole q to the right by one site
            s = conf[k, q] + 1
            if s >= M:
                continue
            if q + 1 < n and conf[k, q + 1] == s:
                continue
            for r in range(n):
                c[r] = conf[k, r]
            c[q] = s
            if n == 1:
                k2 = idx[c[0]]
            elif n == 2:
                k2 = idx[c[0] * M + c[1]]
            else:
                k2 = idx[(c[0] * M + c[1]) * M + c[2]]
            hi[nhop] = k
            hj[nhop] = k2
            nhop += 1
    return conf, e, hi[:nhop], hj[:nhop]


@njit(cache=False)
def seg_pair(conf, e, hi, hj, M, n, kA, t):
    """Two lowest levels of H = diag(e - e[kA]) - t * hops, and the quantities of the header.
    Returns res[0..16] = E, d0, asym, m, Y01, shift1..3, wA0, E0, dY0, p_a, E2 - E0 (third level, or -1), spare,
    m_1, m_2, m_3 (moved charge of each hole); rho01[M], drho[M]."""
    dim = e.size
    H = np.zeros((dim, dim))
    for k in range(dim):
        H[k, k] = e[k] - e[kA]
    for q in range(hi.size):
        H[hi[q], hj[q]] = -t
        H[hj[q], hi[q]] = -t
    ev, vec = np.linalg.eigh(H)
    res = np.zeros(17)
    rho01 = np.zeros(M)
    drho = np.zeros(M)
    gap = ev[1] - ev[0]
    # position of every hole in the span of the two levels (holes of one wall keep their order: hole r is conf[:, r])
    y00 = np.zeros(3)
    y11 = np.zeros(3)
    y01 = np.zeros(3)
    yA = 0.0
    for r in range(n):
        yA += conf[kA, r]
    for k in range(dim):
        p0 = vec[k, 0] * vec[k, 0]
        p1 = vec[k, 1] * vec[k, 1]
        p01 = vec[k, 0] * vec[k, 1]
        for r in range(n):
            y = conf[k, r]
            y00[r] += y * p0
            y11[r] += y * p1
            y01[r] += y * p01
    # the two most localized combinations a = cos(th)|0> + sin(th)|1>, b = -sin(th)|0> + cos(th)|1>: the rotation that
    # maximizes sum over the holes of (<y_r>_a - <y_r>_b)^2, with <y_r>_a - <y_r>_b = A_r cos(2 th) + B_r sin(2 th).
    # For one hole this is the eigenbasis of the position in the span; for several holes it does not cancel when two
    # holes move in opposite directions. th lies in (-pi/4, pi/4], so a is the combination with the larger weight on |0>.
    saa = 0.0
    sab = 0.0
    sbb = 0.0
    for r in range(n):
        A = y00[r] - y11[r]
        B = 2.0 * y01[r]
        saa += A * A
        sab += A * B
        sbb += B * B
    th = 0.25 * math.atan2(2.0 * sab, saa - sbb)
    ct = math.cos(th)
    st = math.sin(th)
    ra = np.zeros((3, M))
    rb = np.zeros((3, M))
    ya = np.zeros(3)
    yb = np.zeros(3)
    for k in range(dim):
        a = ct * vec[k, 0] + st * vec[k, 1]
        b = -st * vec[k, 0] + ct * vec[k, 1]
        a2 = a * a
        b2 = b * b
        p01 = vec[k, 0] * vec[k, 1]
        pd = vec[k, 1] * vec[k, 1] - vec[k, 0] * vec[k, 0]
        for r in range(n):
            sr_ = conf[k, r]
            ra[r, sr_] += a2
            rb[r, sr_] += b2
            ya[r] += a2 * sr_
            yb[r] += b2 * sr_
            rho01[sr_] += p01
            drho[sr_] += pd
    m = 0.0
    for q in range(M):
        d = 0.0
        for r in range(n):
            d += ra[r, q] - rb[r, q]
        m += abs(d)
    m *= 0.5
    for r in range(n):
        x = 0.0
        for q in range(M):
            x += abs(ra[r, q] - rb[r, q])
        res[14 + r] = 0.5 * x
    pa = ct * ct
    pb = st * st
    res[0] = gap
    res[1] = gap * 2.0 * math.sqrt(pa * pb)
    res[2] = gap * abs(pa - pb)
    res[3] = m
    res[4] = y01[0] + y01[1] + y01[2]
    for r in range(n):
        res[5 + r] = yb[r] - ya[r]
    res[8] = vec[kA, 0] * vec[kA, 0]
    res[9] = ev[0]
    res[10] = y00[0] + y00[1] + y00[2] - yA
    res[11] = pa
    res[12] = ev[2] - ev[0] if dim > 2 else -1.0
    return res, rho01, drho


@njit(cache=False)
def quantum(occ2, V2, K, L, nw, tws, dmax, maxlist, maxrho, nmax, wk, wK):
    """occ2[w, y], V2[w, y]. Returns histograms and the list of the lowest pairs. Only the walls w with w % wK == wk are
    treated (wK = 1: all); the pieces of one sample add up to the whole (division of the work over jobs)."""
    nt = tws.size
    elist = ELISTQ_K * KELVIN
    hq = np.zeros((3, 3, nt, NB + 2), np.int64)      # [n-1, 0 all lowest pairs / 1 m > n - 0.7 / 2 every hole moves, t, bin]
    wq = np.zeros((3, 3, nt, WINDOWS_K.shape[0]), np.int64)
    mh = np.zeros((3, nt, 40), np.int64)             # histogram of m in bins of 0.1, pairs with E < 100 K
    dimh = np.zeros((3, 24), np.int64)               # groups by log2(dim) bin; index 0: one arrangement
    qc = np.zeros((3, 4), np.int64)                  # groups, with one arrangement, skipped (dim > dmax), solved
    lst = np.zeros((maxlist, NQC))
    rho = np.zeros((maxrho, 2))
    nl = 0
    nr = 0
    lost = 0
    ntot = 0
    for w in range(nw):
        for y in range(L):
            ntot += occ2[w, y]
    qa = np.zeros((nmax * ntot, 4 + 3 * nt))     # n, wall, yL, M, then E(t), m(t), smallest per-hole moved charge(t)
    na = 0
    rows = np.zeros(L, np.int64)
    u = np.zeros(L)
    rep = np.zeros(L)
    for d in range(L):
        rep[d] = K[0, d]
    for w in range(nw):
        if w % wK != wk:
            continue
        nh = 0
        for y in range(L):
            if occ2[w, y] == 1:
                rows[nh] = y
                nh += 1
        for n in range(1, nmax + 1):
            if nh < n + 1:
                continue
            for k in range(nh):
                qc[n - 1, 0] += 1
                yL = rows[(k - 1) % nh]
                yR = rows[(k + n) % nh]
                M = (yR - yL - 1) % L
                if nh == n + 1:
                    M = L - 1
                dim = ncomb(M, n)
                if dim <= 1:
                    qc[n - 1, 1] += 1
                    dimh[n - 1, 0] += 1
                    continue
                dimh[n - 1, min(int(math.floor(math.log2(dim))) + 1, 23)] += 1
                if dim > dmax:
                    qc[n - 1, 2] += 1
                    continue
                qc[n - 1, 3] += 1
                # potential of all other holes and of the Sr ions on the segment
                sA = np.zeros(3, np.int64)
                for r in range(n):
                    sA[r] = (rows[(k + r) % nh] - yL - 1) % L
                for s in range(M):
                    y = (yL + 1 + s) % L
                    x = V2[w, y]
                    for r in range(n):
                        d = s - sA[r]
                        if d < 0:
                            d = -d
                        x -= rep[d] if d > 0 else 0.0
                    u[s] = x
                conf, e, hi, hj = seg_build(u, rep, M, n)
                kA = -1
                for q in range(dim):
                    ok = True
                    for r in range(n):
                        if conf[q, r] != sA[r]:
                            ok = False
                    if ok:
                        kA = q
                        break
                qa[na, 0] = n
                qa[na, 1] = w
                qa[na, 2] = yL
                qa[na, 3] = M
                for t in range(nt):
                    res, r01, dr = seg_pair(conf, e, hi, hj, M, n, kA, tws[t])
                    gap = res[0]
                    qa[na, 4 + t] = gap
                    qa[na, 4 + nt + t] = res[3]
                    mkmin = res[14]
                    for r in range(1, n):
                        mkmin = min(mkmin, res[14 + r])
                    qa[na, 4 + 2 * nt + t] = mkmin
                    b = ebin(gap)
                    isn = res[3] > n - 0.7
                    isall = mkmin > MKMIN
                    hq[n - 1, 0, t, b] += 1
                    if isn:
                        hq[n - 1, 1, t, b] += 1
                    if isall:
                        hq[n - 1, 2, t, b] += 1
                    gk = gap / KELVIN
                    for v in range(WINDOWS_K.shape[0]):
                        if gk >= WINDOWS_K[v, 0] and gk < WINDOWS_K[v, 1]:
                            wq[n - 1, 0, t, v] += 1
                            if isn:
                                wq[n - 1, 1, t, v] += 1
                            if isall:
                                wq[n - 1, 2, t, v] += 1
                    if gap < elist:
                        mh[n - 1, t, min(int(res[3] * 10.0), 39)] += 1
                    if gap < elist and (n == 1 or isn or isall):   # listed with densities: one hole all, n holes only the n-hole systems
                        if nl < maxlist and nr + M <= maxrho:
                            lst[nl, 0] = n
                            lst[nl, 1] = t
                            lst[nl, 2] = gap
                            lst[nl, 3] = res[1]
                            lst[nl, 4] = res[2]
                            lst[nl, 5] = res[3]
                            lst[nl, 6] = res[4]
                            lst[nl, 7] = w
                            lst[nl, 8] = yL
                            lst[nl, 9] = M
                            lst[nl, 10] = dim
                            for r in range(3):
                                lst[nl, 11 + r] = sA[r] if r < n else -1
                                lst[nl, 14 + r] = res[5 + r] if r < n else 0.0
                            lst[nl, 17] = res[8]
                            lst[nl, 18] = res[9]
                            lst[nl, 19] = nr
                            lst[nl, 20] = res[10]
                            lst[nl, 21] = res[11]
                            for r in range(3):
                                lst[nl, 22 + r] = res[14 + r] if r < n else -1.0
                            for s in range(M):
                                rho[nr + s, 0] = r01[s]
                                rho[nr + s, 1] = dr[s]
                            nr += M
                            nl += 1
                        else:
                            lost += 1
                na += 1
    return hq, wq, mh, dimh, qc, lst[:nl], rho[:nr], lost, qa[:na]


# ---- driver ----------------------------------------------------------------------------------------------------
G = {}


def analyse(tab, geo, st, R2, R3, dmax, nmax=3, do_classical=True, do_quantum=True, qk=0, qK=1):
    """All quantities of one sample. st: dict of sw_core.load_state."""
    L, nw = geo.L, geo.nw
    pos = np.asarray(st["pos"]).astype(np.int64)
    occ = np.ascontiguousarray(st["occ"]).reshape(-1).astype(np.int8)
    Nw = np.asarray(st["Nw"]).astype(np.int64)
    if 2 * int(R2 // 4) + 1 > nw or 2 * int(R2) + 1 > L or 2 * int(R3 // 4) + 1 > nw or 2 * int(R3) + 1 > L:
        raise ValueError("range too large for this lattice")
    if nw < 3 or L < 8:
        raise ValueError("lattice too small")
    if not (np.sort(pos) == np.flatnonzero(occ)).all() or not (np.bincount(pos // L, minlength=nw) == Nw).all():
        raise ValueError("pos, occ, Nw of the state file do not agree")
    Vsr = sw.sr_potential(geo, st["sr"])
    V = sw.potential(geo, Vsr, pos)
    dV = float(np.abs(V - np.asarray(st["V"]).reshape(-1)).max()) if "V" in st else float("nan")
    hid = np.full(geo.nsite, -1, np.int64)
    hid[pos] = np.arange(pos.size)
    out = dict(L=L, nw=nw, nh=pos.size, seed=int(st.get("seed", -1)), dV=dV, R2=R2, R3=R3, dmax=dmax)
    t0 = time.time()
    if do_classical:
        hist, win, conv, lst, lost, cnt, chk = classical(pos, occ, hid, V, geo.K, L, nw, Nw, geo.c2, geo.n0,
                                                         sw.MDW, sw.MDY, float(R2), float(R3), 400000)
        out.update(c_hist=hist, c_win=win, c_conv=conv, c_list=lst, c_lost=lost, c_cnt=cnt, c_check=chk)
    t1 = time.time()
    if do_quantum:
        hq, wq, mh, dimh, qc, qlst, rho, qlost, qall = quantum(occ.reshape(nw, L), V.reshape(nw, L), geo.K, L, nw,
                                                          TW_MEV * 1e-3, dmax, 150000, 4000000, nmax, qk, qK)
        out.update(q_hist=hq, q_win=wq, q_mhist=mh, q_dimhist=dimh, q_cnt=qc, q_list=qlst, q_rho=rho, q_lost=qlost, q_all=qall)
    out.update(sec_classical=t1 - t0, sec_quantum=time.time() - t1)
    return out


QSUM = ("q_hist", "q_win", "q_mhist", "q_dimhist", "q_cnt")


def _save(path, **arrays):
    tmp = "%s.tmp%d" % (path, os.getpid())
    with open(tmp, "wb") as f:
        np.savez_compressed(f, **arrays)
    os.replace(tmp, path)


def _write_m(outdir, seed, setdir, out):
    path = os.path.join(outdir, "m%04d.npz" % seed)
    meta = np.array(["stamp=" + STAMP, "core=" + sw.STAMP, "table=" + G["tab"]["name"], "md5=" + G["tab"]["md5"],
                     "set=" + setdir, "lam=%g" % G["geo"].lam, "ECAP_K=%g" % ECAP_K, "ECAPALL_K=%g" % ECAPALL_K, "ELIST_K=%g" % ELIST_K,
                     "ELIST1_K=%g" % ELIST1_K, "ELISTQ_K=%g" % ELISTQ_K,
                     "q_all[row]: n, wall, yL, M, E_eV for the %d hops, moved charge m for the %d hops, smallest per-hole moved charge for the %d hops; every solved group" % (TW_MEV.size, TW_MEV.size, TW_MEV.size),
                     "MKMIN=%g" % MKMIN,
                     "bins: %d per decade from 1e%g K to 1e%g K, column 0 below, last above" % (PER_DEC, LOGK_MIN, LOGK_MAX),
                     "classical list columns: " + " ".join(CLASSICAL_COLS),
                     "quantum list columns: " + " ".join(QUANTUM_COLS),
                     "c_hist[n-1, kind, bin]: kind 0 all joint moves (by assignment, |eps|<ECAPALL), 1 pass the rule (each B once, |eps|<ECAP), 2 pass the rule and eps<0, 3 all with eps<0, "
                     "4 pass the rule also without the mutual part of the parabola term in at least one assignment (local)",
                     "c_win[n-1, kind, window], q_win[n-1, 0 all lowest pairs / 1 total moved charge m > n - 0.7 / 2 every hole moves (m_k > MKMIN), t, window]; windows_K",
                     "c_conv[n-1, 0 rule |eps|<ECAP / 1 rule 0.1-10 K / 2 local |eps|<ECAP / 3 local 0.1-10 K, ceil(range)]",
                     "c_cnt: pairs, joint2 tried, joint2 below ECAPALL, triples, joint3 tried, joint3 below ECAPALL, "
                     "n1 moves, n1 moves with eps<=0, duplicate assignments dropped among rule candidates n2, n3, moves checked against sw_core.d_multi",
                     "q_hist[n-1, 0 all lowest pairs / 1 m > n - 0.7 / 2 every hole moves, t, bin]; q_cnt[n-1]: groups, one arrangement, skipped, solved",
                     "q_rho[ptr : ptr + M] = (rho_01, rho_1 - rho_0) on segment sites s = 0..M-1, row (yL + 1 + s) mod L"])
    out = dict(out)
    out["q_all"] = np.asarray(out["q_all"], dtype=np.float32)       # every splitting, single precision (7 digits)
    _save(path, meta=meta, tw_meV=TW_MEV, windows_K=WINDOWS_K, E_edges_K=10.0 ** np.linspace(LOGK_MIN, LOGK_MAX, NB + 1), **out)
    open(os.path.join(outdir, "m%04d.done" % seed), "w").close()


def _load(path):
    z = np.load(path)
    return {k: (z[k] if z[k].ndim else z[k].item()) for k in z.files}


def _assemble(outdir, seed, setdir, qK):
    """Sample file from the classical checkpoint cNNNN.npz and the qK quantum pieces qNNNN_kofK.npz. False if one is missing."""
    ck = os.path.join(outdir, "c%04d.npz" % seed)
    pieces = [os.path.join(outdir, "q%04d_%dof%d.npz" % (seed, k, qK)) for k in range(qK)]
    if os.path.exists(os.path.join(outdir, "m%04d.done" % seed)):
        return True
    if not os.path.exists(ck) or not all(os.path.exists(p) for p in pieces):
        return False
    out = _load(ck)
    secc = float(out["sec_classical"])
    acc = {}
    lists, rhos, alls, off, lost, sec = [], [], [], 0, 0, 0.0
    for p in pieces:
        z = _load(p)
        for k in QSUM:
            acc[k] = acc[k] + z[k] if k in acc else z[k].copy()
        l = z["q_list"].copy()
        l[:, 19] += off
        lists.append(l)
        rhos.append(z["q_rho"])
        off += z["q_rho"].shape[0]
        alls.append(z["q_all"])
        lost += int(z["q_lost"])
        sec += float(z["sec_quantum"])
    out.update(acc)
    out.update(q_list=np.vstack(lists), q_rho=np.vstack(rhos), q_all=np.vstack(alls), q_lost=lost, sec_quantum=sec,
               sec_classical=secc)
    _write_m(outdir, seed, setdir, out)
    return True


def pos_count(st):
    return int(np.asarray(st["pos"]).size)


def _work(job):
    seed, setdir, outdir, R2, R3, dmax, qk, qK = job
    path = os.path.join(outdir, "m%04d.npz" % seed)
    done = os.path.join(outdir, "m%04d.done" % seed)
    if os.path.exists(done) and os.path.exists(path):
        return seed, 0.0, "skipped"
    t = time.time()
    st = sw.load_state(os.path.join(setdir, "s%04d.npz" % seed))
    st["seed"] = seed
    # the classical part is kept in a checkpoint file, so that a job cut during the quantum part loses only that part
    ck = os.path.join(outdir, "c%04d.npz" % seed)
    cf = G.get("cfrom")
    if cf and not os.path.exists(ck) and os.path.exists(os.path.join(cf, "c%04d.npz" % seed)):
        z = _load(os.path.join(cf, "c%04d.npz" % seed))      # classical part of an earlier run of the same state, copied
        if int(z["nh"]) != pos_count(st) or float(z["R2"]) != float(R2) or float(z["R3"]) != float(R3):
            raise ValueError("classical part of another state or option: " + cf)
        _save(ck, **z)
    if qK == 1:
        if os.path.exists(ck):
            out = _load(ck)
        else:
            out = analyse(G["tab"], G["geo"], st, R2, R3, dmax, do_quantum=False)
            _save(ck, **out)
        secc = float(out["sec_classical"])
        qf = G.get("qfrom")
        src = ""
        if qf and os.path.exists(os.path.join(qf, "m%04d.done" % seed)):
            # the quantum part does not depend on the classical search: taken from an earlier run of the same state
            z = _load(os.path.join(qf, "m%04d.npz" % seed))
            if int(z["nh"]) != int(out["nh"]) or int(z["dmax"]) != int(out["dmax"]):
                raise ValueError("quantum part of another state or option: " + qf)
            out.update({k: v for k, v in z.items() if k.startswith("q_") or k == "sec_quantum"})
            src = " (quantum part from %s)" % qf
        else:
            out.update(analyse(G["tab"], G["geo"], st, R2, R3, dmax, do_classical=False))
        out["sec_classical"] = secc
        _write_m(outdir, seed, setdir, out)
        return seed, time.time() - t, "c %.1fs q %.1fs check %.1e lost %d %d%s" % (out["sec_classical"], out["sec_quantum"],
                                                                                   out["c_check"], out["c_lost"], out["q_lost"], src)
    # division of the quantum part over jobs: this job treats the walls w with w % qK == qk; piece 0 also owns the classical part
    note = ""
    if qk == 0 and not os.path.exists(ck):
        out = analyse(G["tab"], G["geo"], st, R2, R3, dmax, do_quantum=False)
        _save(ck, **out)
        note = "c %.1fs " % out["sec_classical"]
    piece = os.path.join(outdir, "q%04d_%dof%d.npz" % (seed, qk, qK))
    if not os.path.exists(piece):
        o = analyse(G["tab"], G["geo"], st, R2, R3, dmax, do_classical=False, qk=qk, qK=qK)
        _save(piece, **{k: v for k, v in o.items() if k.startswith("q_") or k == "sec_quantum"})
        note += "q piece %d of %d %.1fs lost %d " % (qk, qK, o["sec_quantum"], o["q_lost"])
    ok = _assemble(outdir, seed, setdir, qK)
    return seed, time.time() - t, note + ("assembled" if ok else "waits for the other pieces")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True, help="set folder with tables.bin and sNNNN.npz")
    ap.add_argument("--out", default=None, help="output folder (default <set>/multi)")
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--nsamp", type=int, default=128)
    ap.add_argument("--cores", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--R2", type=float, default=16.0)
    ap.add_argument("--R3", type=float, default=8.0)
    ap.add_argument("--dmax", type=int, default=1500)
    ap.add_argument("--tables", default=None, help="table file (default <set>/tables.bin)")
    ap.add_argument("--lam", type=float, default=sw.LAM, help="lambda of the parabola term in eV (0 for the sets without it)")
    ap.add_argument("--qfrom", default=None, help="folder of an earlier run of the same set: its quantum part is reused")
    ap.add_argument("--cfrom", default=None, help="folder of an earlier run of the same set: its classical part (cNNNN.npz) is reused")
    ap.add_argument("--qchunks", type=int, default=1, help="divide the quantum part of every sample into this many pieces (by wall)")
    ap.add_argument("--qchunk", type=int, default=0, help="the piece this job computes (0 .. qchunks-1); piece 0 also does the classical part")
    a = ap.parse_args()
    t0 = time.time()
    outdir = a.out or os.path.join(a.set, "multi")
    os.makedirs(outdir, exist_ok=True)
    tab = sw.load_tables(a.tables or os.path.join(a.set, "tables.bin"))
    geo = sw.Geometry(tab, lam=a.lam)
    G.update(tab=tab, geo=geo, qfrom=a.qfrom, cfrom=a.cfrom)
    seeds = [s for s in range(a.seed0, a.seed0 + a.nsamp) if os.path.exists(os.path.join(a.set, "s%04d.npz" % s))]
    print("%s; %s; table %s md5 %s; L %d; samples found %d of %d; cores %d; R2 %g R3 %g dmax %d lam %g" %
          (STAMP, sw.STAMP, tab["name"], tab["md5"], geo.L, len(seeds), a.nsamp, a.cores, a.R2, a.R3, a.dmax, a.lam))
    if not seeds:
        sys.exit("no sample files in " + a.set)
    # compile before the fork on a small random state
    Ls = 24
    dd = np.arange(Ls)                      # nearest-image fold of the table, so that U(R) = U(-R) on the small lattice
    mi = np.where(dd <= Ls // 2, dd, dd - Ls) % tab["L"]
    ms = np.where(dd < Ls // 2 + 1, dd, dd - Ls) % tab["L"]
    tsm = dict(L=Ls, Uh=np.ascontiguousarray(tab["Uh"][np.ix_(mi, mi)]), Us=np.ascontiguousarray(tab["Us"][np.ix_(ms, ms)]))
    gsm = sw.Geometry(tsm, lam=a.lam)
    sr, pos, occ, Nw = sw.make_sample(1, Ls, sw.NU0, sw.XDOP)
    analyse(tsm, gsm, dict(sr=sr, pos=pos, occ=occ, Nw=Nw), 8.0, 8.0, 200)
    print("compiled %.1f s" % (time.time() - t0))
    sys.stdout.flush()
    jobs = [(s, a.set, outdir, a.R2, a.R3, a.dmax, a.qchunk, a.qchunks) for s in seeds]
    t1 = time.time()
    n = 0
    with mp.get_context("fork").Pool(processes=min(a.cores, len(jobs))) as pool:
        for seed, sec, note in pool.imap_unordered(_work, jobs, chunksize=1):
            n += 1
            print("[%d/%d] wall %.0fs  seed %d  %.1f s  %s" % (n, len(jobs), time.time() - t1, seed, sec, note))
            sys.stdout.flush()
    nd = 0
    for sd in seeds:                    # pieces finished by other jobs in the meantime
        if a.qchunks > 1:
            _assemble(outdir, sd, a.set, a.qchunks)
        nd += os.path.exists(os.path.join(outdir, "m%04d.done" % sd))
    print("done %d tasks, sample files complete %d of %d, total wall %.0f s" % (n, nd, len(seeds), time.time() - t0))


if __name__ == "__main__":
    main()
