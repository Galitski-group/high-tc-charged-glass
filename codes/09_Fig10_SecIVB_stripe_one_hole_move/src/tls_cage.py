#!/usr/bin/env python3
"""tls_cage.py: levels of one hole tunnelling along its wall inside its cage, all other holes frozen.

Purpose: (1) module used by the figure script fig_qtls_from_full_run.py (functions landscape and cage_eps: the
classical energy of one hole on every site of its cage). (2) As a program: the levels of every wall hole of every
saved arrangement for a list of hopping amplitudes t_w, accumulated into histograms.

Full Hamiltonian (energies in eV, lengths in Angstrom, CGS-Gaussian, e^2 = 14.3996 eV Angstrom, k_B = 1).

Classical energy of an arrangement of holes (fixed model of wallsea_v2.py, mode walls):
  L x L Cu sites (L = 120), periodic. Walls: columns x = 4w, w = 0..29, each of L sites. h_i = 0,1: hole on wall
  site i. N_w: holes on wall w. Sr ions at random plaquette centres, 1.84 Angstrom off the plane.
  E_cl = sum_w (K/2L) (N_w - n_0 L)^2 + (1/2) sum_{i != j} h_i h_j phi_hh(r_i - r_j) - sum_{i,a} h_i phi_hS(r_i - R_a)
  phi(q, z) = (2 pi e^2 / kappa) exp(-q|z|) / (q + q_s),  kappa = 30, q_s = 0.9398 per Angstrom, K = 0.37 eV, n_0 = 0.42.

Tunnelling Hamiltonian of one hole (one per hole of every saved arrangement):
  H = sum_i eps_i |i><i| - t_w sum_i ( |i><i+1| + |i+1><i| )
  i:     the sites of the hole's cage: the run of sites of its wall strictly between the two neighbouring holes of
         the same wall. The chain is open (the neighbouring holes are hard walls).
  eps_i: E_cl(hole at i) - E_cl(hole at its saved site), all other holes at their saved sites.
         eps_i = U(i) - U(i_0) - phi_hh^per(i - i_0) + phi_hh^per(0), where i_0 is the saved site,
         U = (potential of all holes, the moved one included) - (potential of the Sr ions) on the wall sites,
         and phi_hh^per is the hole-hole kernel summed over the periodic images (its value at 0 is the
         interaction of a hole with its own images). The wall term does not change for a move along a wall.
  t_w:   amplitude of a hop by one site along the wall. Scanned, list TW_MEV below. The entry t_w = 0 is a check:
         its gaps are the classical eps_i themselves.
  Levels E_0 < E_1 < ... of each cage. Gap E = E_m - E_0. Position operator y = site offset from i_0 in units of
  the lattice constant a (not periodic inside a cage). Transition dipole <m|y|0>.

Accumulated per t_w, energy E in kelvin (1 eV = 11604.5 K) on log bins from 1e-3 K to 1e4 K, 10 per decade
(column 0: below range, columns 1..70: bins, column 71: above range):
  cnt_low[t, b]   number of cages whose lowest gap E_1 - E_0 falls in bin b        -> n_TLS(E) lowest pair
  cnt_all[t, b]   number of gaps E_m - E_0, all m >= 1                             -> n_TLS(E) all pairs with level 0
  F_low[t, b]     sum of |<1|y|0>|^2 over the same entries as cnt_low              -> F(E) lowest pair
  F_all[t, b]     sum of |<m|y|0>|^2 over the same entries as cnt_all              -> F(E) all pairs with level 0
  dist_low[t, b, k]  lowest pair: bin b of the gap, bin k of |<1|y|1> - <0|y|0>| (0.25 a wide, last bin: >= 19.75 a)
  win[t, v, 0..3] the four quantities above summed over the exact windows WINDOWS_K[v] (0.01 to 10 K, 1 to 30 K)
  size_hist[n]    number of holes whose cage has n sites
Densities: n_TLS = cnt / (arrangements * L^2 * bin width in K), per K per Cu. F likewise from F_low or F_all.
Per arrangement: smallest lowest gap per t_w with the wall, row and cage size of that hole, number of holes,
number of cages of one site, number of cage sites with eps_i < 0, smallest eps_i other than the saved site,
number of cages of 5 or more sites that hold a site with eps_i < 0.
  off_cnt[k]      cage sites with eps_i < 1 meV at distance 1, 2, 3, more than 3 from the saved site (k = 0..3).
                  off_cnt[0] must equal hlin[0, :100].sum() of the source file when all arrangements are used.
  gs_off[t]       cages of two or more sites whose ground state is centred off the saved site, |<0|y|0>| > 0.5.

Second mode, the whole wall (exact for the hard core, for t_w = FW_MEV = 3, 11.5, 30, 70 meV):
  H_wall = sum_i e_i |i><i| - t_w sum_i ( |i><i+1| + |i+1><i| ),  i = 0..L-1 on a ring (site L = site 0)
  e_i = -(potential of the Sr ions at i) + (potential at i of the holes of all OTHER walls at their saved sites).
  The hole-hole energy inside the wall is NEGLECTED (relative size phi_hh(a) / 4 t_w = 6.8 meV / 4 t_w:
  0.57, 0.15, 0.057, 0.024 for the four t_w). The holes of one wall are then free fermions (hard core exact in
  one dimension with nearest-neighbour hops, up to the boundary condition of the ring). Orbitals e_0 < e_1 < ...,
  the N_w lowest filled, N_w = number of holes on the wall in the saved state.
  Excitation: one hole moved from a filled orbital h to an empty orbital p, E = e_p - e_h.
  Position for the dipole <p|y|h>: y_h(i) = shortest ring distance, with sign, from site i to the centre c_h of
  orbital h, c_h = (L / 2 pi) arg sum_i |psi_h(i)|^2 exp(2 pi i i / L). The cut of the ring lies opposite c_h.
  For an orbital wider than half the ring the value depends on the cut and is not a property of the wall.
  fw_cnt[t, b], fw_F[t, b]   number of pairs (h, p) and sum of |<p|y|h>|^2 in the bins of E (same bins)
  fw_Fv[t, b]                sum of |<p|y|h>|^2 with the dipole taken from the hop operator, no cut of the ring:
                             <p|y|h> = t_w <p| sum_i ( |i+1><i| - |i><i+1| ) |h> / (e_p - e_h), in units of a
                             (from [H_wall, y] = t_w sum_i ( |i+1><i| - |i><i+1| )). Equal to fw_F for localized orbitals.
  fw_win[t, v, 0..2]         counts, fw_F and fw_Fv in the exact windows
  fw_gap_cnt[t, b]           per wall: the smallest excitation e_{N_w} - e_{N_w - 1}
  fw_sums[t, 0..3]           sums over walls: smallest excitation (eV), mean spacing of the 6 orbitals around the
                             Fermi level (eV), participation length 1 / sum_i psi^4 averaged over the orbitals
                             N_w - 1 and N_w (sites), number of walls
  fw_part_hist[t, n]         participation length of those two orbitals, bins of one site
  fw_gap_min_eV[i, t]        smallest excitation over the walls of arrangement i
  Finite size: below the level spacing of one 120-site wall the counts say nothing about a long wall.

The landscape is rebuilt here with code independent of wallsea_v2.py (discrete Fourier transforms of the hole
and Sr occupations). Only the kernel tables come from wallsea_v2.build_tables. At start the script compares its
landscape of arrangement 0 with wallsea_v2.compute_VS, exact_Vh and dE_hop and prints the largest differences.

Inputs: --data, the npz file written by wallsea_v2.py in mode walls (with the saved arrangements). --wsdir, the
folder that holds wallsea_v2.py. --nsamp, the number of arrangements, taken from index 0.
Outputs, in the folder --outdir (default output): tls_cage_walls_L<L>_..._R<nsamp>_tw10_<tag>_c<cores>_<date-time>.npz
with the arrays listed above, and a checkpoint file ckpt_<same name> during the run.
Usage: python3 tls_cage.py --data <npz of wallsea_v2.py> --wsdir <folder of wallsea_v2.py> --nsamp 7000 --cores 128 --tag prod
Requires numpy, numba.

Authors: see the paper.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
           "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse, json, math, sys, time
import multiprocessing as mp
import numpy as np
from numba import njit

EV_K = 11604.5
TW_MEV = [0.0, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 11.5, 30.0, 70.0]
LOGK_MIN, LOGK_MAX, PER_DEC = -3.0, 4.0, 10
NB = int(round((LOGK_MAX - LOGK_MIN) * PER_DEC))
ND, DSTEP = 80, 0.25
FW_MEV = [3.0, 11.5, 30.0, 70.0]
WINDOWS_K = [(0.01, 10.0), (1.0, 30.0)]


@njit(cache=False)
def ebin(EK):
    if EK <= 0.0:
        return 0
    b = int(math.floor((math.log10(EK) - LOGK_MIN) * PER_DEC))
    if b < 0:
        return 0
    if b >= NB:
        return NB + 1
    return b + 1


@njit(cache=False)
def cage_eps(U, KW0, L, w, y0, dm, dp):
    """eps on the cage sites of the hole at (w, y0). Offsets j = -(dm-1) .. dp-1 from y0."""
    n = dm + dp - 1
    eps = np.empty(n)
    u0 = U[w, y0] - KW0[0]
    for s in range(n):
        j = s - (dm - 1)
        eps[s] = U[w, (y0 + j) % L] - KW0[j % L] - u0
    return eps


@njit(cache=False)
def process(occ, U, KW0, tws, win_lo, win_hi, L, Nw):
    nt = tws.size
    nwin = win_lo.size
    cnt_low = np.zeros((nt, NB + 2), np.int64)
    cnt_all = np.zeros((nt, NB + 2), np.int64)
    F_low = np.zeros((nt, NB + 2))
    F_all = np.zeros((nt, NB + 2))
    dist_low = np.zeros((nt, NB + 2, ND), np.int64)
    win = np.zeros((nt, nwin, 4))
    size_hist = np.zeros(L + 1, np.int64)
    gmin = np.full(nt, 1.0e9)
    gloc = np.zeros((nt, 3), np.int64)
    sc = np.zeros(5)
    sc[3] = 1.0e9
    off_cnt = np.zeros(4, np.int64)
    gs_off = np.zeros(nt, np.int64)
    rows = np.zeros(L, np.int64)
    for w in range(Nw):
        nh = 0
        for y in range(L):
            if occ[w, y] == 1:
                rows[nh] = y
                nh += 1
        for k in range(nh):
            y0 = rows[k]
            if nh == 1:
                dm = L // 2
                dp = L - L // 2 + 1
            else:
                dm = (y0 - rows[(k - 1) % nh]) % L
                dp = (rows[(k + 1) % nh] - y0) % L
            n = dm + dp - 1
            sc[0] += 1
            size_hist[n] += 1
            if n == 1:
                sc[1] += 1
                continue
            eps = cage_eps(U, KW0, L, w, y0, dm, dp)
            anyneg = False
            for s in range(n):
                if s != dm - 1:
                    if eps[s] < 0.0:
                        sc[2] += 1
                        anyneg = True
                    if eps[s] < sc[3]:
                        sc[3] = eps[s]
                    if eps[s] < 1.0e-3:
                        ao = abs(s - (dm - 1))
                        off_cnt[min(ao, 4) - 1] += 1
            if anyneg and n >= 5:
                sc[4] += 1
            for t in range(nt):
                H = np.zeros((n, n))
                for s in range(n):
                    H[s, s] = eps[s]
                    if s + 1 < n:
                        H[s, s + 1] = -tws[t]
                        H[s + 1, s] = -tws[t]
                ev, vec = np.linalg.eigh(H)
                c0 = 0.0
                for s in range(n):
                    c0 += (s - (dm - 1)) * vec[s, 0] ** 2
                if abs(c0) > 0.5:
                    gs_off[t] += 1
                for m in range(1, n):
                    gap = ev[m] - ev[0]
                    EK = gap * EV_K
                    dip = 0.0
                    for s in range(n):
                        dip += (s - (dm - 1)) * vec[s, m] * vec[s, 0]
                    d2 = dip * dip
                    b = ebin(EK)
                    cnt_all[t, b] += 1
                    F_all[t, b] += d2
                    for v in range(nwin):
                        if EK >= win_lo[v] and EK < win_hi[v]:
                            win[t, v, 1] += 1
                            win[t, v, 3] += d2
                    if m == 1:
                        cnt_low[t, b] += 1
                        F_low[t, b] += d2
                        for v in range(nwin):
                            if EK >= win_lo[v] and EK < win_hi[v]:
                                win[t, v, 0] += 1
                                win[t, v, 2] += d2
                        c1 = 0.0
                        for s in range(n):
                            c1 += (s - (dm - 1)) * vec[s, 1] ** 2
                        kd = int(abs(c1 - c0) / DSTEP)
                        if kd >= ND:
                            kd = ND - 1
                        dist_low[t, b, kd] += 1
                        if gap < gmin[t]:
                            gmin[t] = gap
                            gloc[t, 0] = w
                            gloc[t, 1] = y0
                            gloc[t, 2] = n
    return cnt_low, cnt_all, F_low, F_all, dist_low, win, size_hist, gmin, gloc, sc, off_cnt, gs_off


# ---------------------------------------------------------------- landscape (independent of wallsea_v2)
G = {}


def landscape(i):
    """occ[w, y], Vh (potential of all holes on wall sites), VS (potential of the Sr ions on wall sites)."""
    P = G["P"]
    L, Nw, sp = P["L"], P["Nw"], P["sp"]
    occ = np.unpackbits(G["states"][i])[:Nw * L].reshape(Nw, L).astype(np.int8)
    Vh = np.fft.ifft2(np.fft.fft2(occ.astype(float)) * G["FKW"]).real
    nS = np.bincount(G["sr"][i].astype(np.int64), minlength=L * L).reshape(L, L).astype(float)
    VSfull = np.fft.ifft2(np.fft.fft2(nS) * G["FKSc"]).real
    VS = np.ascontiguousarray(VSfull[(np.arange(Nw) * sp) % L, :])
    return occ, np.ascontiguousarray(Vh), VS


def whole_wall(occ, Vh, VS):
    """Second mode: free fermions on each wall as a ring. See the header for the definitions."""
    L, Nw = G["P"]["L"], G["P"]["Nw"]
    fws = G["fws"]
    nf = fws.size
    nwin = G["win_lo"].size
    cnt = np.zeros((nf, NB + 2), np.int64)
    F = np.zeros((nf, NB + 2))
    win = np.zeros((nf, nwin, 3))
    Fv = np.zeros((nf, NB + 2))
    gcnt = np.zeros((nf, NB + 2), np.int64)
    sums = np.zeros((nf, 4))
    phist = np.zeros((nf, L + 1), np.int64)
    gmin = np.full(nf, np.inf)
    same = np.fft.ifft(np.fft.fft(occ.astype(float), axis=1) * G["FKW0"][None, :], axis=1).real
    e_site = Vh - same - VS
    idx = np.arange(L)
    ring = np.eye(L, k=1) + np.eye(L, k=-1)
    ring[0, L - 1] = ring[L - 1, 0] = 1.0
    phase = np.exp(2j * np.pi * idx / L)
    for w in range(Nw):
        N = int(occ[w].sum())
        if N == 0 or N == L:
            continue
        for t in range(nf):
            ev, V = np.linalg.eigh(np.diag(e_site[w]) - fws[t] * ring)
            Vo = V[:, :N]
            c = np.angle(phase @ (Vo * Vo)) * L / (2.0 * np.pi)
            Y = ((idx[:, None] - c[None, :] + L / 2.0) % L) - L / 2.0
            D2 = (V[:, N:].T @ (Y * Vo)) ** 2
            Ee = np.maximum(ev[N:, None] - ev[None, :N], 1.0e-300)
            Dv2 = ((fws[t] * (V[:, N:].T @ (np.roll(Vo, 1, axis=0) - np.roll(Vo, -1, axis=0))) / Ee) ** 2).ravel()
            EK = (Ee * EV_K).ravel()
            D2 = D2.ravel()
            b = np.clip(np.floor((np.log10(EK) - LOGK_MIN) * PER_DEC).astype(np.int64) + 1, 0, NB + 1)
            cnt[t] += np.bincount(b, minlength=NB + 2)
            F[t] += np.bincount(b, weights=D2, minlength=NB + 2)
            Fv[t] += np.bincount(b, weights=Dv2, minlength=NB + 2)
            for v in range(nwin):
                m = (EK >= G["win_lo"][v]) & (EK < G["win_hi"][v])
                win[t, v, 0] += m.sum()
                win[t, v, 1] += D2[m].sum()
                win[t, v, 2] += Dv2[m].sum()
            gap = ev[N] - ev[N - 1]
            gcnt[t, ebin(gap * EV_K)] += 1
            lo, hi = max(N - 3, 0), min(N + 2, L - 1)
            pl = 0.5 * (1.0 / (V[:, N - 1] ** 4).sum() + 1.0 / (V[:, N] ** 4).sum())
            sums[t] += (gap, (ev[hi] - ev[lo]) / (hi - lo), pl, 1.0)
            for o in (N - 1, N):
                phist[t, min(int(1.0 / (V[:, o] ** 4).sum()), L)] += 1
            gmin[t] = min(gmin[t], gap)
    return cnt, F, win, gcnt, sums, phist, gmin, Fv


def one(i):
    occ, Vh, VS = landscape(i)
    res = process(occ, Vh - VS, G["KW0"], G["tws"], G["win_lo"], G["win_hi"], G["P"]["L"], G["P"]["Nw"])
    return (i,) + res + whole_wall(occ, Vh, VS)


def first_hole_case(i, w):
    """Test case: arrangement i, wall w, the hole at the lowest row. Returns rows, eps, levels per t_w."""
    P = G["P"]
    L = P["L"]
    occ, Vh, VS = landscape(i)
    rows = np.flatnonzero(occ[w])
    y0 = int(rows[0])
    dm = int((y0 - rows[-1]) % L) if rows.size > 1 else L // 2
    dp = int((rows[1] - y0) % L) if rows.size > 1 else L - L // 2 + 1
    eps = cage_eps(Vh - VS, G["KW0"], L, w, y0, dm, dp)
    site_rows = (y0 + np.arange(-(dm - 1), dp)) % L
    n = eps.size
    lev = np.zeros((G["tws"].size, n))
    for t, tw in enumerate(G["tws"]):
        H = np.diag(eps) - tw * (np.eye(n, k=1) + np.eye(n, k=-1))
        lev[t] = np.linalg.eigvalsh(H)
    return y0, site_rows, eps, lev, occ, Vh, VS


def reference_check(wsmod, KS, KW):
    """Largest differences between this script's landscape of arrangement 0 and wallsea_v2."""
    P = G["P"]
    L, Nw, sp = P["L"], P["Nw"], P["sp"]
    occ, Vh, VS = landscape(0)
    v = G["sr"][0].astype(np.int64)
    VS_ref = wsmod.compute_VS(L, Nw, sp, v // L, v % L, KS)
    Vh_ref = np.zeros((Nw, L))
    wsmod.exact_Vh(Vh_ref, occ, KW, Nw, L)
    NW = occ.sum(axis=1).astype(np.int64)
    U = Vh - VS
    dmax = 0.0
    nmv = 0
    for w in range(Nw):
        for y0 in np.flatnonzero(occ[w]):
            for j in (-3, -2, -1, 1, 2, 3):
                y2 = (y0 + j) % L
                if occ[w, y2] == 1:
                    continue
                mine = U[w, y2] - G["KW0"][j % L] - (U[w, y0] - G["KW0"][0])
                ref = wsmod.dE_hop(w, int(y0), w, int(y2), Vh_ref, VS_ref, KW, NW, Nw, L, P["K"], P["n0"])
                dmax = max(dmax, abs(mine - ref))
                nmv += 1
    return np.abs(VS - VS_ref).max(), np.abs(Vh - Vh_ref).max(), dmax, nmv


def save(path, meta, acc, done):
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, done=done, **meta, **acc)
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True, help="production npz of wallsea_v2.py, mode walls")
    ap.add_argument("--wsdir", required=True, help="folder that holds wallsea_v2.py")
    ap.add_argument("--nsamp", type=int, default=64, help="number of arrangements, taken from index 0")
    ap.add_argument("--cores", type=int, default=128)
    ap.add_argument("--tag", default="run")
    ap.add_argument("--outdir", default="output")
    a = ap.parse_args()
    t0 = time.time()
    sys.path.insert(0, a.wsdir)
    import wallsea_v2 as ws
    d = np.load(a.data)
    P = json.loads(str(d["params"]))
    if P["mode"] != "walls":
        sys.exit("data file is not mode walls")
    L, Nw = P["L"], P["Nw"]
    have = d["have"]
    nsamp = min(a.nsamp, int(have.sum()))
    if not have[:nsamp].all():
        sys.exit("missing arrangements among the first nsamp")
    qs, Khh, KS = ws.build_tables(L, P["a"], P["kappa"], P["NF"], P["z"])
    KW = np.ascontiguousarray(Khh[(np.arange(Nw) * P["sp"]) % L, :])
    tws = np.array(TW_MEV) * 1.0e-3
    G.update(P=P, states=d["states_packed"][:nsamp], sr=d["sr_index"][:nsamp], FKW=np.fft.fft2(KW),
             FKSc=np.conj(np.fft.fft2(KS)), FKW0=np.fft.fft(KW[0, :]), fws=np.array(FW_MEV) * 1.0e-3, KW0=np.ascontiguousarray(KW[0, :]), tws=tws,
             win_lo=np.array([v[0] for v in WINDOWS_K]), win_hi=np.array([v[1] for v in WINDOWS_K]))
    print(f"data {a.data}\nL={L} walls={Nw} q_s={qs:.4f}/A hh(a)={Khh[1, 0] * 1e3:.3f} meV hh(2a)={Khh[2, 0] * 1e3:.3f} meV "
          f"arrangements={nsamp} t_w(meV)={TW_MEV}  setup {time.time() - t0:.1f}s", flush=True)
    dVS, dVh, dE, nmv = reference_check(ws, KS, KW)
    print(f"check against wallsea_v2, arrangement 0: max|VS - VS_ref| = {dVS:.3e} eV, max|Vh - Vh_ref| = {dVh:.3e} eV, "
          f"max|eps - dE_hop| over {nmv} moves by 1, 2, 3 sites = {dE:.3e} eV", flush=True)
    y0, site_rows, eps, lev, occ0, Vh0, VS0 = first_hole_case(0, 0)
    print(f"test case: arrangement 0, wall 0, hole at row {y0}, cage of {eps.size} sites", flush=True)
    for r, e in zip(site_rows, eps):
        print(f"  row {int(r):4d}  eps = {e * 1e3:.9f} meV", flush=True)
    for t, tw in enumerate(TW_MEV):
        print(f"  t_w = {tw:6.2f} meV: levels minus E_0 (meV): " + " ".join(f"{(x - lev[t, 0]) * 1e3:.6f}" for x in lev[t]),
              flush=True)
    process(occ0, Vh0 - VS0, G["KW0"], tws, G["win_lo"], G["win_hi"], L, Nw)      # compile before the fork
    tw0 = time.time()
    whole_wall(occ0, Vh0, VS0)
    print(f"whole-wall mode, one arrangement in the parent: {time.time() - tw0:.2f}s", flush=True)
    print(f"compiled {time.time() - t0:.1f}s", flush=True)
    os.makedirs(a.outdir, exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    stem = (f"tls_cage_walls_L{L}_x{int(round(P['x'] * 1000)):03d}_k{int(P['kappa'])}_n{int(round(P['nfill'] * 100)):02d}"
            f"_R{nsamp}_tw{len(TW_MEV)}_{a.tag}_c{a.cores}_{stamp}")
    out = os.path.join(a.outdir, stem + ".npz")
    ck = os.path.join(a.outdir, "ckpt_" + stem + ".npz")
    nt = tws.size
    meta = dict(params=json.dumps(P), source=a.data, tw_meV=np.array(TW_MEV), fw_meV=np.array(FW_MEV), EV_K=EV_K,
                E_edges_K=10.0 ** np.linspace(LOGK_MIN, LOGK_MAX, NB + 1), dist_edges_a=np.arange(ND + 1) * DSTEP,
                windows_K=np.array(WINDOWS_K), nsamp=nsamp, ncu=nsamp * L * L,
                test_row0=y0, test_rows=site_rows, test_eps_eV=eps, test_levels_eV=lev,
                check_dVS_dVh_dE=np.array([dVS, dVh, dE]))
    acc = dict(cnt_low=np.zeros((nt, NB + 2), np.int64), cnt_all=np.zeros((nt, NB + 2), np.int64),
               F_low=np.zeros((nt, NB + 2)), F_all=np.zeros((nt, NB + 2)),
               dist_low=np.zeros((nt, NB + 2, ND), np.int64), win=np.zeros((nt, len(WINDOWS_K), 4)),
               size_hist=np.zeros(L + 1, np.int64), gap_min_eV=np.full((nsamp, nt), np.nan),
               gap_min_loc=np.zeros((nsamp, nt, 3), np.int64), scalars=np.full((nsamp, 5), np.nan), off_cnt=np.zeros(4, np.int64),
               gs_off=np.zeros(nt, np.int64),
               have=np.zeros(nsamp, bool))
    nf = len(FW_MEV)
    acc.update(fw_cnt=np.zeros((nf, NB + 2), np.int64), fw_F=np.zeros((nf, NB + 2)),
               fw_win=np.zeros((nf, len(WINDOWS_K), 3)), fw_Fv=np.zeros((nf, NB + 2)), fw_gap_cnt=np.zeros((nf, NB + 2), np.int64),
               fw_sums=np.zeros((nf, 4)), fw_part_hist=np.zeros((nf, L + 1), np.int64),
               fw_gap_min_eV=np.full((nsamp, nf), np.nan))
    every = max(1, nsamp // 20)
    t1 = time.time()
    with mp.get_context("fork").Pool(processes=min(a.cores, nsamp)) as pool:
        for done, res in enumerate(pool.imap_unordered(one, range(nsamp), chunksize=1), 1):
            i, cl, ca, fl, fa, dl, wn, sh, gmin, gloc, sc, oc, go, wc, wF, ww, wg, ws_, wp, wm, wFv = res
            acc["fw_Fv"] += wFv
            acc["fw_cnt"] += wc
            acc["fw_F"] += wF
            acc["fw_win"] += ww
            acc["fw_gap_cnt"] += wg
            acc["fw_sums"] += ws_
            acc["fw_part_hist"] += wp
            acc["fw_gap_min_eV"][i] = wm
            acc["off_cnt"] += oc
            acc["gs_off"] += go
            acc["cnt_low"] += cl
            acc["cnt_all"] += ca
            acc["F_low"] += fl
            acc["F_all"] += fa
            acc["dist_low"] += dl
            acc["win"] += wn
            acc["size_hist"] += sh
            acc["gap_min_eV"][i] = gmin
            acc["gap_min_loc"][i] = gloc
            acc["scalars"][i] = sc
            acc["have"][i] = True
            if done % every == 0 or done == nsamp:
                save(ck, meta, acc, done)
                print(f"[{done}/{nsamp}] wall {time.time() - t1:.0f}s", flush=True)
    save(out, meta, acc, nsamp)
    print(f"saved {out}", flush=True)
    ncu = nsamp * L * L
    S = acc["scalars"]
    sh = acc["size_hist"]
    ns = np.arange(L + 1)
    print(f"holes per arrangement {S[:, 0].mean():.1f}  cages of one site {S[:, 1].sum() / S[:, 0].sum():.4f} of all  "
          f"mean cage size {(ns * sh).sum() / sh.sum():.3f}  largest cage {int(ns[sh > 0].max())}  "
          f"cage sites with eps < 0: {int(S[:, 2].sum())}  smallest eps off the saved site {S[:, 3].min() * 1e3:.6f} meV",
          flush=True)
    n5 = int(sh[5:].sum())
    ref = int(d["hlin"][0, :100].sum())
    print(f"cages of 5 or more sites: {n5}, of them with a site of eps < 0: {int(S[:, 4].sum())}", flush=True)
    print(f"cage sites with eps < 1 meV at distance 1, 2, 3, above 3: {acc['off_cnt'].tolist()}  "
          f"census of the source file, one-site moves below 1 meV, all {int(d['done'])} arrangements: {ref}", flush=True)
    n2 = int(sh[2:].sum())
    print("fraction of cages of 2 or more sites with the ground state centred off the saved site: "
          + "  ".join(f"{tw:g} meV: {acc['gs_off'][t] / n2:.4f}" for t, tw in enumerate(TW_MEV)), flush=True)
    for v, (lo, hi) in enumerate(WINDOWS_K):
        print(f"window {lo} to {hi} K: per K per Cu", flush=True)
        for t, tw in enumerate(TW_MEV):
            wv = acc["win"][t, v] / (ncu * (hi - lo))
            print(f"  t_w = {tw:6.2f} meV  n_TLS lowest {wv[0]:.4e} ({int(acc['win'][t, v, 0])} counts)  n_TLS all {wv[1]:.4e}  "
                  f"F lowest {wv[2]:.4e}  F all {wv[3]:.4e}", flush=True)
    for t, tw in enumerate(TW_MEV):
        g = acc["gap_min_eV"][:, t]
        j = int(np.argmin(g))
        print(f"t_w = {tw:6.2f} meV: smallest lowest gap {g[j] * EV_K:.5e} K = {g[j] * 1e3:.6e} meV "
              f"(arrangement {j}, wall {acc['gap_min_loc'][j, t, 0]}, row {acc['gap_min_loc'][j, t, 1]}, "
              f"cage of {acc['gap_min_loc'][j, t, 2]} sites)", flush=True)
    print("whole wall as free fermions on a ring of 120 sites (hole-hole energy inside the wall neglected):", flush=True)
    for t, tw in enumerate(FW_MEV):
        sm = acc["fw_sums"][t]
        nwl = sm[3]
        sp_K = sm[1] / nwl * EV_K
        print(f"  t_w = {tw:6.2f} meV  walls {int(nwl)}  mean smallest excitation {sm[0] / nwl * EV_K:.3f} K  "
              f"mean level spacing at the Fermi level {sp_K:.3f} K  density of states {1.0 / (sp_K * L):.4e} per K per wall site  "
              f"participation length at the Fermi level {sm[2] / nwl:.1f} sites  "
              f"smallest excitation found {np.nanmin(acc['fw_gap_min_eV'][:, t]) * EV_K:.4e} K", flush=True)
        for v, (lo, hi) in enumerate(WINDOWS_K):
            wv = acc["fw_win"][t, v] / (ncu * (hi - lo))
            print(f"      window {lo} to {hi} K: pairs {wv[0]:.4e} per K per Cu ({int(acc['fw_win'][t, v, 0])} counts)  "
                  f"F with the cut {wv[1]:.4e}  F from the hop operator {wv[2]:.4e} a^2 per K per Cu  "
                  f"ratio {wv[1] / wv[2] if wv[2] > 0 else float('nan'):.4f}", flush=True)
    print(f"total {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
