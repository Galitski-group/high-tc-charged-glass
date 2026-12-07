#!/usr/bin/env python3
"""wallsea_v2.py: classical energetics of holes on fixed straight walls in a CuO2 plane.

Purpose: simulated annealing of the holes on straight walls in the field of random Sr ions, descent to a
local minimum, list of the energies of all single moves out of that minimum, and the annealed configurations.

Model (energies in eV, lengths in Angstrom, CGS-Gaussian, e^2 = 14.3996 eV Angstrom):
  L x L Cu sites, periodic. Walls: straight columns X_w = sp*w (sp = 4), w = 0..L/sp-1, each of L sites.
  h_i = 0,1: a hole on wall site i. N_w: holes on wall w.
  Sr ions: xL^2 of them at random plaquette centres, z = 1.84 Angstrom above or below the plane.
  E = sum_w (K/(2L)) (N_w - n0 L)^2                      wall filling stiffness (f0 L is a constant)
    + (1/2) sum_{i != j} h_i h_j phi_hh(r_i - r_j)       hole-hole
    - sum_{i,a} h_i phi_hS(r_i - R_a)                    hole-Sr
    + eps0 * (number of wall holes)                      offset of the wall level against the sea
  phi(q, z) = (2 pi e^2 / kappa) exp(-q|z|) / (q + q_s), q_s = 2 pi e^2 N_F / (kappa a^2)
  (two-dimensional Thomas-Fermi screening by the itinerant holes; N_F per eV per Cu).
  With this kernel the plain sums over the point charges already contain the kinetic energy of
  the uniform sea (its q = 0 part), so no separate sea term is added.
Modes:
  walls: number of wall holes fixed (filling nfill). Moves: hop along a wall by 1, 2 or 3 sites,
         hop to a neighbouring wall (row shift up to 3).
  sea:   the same plus exchange of a hole between a wall site and the sea (insert, delete).
Per Sr arrangement: anneal (geometric schedule T0 -> T1), descent to a local minimum of the exact
energy, then the census: the energy change eps >= 0 of every single move out of that minimum.

Inputs: command-line options only (see main). No input file.
Outputs, in the folder --outdir (default output): one npz file
  dos_<mode>_L<L>_x<x>_k<kappa>_n<nfill>_sw<nsweep>_R<nsamp>_<tag>_c<cores>_<date-time>.npz with
  histograms of eps per move type (log bins, 10 microeV bins to 5 meV, 0.5 microeV bins to 50 microeV),
  per-sample scalars, and the annealed state of every arrangement: states_packed (hole occupation of the
  wall sites, packed to bits, row-major over [wall, row]), sr_index (index px * L + py of the plaquette
  centre of every Sr ion), have, state_shape. Density of moves n(eps) = counts / (Cu sites * bin width).
  A checkpoint file ckpt_<same name> is written during the run.
Usage (the run behind the figure, see wallsea_prod.sh):
  python3 wallsea_v2.py --mode walls --nsamp 7000 --cores 128 --tag prod
Requires numpy, scipy, numba.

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
from scipy import special

E2 = 14.3996          # e^2 in eV Angstrom
NT = 9                # move types: 0,1,2 along by 1,2,3; 3..6 wall to wall, row shift 0..3; 7 delete; 8 insert
TYPE_NAMES = ["along1", "along2", "along3", "ww_dy0", "ww_dy1", "ww_dy2", "ww_dy3", "to_sea", "from_sea"]
LOG_MIN, LOG_MAX, LOG_PER_DEC = -9.0, 0.0, 10
NLOG = int((LOG_MAX - LOG_MIN) * LOG_PER_DEC)
NLIN, LIN_MAX = 500, 5.0e-3
NFINE, FINE_MAX = 100, 5.0e-5
NSC = 12              # scalars per sample


# ---------------------------------------------------------------- kernels
def phi_hh(r, qs, kappa):
    """Screened potential of two charges in the plane, closed form (Struve H0 and Bessel Y0)."""
    r = np.asarray(r, dtype=float)
    x = qs * r
    out = np.empty_like(r)
    m = x < 30.0
    out[m] = (E2 / kappa) * (1.0 / r[m] - 0.5 * np.pi * qs * (special.struve(0, x[m]) - special.y0(x[m])))
    xm = x[~m]
    out[~m] = (E2 / kappa) / r[~m] * (1.0 / xm ** 2 - 9.0 / xm ** 4 + 225.0 / xm ** 6)
    return out


def _series_hS(r, z, qs, kappa):
    """Large-distance series of the screened potential of a plane charge and a charge at height z."""
    rho2 = r * r + z * z
    rho = np.sqrt(rho2)
    d1 = z / rho ** 3
    d2 = (2 * z * z - r * r) / rho ** 5
    d3 = 3 * z * (2 * z * z - 3 * r * r) / rho ** 7
    d4 = 3 * (8 * z ** 4 - 24 * z * z * r * r + 3 * r ** 4) / rho ** 9
    return (E2 / kappa) * (d1 / qs - d2 / qs ** 2 + d3 / qs ** 3 - d4 / qs ** 4)


def _quad_hS(ru, z, qs, kappa):
    """Simpson quadrature of (e^2/kappa) Int dq q/(q+qs) J0(q r) exp(-q z) for the radii ru."""
    nq = 60001
    q = np.linspace(0.0, 45.0 / z, nq)
    h = q[1] - q[0]
    w = np.ones(nq)
    w[1:-1:2] = 4.0
    w[2:-1:2] = 2.0
    g = w * (h / 3.0) * q / (q + qs) * np.exp(-q * z)
    out = np.empty(ru.size)
    for s in range(0, ru.size, 100):
        out[s:s + 100] = special.j0(np.outer(ru[s:s + 100], q)) @ g
    return (E2 / kappa) * out


def phi_hS(r, z, qs, kappa):
    r = np.asarray(r, dtype=float)
    flat = r.ravel()
    out = np.empty(flat.size)
    small = qs * np.sqrt(flat * flat + z * z) < 30.0
    if small.any():
        ru, inv = np.unique(np.round(flat[small], 9), return_inverse=True)
        out[small] = _quad_hS(ru, z, qs, kappa)[inv]
    out[~small] = _series_hS(flat[~small], z, qs, kappa)
    return out.reshape(r.shape)


def build_tables(L, a, kappa, NF, z, M=3):
    """Image-summed tables. Khh[dx, dy]: two plane charges separated by (dx, dy) sites.
    KS[dx, dy]: plane charge and a Sr ion displaced by (dx + 1/2, dy + 1/2) sites."""
    qs = 2.0 * np.pi * E2 * NF / (kappa * a * a)
    idx = np.arange(L)
    mi = ((idx + L // 2) % L) - L // 2
    hi = idx + 0.5
    mh = np.where(hi > L / 2, hi - L, hi)
    Khh = np.zeros((L, L))
    KS = np.zeros((L, L))
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            X = (mi[:, None] + m * L) * a
            Y = (mi[None, :] + n * L) * a
            r = np.sqrt(X * X + Y * Y)
            if m == 0 and n == 0:
                r[0, 0] = 1.0
                v = phi_hh(r, qs, kappa)
                v[0, 0] = 0.0
            else:
                v = phi_hh(r, qs, kappa)
            Khh += v
            X = (mh[:, None] + m * L) * a
            Y = (mh[None, :] + n * L) * a
            KS += phi_hS(np.sqrt(X * X + Y * Y), z, qs, kappa)
    return qs, np.ascontiguousarray(Khh), np.ascontiguousarray(KS)


# ---------------------------------------------------------------- Monte Carlo core (numba)
@njit(cache=False)
def compute_VS(L, Nw, sp, px, py, KS):
    VS = np.zeros((Nw, L))
    for a in range(px.size):
        for w in range(Nw):
            dx = (px[a] - w * sp) % L
            for y in range(L):
                VS[w, y] += KS[dx, (py[a] - y) % L]
    return VS


@njit(cache=False)
def addpot(Vh, KW, Nw, L, w0, y0, sgn, rw, ry):
    if rw < 0:
        for w in range(Nw):
            dw = (w - w0) % Nw
            for y in range(L):
                Vh[w, y] += sgn * KW[dw, (y - y0) % L]
    else:
        for ddw in range(-rw, rw + 1):
            w = (w0 + ddw) % Nw
            dw = ddw % Nw
            for ddy in range(-ry, ry + 1):
                Vh[w, (y0 + ddy) % L] += sgn * KW[dw, ddy % L]


@njit(cache=False)
def dEw(N, L, K, n0, d):
    """Change of the wall term when the wall goes from N to N + d holes (d = +1 or -1)."""
    return 0.5 * K / L * (2.0 * d * (N - n0 * L) + 1.0)


@njit(cache=False)
def dE_hop(w, y, w2, y2, Vh, VS, KW, NW, Nw, L, K, n0):
    d = (Vh[w2, y2] - KW[(w2 - w) % Nw, (y2 - y) % L]) - (Vh[w, y] - KW[0, 0]) - (VS[w2, y2] - VS[w, y])
    if w2 != w:
        d += dEw(NW[w], L, K, n0, -1) + dEw(NW[w2], L, K, n0, 1)
    return d


@njit(cache=False)
def dE_del(w, y, Vh, VS, KW, NW, L, K, n0, eps0):
    return -Vh[w, y] + 0.5 * KW[0, 0] + VS[w, y] + dEw(NW[w], L, K, n0, -1) - eps0


@njit(cache=False)
def dE_ins(w, y, Vh, VS, KW, NW, L, K, n0, eps0):
    return Vh[w, y] + 0.5 * KW[0, 0] - VS[w, y] + dEw(NW[w], L, K, n0, 1) + eps0


@njit(cache=False)
def do_hop(w, y, w2, y2, occ, hid, hw, hy, NW, Vh, KW, Nw, L, rw, ry):
    k = hid[w, y]
    occ[w, y] = 0
    hid[w, y] = -1
    occ[w2, y2] = 1
    hid[w2, y2] = k
    hw[k] = w2
    hy[k] = y2
    if w2 != w:
        NW[w] -= 1
        NW[w2] += 1
    addpot(Vh, KW, Nw, L, w, y, -1.0, rw, ry)
    addpot(Vh, KW, Nw, L, w2, y2, 1.0, rw, ry)


@njit(cache=False)
def do_del(w, y, occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, rw, ry):
    k = hid[w, y]
    last = nhA[0] - 1
    occ[w, y] = 0
    hid[w, y] = -1
    if k != last:
        hw[k] = hw[last]
        hy[k] = hy[last]
        hid[hw[k], hy[k]] = k
    nhA[0] = last
    NW[w] -= 1
    addpot(Vh, KW, Nw, L, w, y, -1.0, rw, ry)


@njit(cache=False)
def do_ins(w, y, occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, rw, ry):
    k = nhA[0]
    hw[k] = w
    hy[k] = y
    hid[w, y] = k
    occ[w, y] = 1
    nhA[0] = k + 1
    NW[w] += 1
    addpot(Vh, KW, Nw, L, w, y, 1.0, rw, ry)


@njit(cache=False)
def exact_Vh(Vh, occ, KW, Nw, L):
    Vh[:, :] = 0.0
    for w in range(Nw):
        for y in range(L):
            if occ[w, y] == 1:
                addpot(Vh, KW, Nw, L, w, y, 1.0, -1, -1)


@njit(cache=False)
def move_target(mv, w, y, Nw, L):
    """Move list of a hole: 0..5 along (+1,-1,+2,-2,+3,-3); 6..19 wall to wall (two sides, row shift -3..3)."""
    if mv < 6:
        d = mv // 2 + 1
        if mv % 2 == 1:
            d = -d
        return w, (y + d) % L, mv // 2
    m = mv - 6
    side = 1 if m < 7 else -1
    dy = (m % 7) - 3
    return (w + side) % Nw, (y + dy) % L, 3 + abs(dy)


@njit(cache=False)
def descend(occ, hid, hw, hy, nhA, NW, Vh, VS, KW, Nw, L, K, n0, eps0, sea):
    """First-improvement descent to a local minimum of the exact energy. Returns the number of moves."""
    tol = 1.0e-12
    nmoves = 0
    moved = True
    while moved:
        moved = False
        k = 0
        while k < nhA[0]:
            w = hw[k]
            y = hy[k]
            done = False
            for mv in range(20):
                w2, y2, t = move_target(mv, w, y, Nw, L)
                if occ[w2, y2] == 1:
                    continue
                if dE_hop(w, y, w2, y2, Vh, VS, KW, NW, Nw, L, K, n0) < -tol:
                    do_hop(w, y, w2, y2, occ, hid, hw, hy, NW, Vh, KW, Nw, L, -1, -1)
                    nmoves += 1
                    moved = True
                    done = True
                    break
            if done:
                continue                      # same hole again from its new site
            if sea and dE_del(w, y, Vh, VS, KW, NW, L, K, n0, eps0) < -tol:
                do_del(w, y, occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, -1, -1)
                nmoves += 1
                moved = True
                continue                      # slot k now holds another hole
            k += 1
        if sea:
            for w in range(Nw):
                for y in range(L):
                    if occ[w, y] == 0 and dE_ins(w, y, Vh, VS, KW, NW, L, K, n0, eps0) < -tol:
                        do_ins(w, y, occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, -1, -1)
                        nmoves += 1
                        moved = True
        if nmoves > 50000000:
            break
    return nmoves


@njit(cache=False)
def tally(e, t, hlog, hlin, hfine):
    if e <= 0.0:
        hlog[t, 0] += 1
    else:
        b = int(math.floor((math.log10(e) - LOG_MIN) * LOG_PER_DEC))
        if b < 0:
            hlog[t, 0] += 1
        elif b >= NLOG:
            hlog[t, NLOG + 1] += 1
        else:
            hlog[t, b + 1] += 1
    ep = e if e > 0.0 else 0.0
    if ep < LIN_MAX:
        hlin[t, int(ep / LIN_MAX * NLIN)] += 1
    if ep < FINE_MAX:
        hfine[t, int(ep / FINE_MAX * NFINE)] += 1


@njit(cache=False)
def run_sample(seed, L, Nw, nh0, VS, KW, K, n0, eps0, T0, T1, nsweep, sea, rw, ry):
    np.random.seed(seed)
    occ = np.zeros((Nw, L), np.int8)
    hid = -np.ones((Nw, L), np.int64)
    hw = np.zeros(Nw * L, np.int64)
    hy = np.zeros(Nw * L, np.int64)
    NW = np.zeros(Nw, np.int64)
    nhA = np.zeros(1, np.int64)
    Vh = np.zeros((Nw, L))
    hlog = np.zeros((NT, NLOG + 2), np.int64)
    hlin = np.zeros((NT, NLIN), np.int64)
    hfine = np.zeros((NT, NFINE), np.int64)
    sc = np.zeros(NSC)
    # start: holes spread evenly over the walls, random rows
    base = nh0 // Nw
    extra = nh0 % Nw
    for w in range(Nw):
        m = base + (1 if w < extra else 0)
        rows = np.random.permutation(L)
        for j in range(m):
            do_ins(w, rows[j], occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, -1, -1)
    # anneal: first 90 percent of the sweeps with truncated potential updates, then exact
    natt = 0
    nacc = 0
    switch = int(0.9 * nsweep)
    r1 = rw
    r2 = ry
    for s in range(nsweep):
        if s == switch:
            exact_Vh(Vh, occ, KW, Nw, L)
            r1 = -1
            r2 = -1
        T = T0 * (T1 / T0) ** (s / max(1, nsweep - 1))
        nh = nhA[0]
        for it in range(nh):
            if nhA[0] == 0:
                break
            k = np.random.randint(0, nhA[0])
            w = hw[k]
            y = hy[k]
            w2, y2, t = move_target(np.random.randint(0, 20), w, y, Nw, L)
            natt += 1
            if occ[w2, y2] == 1:
                continue
            d = dE_hop(w, y, w2, y2, Vh, VS, KW, NW, Nw, L, K, n0)
            if d <= 0.0 or np.random.random() < math.exp(-d / T):
                do_hop(w, y, w2, y2, occ, hid, hw, hy, NW, Vh, KW, Nw, L, r1, r2)
                nacc += 1
        if sea:
            for it in range((Nw * L) // 4):
                w = np.random.randint(0, Nw)
                y = np.random.randint(0, L)
                natt += 1
                if occ[w, y] == 1:
                    d = dE_del(w, y, Vh, VS, KW, NW, L, K, n0, eps0)
                    if d <= 0.0 or np.random.random() < math.exp(-d / T):
                        do_del(w, y, occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, r1, r2)
                        nacc += 1
                else:
                    d = dE_ins(w, y, Vh, VS, KW, NW, L, K, n0, eps0)
                    if d <= 0.0 or np.random.random() < math.exp(-d / T):
                        do_ins(w, y, occ, hid, hw, hy, nhA, NW, Vh, KW, Nw, L, r1, r2)
                        nacc += 1
    exact_Vh(Vh, occ, KW, Nw, L)
    nd = descend(occ, hid, hw, hy, nhA, NW, Vh, VS, KW, Nw, L, K, n0, eps0, sea)
    exact_Vh(Vh, occ, KW, Nw, L)
    nd += descend(occ, hid, hw, hy, nhA, NW, Vh, VS, KW, Nw, L, K, n0, eps0, sea)
    # census: every single move out of the minimum
    nneg = 0
    emin = 1.0e9
    for k in range(nhA[0]):
        w = hw[k]
        y = hy[k]
        for mv in range(20):
            w2, y2, t = move_target(mv, w, y, Nw, L)
            if occ[w2, y2] == 1:
                continue
            e = dE_hop(w, y, w2, y2, Vh, VS, KW, NW, Nw, L, K, n0)
            if e < -1.0e-10:
                nneg += 1
            if e < emin:
                emin = e
            tally(e, t, hlog, hlin, hfine)
        if sea:
            e = dE_del(w, y, Vh, VS, KW, NW, L, K, n0, eps0)
            if e < -1.0e-10:
                nneg += 1
            tally(e, 7, hlog, hlin, hfine)
    if sea:
        for w in range(Nw):
            for y in range(L):
                if occ[w, y] == 0:
                    e = dE_ins(w, y, Vh, VS, KW, NW, L, K, n0, eps0)
                    if e < -1.0e-10:
                        nneg += 1
                    tally(e, 8, hlog, hlin, hfine)
    # scalars
    nh = nhA[0]
    ehh = 0.0
    ehs = 0.0
    for k in range(nh):
        ehh += 0.5 * Vh[hw[k], hy[k]]
        ehs += VS[hw[k], hy[k]]
    ew = 0.0
    s1 = 0.0
    s2 = 0.0
    for w in range(Nw):
        ew += 0.5 * K / L * (NW[w] - n0 * L) ** 2
        f = NW[w] / L
        s1 += f
        s2 += f * f
    s1 /= Nw
    s2 = s2 / Nw - s1 * s1
    sc[0] = nh
    sc[1] = (ew + ehh - ehs + eps0 * nh) / (L * L)
    sc[2] = ew / (L * L)
    sc[3] = ehh / (L * L)
    sc[4] = ehs / (L * L)
    sc[5] = s1
    sc[6] = math.sqrt(max(s2, 0.0))
    sc[7] = nacc / max(1, natt)
    sc[8] = nd
    sc[9] = nneg
    sc[10] = emin
    vm = 0.0
    v2 = 0.0
    for w in range(Nw):
        for y in range(L):
            vm += VS[w, y]
            v2 += VS[w, y] ** 2
    vm /= Nw * L
    sc[11] = math.sqrt(max(v2 / (Nw * L) - vm * vm, 0.0))
    return hlog, hlin, hfine, sc, occ


# ---------------------------------------------------------------- driver
G = {}


def one(i):
    P = G["P"]
    L, Nw = P["L"], P["Nw"]
    rng = np.random.default_rng(P["seed"] + i)
    nsr = int(round(P["x"] * L * L))
    idx = rng.choice(2 * L * L, nsr, replace=False) % (L * L)
    px = (idx // L).astype(np.int64)
    py = (idx % L).astype(np.int64)
    VS = compute_VS(L, Nw, P["sp"], px, py, G["KS"])
    hlog, hlin, hfine, sc, occ = run_sample(P["seed"] + i, L, Nw, P["nh0"], VS, G["KW"], P["K"], P["n0"], P["eps0"],
                                            P["T0"], P["T1"], P["nsweep"], P["mode"] == "sea", P["rw"], P["ry"])
    # also return the annealed state (hole occupation of the wall sites, packed to bits,
    # row-major over [wall, row]) and the Sr positions (index px * L + py of the plaquette centre)
    return i, hlog, hlin, hfine, sc, nsr, np.packbits(occ.ravel()), idx.astype(np.uint16)


def save(path, P, acc, done):
    tmp = path + ".tmp.npz"
    np.savez_compressed(tmp, params=json.dumps(P), type_names=np.array(TYPE_NAMES), done=done,
             hlog=acc["hlog"], hlin=acc["hlin"], hfine=acc["hfine"], scalars=np.array(acc["sc"]),
             states_packed=acc["states"], sr_index=acc["sr"], have=acc["have"],
             state_shape=np.array([P["Nw"], P["L"]]),
             log_edges=10.0 ** np.linspace(LOG_MIN, LOG_MAX, NLOG + 1),
             lin_edges=np.linspace(0, LIN_MAX, NLIN + 1), fine_edges=np.linspace(0, FINE_MAX, NFINE + 1))
    os.replace(tmp, path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["walls", "sea"], required=True)
    ap.add_argument("--L", type=int, default=120)
    ap.add_argument("--sp", type=int, default=4, help="wall spacing in sites")
    ap.add_argument("--x", type=float, default=0.15, help="Sr content per Cu")
    ap.add_argument("--nfill", type=float, default=0.42, help="holes per wall site at the start (fixed in mode walls)")
    ap.add_argument("--kappa", type=float, default=30.0)
    ap.add_argument("--NF", type=float, default=4.5, help="density of states of the sea, per eV per Cu")
    ap.add_argument("--a", type=float, default=3.8)
    ap.add_argument("--z", type=float, default=1.84)
    ap.add_argument("--K", type=float, default=0.37)
    ap.add_argument("--n0", type=float, default=0.42)
    ap.add_argument("--eps0", type=float, default=0.0, help="energy per wall hole against the sea (mode sea)")
    ap.add_argument("--T0", type=float, default=0.05)
    ap.add_argument("--T1", type=float, default=1.0e-4)
    ap.add_argument("--nsweep", type=int, default=20000)
    ap.add_argument("--rw", type=int, default=3, help="anneal cutoff of potential updates, in walls")
    ap.add_argument("--ry", type=int, default=12, help="anneal cutoff of potential updates, in rows")
    ap.add_argument("--nsamp", type=int, default=128)
    ap.add_argument("--seed", type=int, default=20261115)
    ap.add_argument("--cores", type=int, default=128)
    ap.add_argument("--tag", default="run")
    ap.add_argument("--outdir", default="output")
    a = ap.parse_args()
    if a.L % a.sp:
        sys.exit("L must be a multiple of the wall spacing")
    P = vars(a).copy()
    P["Nw"] = a.L // a.sp
    P["nh0"] = int(round(a.nfill * P["Nw"] * a.L))
    t0 = time.time()
    qs, Khh, KS = build_tables(a.L, a.a, a.kappa, a.NF, a.z)
    P["qs"] = qs
    KW = np.ascontiguousarray(Khh[(np.arange(P["Nw"]) * a.sp) % a.L, :])
    G.update(P=P, KS=KS, KW=KW)
    rchk = np.array([30.0 / qs * 0.999])
    print(f"mode={a.mode} L={a.L} walls={P['Nw']} holes0={P['nh0']} Sr={int(round(a.x * a.L * a.L))} "
          f"kappa={a.kappa} q_s={qs:.4f}/A  tables {time.time() - t0:.1f}s", flush=True)
    print(f"kernel checks: hh(a)={Khh[1, 0] * 1e3:.3f} meV  hh(2a)={Khh[2, 0] * 1e3:.3f} meV  "
          f"hS(nearest)={KS[0, 0] * 1e3:.3f} meV  sum_hh={Khh.sum():.4f}  sum_hS={KS.sum():.4f}  1/N_F={1 / a.NF:.4f} eV  "
          f"quad/series at q_s rho=30: {(_quad_hS(np.sqrt(np.maximum(rchk ** 2 - a.z ** 2, 0)), a.z, qs, a.kappa) / _series_hS(np.sqrt(np.maximum(rchk ** 2 - a.z ** 2, 0)), a.z, qs, a.kappa))[0]:.6f}",
          flush=True)
    # compile in the parent on a small case, then fork
    Lc, Nc = 16, 4
    KWc = np.ascontiguousarray(Khh[(np.arange(Nc) * a.sp) % a.L, :Lc])
    VSc = compute_VS(Lc, Nc, a.sp, np.array([1, 5], np.int64), np.array([2, 7], np.int64),
                     np.ascontiguousarray(KS[:Lc, :Lc]))
    run_sample(1, Lc, Nc, 20, VSc, KWc, a.K, a.n0, a.eps0, a.T0, a.T1, 20, a.mode == "sea", 1, 3)
    print(f"compiled {time.time() - t0:.1f}s", flush=True)
    os.makedirs(a.outdir, exist_ok=True)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    stem = (f"dos_{a.mode}_L{a.L}_x{int(round(a.x * 1000)):03d}_k{int(a.kappa)}_n{int(round(a.nfill * 100)):02d}"
            f"_sw{a.nsweep}_R{a.nsamp}_{a.tag}_c{a.cores}_{stamp}")
    out = os.path.join(a.outdir, stem + ".npz")
    ck = os.path.join(a.outdir, "ckpt_" + stem + ".npz")
    acc = dict(hlog=np.zeros((NT, NLOG + 2), np.int64), hlin=np.zeros((NT, NLIN), np.int64),
               hfine=np.zeros((NT, NFINE), np.int64), sc=[])
    nsr0 = int(round(a.x * a.L * a.L))
    acc["states"] = np.zeros((a.nsamp, (P["Nw"] * a.L + 7) // 8), np.uint8)
    acc["sr"] = np.zeros((a.nsamp, nsr0), np.uint16)
    acc["have"] = np.zeros(a.nsamp, bool)
    every = max(1, a.nsamp // 50)
    t1 = time.time()
    with mp.get_context("fork").Pool(processes=a.cores) as pool:
        for done, res in enumerate(pool.imap_unordered(one, range(a.nsamp), chunksize=1), 1):
            i, hlog, hlin, hfine, sc, nsr, st, sri = res
            acc["states"][i] = st
            acc["sr"][i] = sri
            acc["have"][i] = True
            acc["hlog"] += hlog
            acc["hlin"] += hlin
            acc["hfine"] += hfine
            acc["sc"].append(np.concatenate(([i, nsr], sc)))
            if done % every == 0 or done == a.nsamp:
                save(ck, P, acc, done)
                print(f"[{done}/{a.nsamp}] wall {time.time() - t1:.0f}s", flush=True)
    save(out, P, acc, a.nsamp)
    S = np.array(acc["sc"])
    ncu = a.nsamp * a.L * a.L
    print(f"saved {out}", flush=True)
    print(f"holes on walls per Cu {S[:, 2].mean() / (a.L * a.L):.5f}  itinerant per Cu "
          f"{(S[:, 1].mean() - S[:, 2].mean()) / (a.L * a.L):.5f}  wall filling {S[:, 7].mean():.4f} +- {S[:, 8].mean():.4f} "
          f"(spread between walls)  rms Sr potential {S[:, 13].mean() * 1e3:.2f} meV  acceptance {S[:, 9].mean():.3f}  "
          f"descent moves {S[:, 10].mean():.1f}  negative census moves {int(S[:, 11].sum())}", flush=True)
    for t in range(NT):
        tot = acc["hlog"][t].sum()
        if tot == 0:
            continue
        lo = acc["hfine"][t][:2].sum() / (ncu * 1.0e-6)        # 0 to 1 microeV
        mid = acc["hlin"][t][:10].sum() / (ncu * 1.0e-4)       # 0 to 0.1 meV
        hi = acc["hlin"][t][:100].sum() / (ncu * 1.0e-3)       # 0 to 1 meV
        print(f"n(eps) per eV per Cu, {TYPE_NAMES[t]:9s}: 0-1 microeV {lo:8.3f} ({int(acc['hfine'][t][:2].sum())} counts)  "
              f"0-0.1 meV {mid:8.3f}  0-1 meV {hi:8.3f}  moves in census {int(tot)}", flush=True)


if __name__ == "__main__":
    main()
