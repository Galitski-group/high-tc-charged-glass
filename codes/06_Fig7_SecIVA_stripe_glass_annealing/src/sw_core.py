#!/usr/bin/env python
"""sw_core.py: core routines of the stripe-glass simulation (module, imported by sw_cool.py and by the analysis programs).

Purpose
    Holes on straight parallel domain walls, Eq. (Ecl) of the paper, with the interaction read from a table file:
        E = (1/2) sum_{i != j} h_i h_j U_ij - sum_{i,l} h_i Us_il + sum_w (lam/2L) (N_w - nu0 L)^2
        h_i = 0, 1: hole on wall site i;  l: Sr ions;  N_w: holes on wall w;  lam = 0.37 eV, nu0 = 0.42.
        U_ij, Us_il: periodic L x L tables in eV (e^2/kappa included), Uh[dy, dx], Us[dy, dx], Uh[0, 0] = 0;
        Us[dy, dx] = hole at site (px + dx, py + dy), Sr ion over the plaquette (px, py).
    Geometry, indices, file formats: FORMAT.md beside this file. Walls along y, wall w is the column x = 4 w; wall site
    index i = w L + y. Reduced table K[dw % nw, dy % L] = Uh[dy % L, (4 dw) % L].

Contents
    load_tables(path)                      table file (binary format PWTB, or an npz) -> dict
    Geometry(tab)                          K, L, nw, nsite, c2 = lam/(2L), n0 = nu0 L
    sr_potential(geo, sr)                  Vsr_i = -sum_l Us_il on every wall site
    potential(geo, Vsr, pos)               V_i = Vsr_i + sum_{j != i} h_j U_ij on every wall site
    energy(geo, Vsr, V, pos, Nw)           total energy and its three parts, from V
    energy_direct(tab, sr, pos, Nw)        the same by the double sum over the full tables (slow; for checks)
    d_move(i, j, V, K, L, nw, Nw, c2, n0)  energy change of one hole i -> j (j empty)                 [numba]
    d_multi(src, dst, n, V, K, L, nw, Nw, c2, n0)  energy change of n holes src[k] -> dst[k] at once  [numba]
    valid_multi(src, dst, n, occ)          True when the final occupation is 0 or 1 everywhere         [numba]
    apply_move, apply_multi                update V, occ, pos, Nw in place                              [numba]
    pair_u(i, j, K, L, nw)                 U_ij of two wall sites                                       [numba]
    target(i, m, L, nw, MDW, MDY)          wall site reached from i by the local move m = 0 .. 19      [numba]
    levels(occ, V, Nw, L, nw, c2, n0)      add and remove levels of every wall site                    [numba]
    local_moves(pos, occ, V, K, L, nw, Nw, c2, n0)  dE of the 20 local moves of every hole (nan if blocked) [numba]
    make_sample(seed, L, nu0, xdop)        Sr ions and the random start                                [numba]
    save_state, load_state                 sample files of FORMAT.md

Inputs    a table file made by the programs of the folder 07_Fig8_SecIVA_coulomb_pseudopotential.
Outputs   none by itself. The self-test prints its numbers.
Usage     import sw_core as sw            (from a script in the same folder)
          python3 sw_core.py <table file>  self-test on a random state: energy from the potential against the double
                                           sum, move energies against energy differences computed from scratch
Units     lengths in the Cu spacing a; energies in eV; k_B = 1 (1 K = 8.617333e-5 eV).
Needs     numpy, numba.
Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import hashlib
import math
import struct

import numpy as np
from numba import njit

STAMP = "sw_core 20261126-0050"
E2 = 14.3996            # eV Angstrom
KAPPA = 30.0
A_CU = 3.80             # Angstrom
ZSR_A = 1.84            # Angstrom
EC = E2 / (KAPPA * A_CU)   # e^2/(kappa a), eV
LAM = 0.37              # eV
NU0 = 0.42
XDOP = 0.15
SPACING = 4
NMOVE = 20
KELVIN = 8.617333e-5    # eV
MDW = np.array([0, 0, 0, 0, 0, 0] + [1] * 7 + [-1] * 7, dtype=np.int64)
MDY = np.array([1, -1, 2, -2, 3, -3] + list(range(-3, 4)) + list(range(-3, 4)), dtype=np.int64)
NB = 32                 # quarter-decade bins from 1e-7 eV
LOG0 = -7.0
ECUT = 2.0e-3           # eV, local moves kept in the table of a sample file
NTAB = 30000
SNAP_TK = np.array([500.0, 250.0, 100.0, 50.0, 20.0, 10.0, 5.0, 2.0])
SCAL_NAMES = ["seed", "nacc", "npass", "nq", "check", "ident", "smax", "amin", "smean", "amean", "nneg", "nlow",
              "ntab", "nwmin", "nwmax", "nh", "echeck", "E", "sec_cool", "sec_total"]


# ---- tables --------------------------------------------------------------------------------------------------
def md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_tables(path, kernel=None):
    """Table file -> dict(L, Uh, Us, md5, name, header). Uh, Us: float64 [L, L] in eV, index [dy, dx].
    Binary: 4 bytes PWTB, int32 L, doubles a, kappa, NF, z, qs, then L*L doubles Uh, L*L doubles Us.
    npz: arrays Uh, Us, or Uh_<kernel>_eV, Us_<kernel>_eV (kernel named by the argument)."""
    if path.endswith(".npz"):
        z = np.load(path)
        if "Uh" in z.files:
            uh, us = z["Uh"], z["Us"]
        else:
            if kernel is None:
                raise ValueError("npz table without arrays Uh, Us: name the kernel")
            uh, us = z["Uh_%s_eV" % kernel], z["Us_%s_eV" % kernel]
        L = uh.shape[0]
        hdr = (A_CU, KAPPA, float("nan"), ZSR_A, float("nan"))
    else:
        with open(path, "rb") as f:
            if f.read(4) != b"PWTB":
                raise ValueError("not a PWTB table file: " + path)
            L = struct.unpack("<i", f.read(4))[0]
            hdr = struct.unpack("<5d", f.read(40))
            uh = np.frombuffer(f.read(8 * L * L), dtype="<f8").reshape(L, L)
            us = np.frombuffer(f.read(8 * L * L), dtype="<f8").reshape(L, L)
    uh = np.ascontiguousarray(uh, dtype=np.float64).copy()
    us = np.ascontiguousarray(us, dtype=np.float64).copy()
    if uh.shape != (L, L) or us.shape != (L, L):
        raise ValueError("table shape")
    if L % SPACING:
        raise ValueError("L must be a multiple of %d" % SPACING)
    if uh[0, 0] != 0.0:
        raise ValueError("Uh[0, 0] must be 0")
    return dict(L=int(L), Uh=uh, Us=us, md5=md5sum(path), name=os.path.basename(path), header=hdr, path=path)


def table_symmetry(tab):
    """Largest violations of Uh(R) = Uh(-R) and of the mirror symmetries of Uh, and of the mirror about the plaquette
    centre for Us, in eV (the programs use only Uh(R) = Uh(-R))."""
    uh, us = tab["Uh"], tab["Us"]
    L = tab["L"]
    idx = (-np.arange(L)) % L
    inv = np.abs(uh - uh[idx][:, idx]).max()
    mx = np.abs(uh - uh[:, idx]).max()
    sw = np.abs(uh - uh.T).max()
    idp = (1 - np.arange(L)) % L
    sinv = np.abs(us - us[idp][:, idp]).max()
    return dict(inversion=float(inv), mirror_x=float(mx), swap_xy=float(sw), sr_inversion=float(sinv))


class Geometry(object):
    """Reduced table of the walls and the constants of the parabola term."""

    def __init__(self, tab, lam=LAM, nu0=NU0):
        L = tab["L"]
        self.L = L
        self.nw = L // SPACING
        self.nsite = self.nw * L
        self.lam = lam
        self.nu0 = nu0
        self.c2 = lam / (2.0 * L)
        self.n0 = nu0 * L
        K = np.empty((self.nw, L))
        for dw in range(self.nw):
            K[dw, :] = tab["Uh"][:, (SPACING * dw) % L]
        self.K = np.ascontiguousarray(K)
        self.Us = tab["Us"]
        self.tab = tab


@njit(cache=False)
def _sr_potential(L, nw, px, py, Us):
    V = np.zeros(nw * L)
    for n in range(px.size):
        for w in range(nw):
            dx = (SPACING * w - px[n]) % L
            base = w * L
            y0 = py[n]
            for y in range(y0, L):
                V[base + y] -= Us[y - y0, dx]
            for y in range(0, y0):
                V[base + y] -= Us[y - y0 + L, dx]
    return V


def sr_potential(geo, sr):
    sr = np.asarray(sr)
    return _sr_potential(geo.L, geo.nw, sr[:, 0].astype(np.int64), sr[:, 1].astype(np.int64), geo.Us)


@njit(cache=False)
def add_hole(V, j, K, L, nw, sgn):
    """Add (sgn = +1) or remove (sgn = -1) the potential of a hole at wall site j on every wall site."""
    wj = j // L
    yj = j - wj * L
    for wk in range(nw):
        a = wk - wj
        if a < 0:
            a += nw
        base = wk * L
        for yk in range(yj, L):
            V[base + yk] += sgn * K[a, yk - yj]
        for yk in range(0, yj):
            V[base + yk] += sgn * K[a, yk - yj + L]


@njit(cache=False)
def _potential(Vsr, pos, K, L, nw):
    V = Vsr.copy()
    for h in range(pos.size):
        add_hole(V, pos[h], K, L, nw, 1.0)
    return V


def potential(geo, Vsr, pos):
    return _potential(Vsr, np.asarray(pos).astype(np.int64), geo.K, geo.L, geo.nw)


@njit(cache=False)
def _energy(Vsr, V, pos, Nw, c2, n0):
    ehh = 0.0
    esr = 0.0
    for h in range(pos.size):
        i = pos[h]
        ehh += V[i] - Vsr[i]
        esr += Vsr[i]
    ehh *= 0.5
    epar = 0.0
    for w in range(Nw.size):
        epar += c2 * (Nw[w] - n0) ** 2
    return ehh + esr + epar, ehh, esr, epar


def energy(geo, Vsr, V, pos, Nw):
    e, ehh, esr, epar = _energy(Vsr, V, np.asarray(pos).astype(np.int64), np.asarray(Nw).astype(np.int64), geo.c2, geo.n0)
    return e, np.array([ehh, esr, epar])


def energy_direct(tab, sr, pos, Nw, lam=LAM, nu0=NU0):
    """Total energy by the double sums over the full tables Uh, Us (no use of K or V)."""
    L = tab["L"]
    pos = np.asarray(pos).astype(np.int64)
    x = SPACING * (pos // L)
    y = pos % L
    uh, us = tab["Uh"], tab["Us"]
    ehh = 0.0
    for k in range(pos.size):
        ehh += uh[(y - y[k]) % L, (x - x[k]) % L].sum()
    ehh *= 0.5
    sr = np.asarray(sr)
    esr = 0.0
    for n in range(sr.shape[0]):
        esr -= us[(y - sr[n, 1]) % L, (x - sr[n, 0]) % L].sum()
    epar = (lam / (2.0 * L)) * ((np.asarray(Nw) - nu0 * L) ** 2).sum()
    return ehh + esr + epar, np.array([ehh, esr, epar])


# ---- moves ---------------------------------------------------------------------------------------------------
@njit(cache=False)
def pair_u(i, j, K, L, nw):
    """U_ij of two wall sites (0 for i = j)."""
    wi = i // L
    wj = j // L
    dw = wj - wi
    if dw < 0:
        dw += nw
    dy = (j - wj * L) - (i - wi * L)
    if dy < 0:
        dy += L
    return K[dw, dy]


@njit(cache=False)
def d_move(i, j, V, K, L, nw, Nw, c2, n0):
    """Energy change when the hole at wall site i goes to the empty wall site j."""
    wi = i // L
    wj = j // L
    d = V[j] - V[i] - pair_u(i, j, K, L, nw)
    if wi != wj:
        a = Nw[wi] - n0
        b = Nw[wj] - n0
        d += c2 * ((a - 1.0) ** 2 - a * a + (b + 1.0) ** 2 - b * b)
    return d


@njit(cache=False)
def d_multi(src, dst, n, V, K, L, nw, Nw, c2, n0):
    """Energy change when the n holes at src[0..n-1] go to dst[0..n-1] at the same time.
    dE = sum_k (V[dst_k] - V[src_k] - U(src_k, dst_k))
         + sum_{k<l} [U(dst_k, dst_l) + U(src_k, src_l) - U(dst_k, src_l) - U(src_k, dst_l)] + change of the parabola term.
    Exact whenever the final occupation is 0 or 1 on every site (U(i, i) = 0 in the table)."""
    d = 0.0
    for k in range(n):
        d += V[dst[k]] - V[src[k]] - pair_u(src[k], dst[k], K, L, nw)
    for k in range(n):
        for l in range(k + 1, n):
            d += (pair_u(dst[k], dst[l], K, L, nw) + pair_u(src[k], src[l], K, L, nw)
                  - pair_u(dst[k], src[l], K, L, nw) - pair_u(src[k], dst[l], K, L, nw))
    # parabola: walls touched, each counted once
    for k in range(2 * n):
        w = (src[k] if k < n else dst[k - n]) // L
        first = True
        for q in range(k):
            wq = (src[q] if q < n else dst[q - n]) // L
            if wq == w:
                first = False
                break
        if first:
            dn = 0
            for q in range(n):
                if src[q] // L == w:
                    dn -= 1
                if dst[q] // L == w:
                    dn += 1
            if dn != 0:
                a = Nw[w] - n0
                d += c2 * ((a + dn) ** 2 - a * a)
    return d


@njit(cache=False)
def valid_multi(src, dst, n, occ):
    """True when every src site is occupied, the sources are distinct, the targets are distinct, and every target is
    empty or is the source of another displacement."""
    for k in range(n):
        if occ[src[k]] != 1:
            return False
        if src[k] == dst[k]:
            return False
        for l in range(k + 1, n):
            if src[k] == src[l] or dst[k] == dst[l]:
                return False
    for k in range(n):
        if occ[dst[k]] == 1:
            vac = False
            for l in range(n):
                if src[l] == dst[k]:
                    vac = True
            if not vac:
                return False
    return True


@njit(cache=False)
def apply_move(h, i, j, V, K, L, nw, Nw, occ, pos):
    """Move hole h from wall site i to the empty wall site j; V, occ, pos, Nw updated in place."""
    add_hole(V, j, K, L, nw, 1.0)
    add_hole(V, i, K, L, nw, -1.0)
    occ[i] = 0
    occ[j] = 1
    pos[h] = j
    Nw[i // L] -= 1
    Nw[j // L] += 1


@njit(cache=False)
def apply_multi(hs, dst, n, V, K, L, nw, Nw, occ, pos):
    """Move the holes with labels hs[0..n-1] (now at pos[hs[k]]) to dst[0..n-1] at once."""
    for k in range(n):
        i = pos[hs[k]]
        add_hole(V, i, K, L, nw, -1.0)
        occ[i] = 0
        Nw[i // L] -= 1
    for k in range(n):
        j = dst[k]
        add_hole(V, j, K, L, nw, 1.0)
        occ[j] = 1
        pos[hs[k]] = j
        Nw[j // L] += 1


@njit(cache=False)
def target(i, m, L, nw, mdw, mdy):
    wi = i // L
    yi = i - wi * L
    wj = (wi + mdw[m]) % nw
    yj = (yi + mdy[m]) % L
    return wj * L + yj


@njit(cache=False)
def levels(occ, V, Nw, L, nw, c2, n0):
    """lev[i] = s_i = E(state) - E(state without the hole at i) for an occupied site,
       lev[j] = a_j = E(state plus a hole at j) - E(state) for an empty site."""
    lev = np.empty(nw * L)
    for kk in range(nw * L):
        a = Nw[kk // L] - n0
        if occ[kk] == 1:
            lev[kk] = V[kk] + c2 * (a * a - (a - 1.0) ** 2)
        else:
            lev[kk] = V[kk] + c2 * ((a + 1.0) ** 2 - a * a)
    return lev


@njit(cache=False)
def local_moves(pos, occ, V, K, L, nw, Nw, c2, n0, mdw, mdy):
    """dE[h, m] of the 20 local moves of every hole; nan where the target site is occupied."""
    out = np.full((pos.size, NMOVE), np.nan)
    for h in range(pos.size):
        i = pos[h]
        for m in range(NMOVE):
            j = target(i, m, L, nw, mdw, mdy)
            if occ[j] == 0:
                out[h, m] = d_move(i, j, V, K, L, nw, Nw, c2, n0)
    return out


# ---- sample ----------------------------------------------------------------------------------------------------
@njit(cache=False)
def make_sample(seed, L, nu0, xdop):
    """Sr ions and the random start. Seeds the generator and draws the random numbers in this order:
    permutation(2 L^2) for the Sr places, permutation(nw) for the walls that get an extra hole, permutation(L) per wall.
    Returns sr [nSr, 3] (px, py, sign), pos [nh], occ [nsite], Nw [nw]."""
    np.random.seed(seed)
    nw = L // SPACING
    nsite = nw * L
    nsr = int(round(xdop * L * L))
    perm = np.random.permutation(2 * L * L)
    sr = np.empty((nsr, 3), dtype=np.int64)
    for n in range(nsr):
        p = perm[n] % (L * L)
        px = p // L
        sr[n, 0] = px
        sr[n, 1] = p - px * L
        sr[n, 2] = 1 if perm[n] < L * L else -1
    nh = int(round(nu0 * L * nw))
    basecount = nh // nw
    extra = nh - basecount * nw
    wperm = np.random.permutation(nw)
    occ = np.zeros(nsite, dtype=np.int8)
    pos = np.empty(nh, dtype=np.int64)
    Nw = np.zeros(nw, dtype=np.int64)
    k = 0
    for w in range(nw):
        cnt = basecount
        for e in range(extra):
            if wperm[e] == w:
                cnt += 1
        yp = np.random.permutation(L)
        for n in range(cnt):
            s = w * L + yp[n]
            occ[s] = 1
            pos[k] = s
            k += 1
        Nw[w] = cnt
    return sr, pos, occ, Nw


# ---- sample files ----------------------------------------------------------------------------------------------
def save_state(path, **arrays):
    """Atomic write of a sample file (FORMAT.md, section 3)."""
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        np.savez_compressed(f, **arrays)
    os.replace(tmp, path)


def load_state(path):
    z = np.load(path, allow_pickle=False)
    st = {k: z[k] for k in z.files}
    for k in ("L", "nw", "seed", "mode"):
        if k in st:
            st[k] = int(st[k])
    for k in ("E", "cooled_E", "init_E"):
        if k in st:
            st[k] = float(st[k])
    for k in ("pos", "Nw"):
        if k in st:
            st[k] = st[k].astype(np.int64)
    if "occ" in st:
        st["occ_flat"] = np.ascontiguousarray(st["occ"]).reshape(-1).astype(np.int8)
    return st


def selftest(path, seed=7):
    """Checks of the routines on a random state: energy from V against the double sum; d_move and d_multi against
    energy differences computed from scratch."""
    tab = load_tables(path)
    geo = Geometry(tab)
    L, nw = geo.L, geo.nw
    sr, pos, occ, Nw = make_sample(seed, L, NU0, XDOP)
    Vsr = sr_potential(geo, sr)
    V = potential(geo, Vsr, pos)
    e, parts = energy(geo, Vsr, V, pos, Nw)
    ed, partsd = energy_direct(tab, sr, pos, Nw)
    rng = np.random.default_rng(seed)
    worst1 = 0.0
    worstn = 0.0
    nchain = 0
    for trial in range(40):
        n = 1 + trial % 3
        hs = rng.choice(pos.size, size=n, replace=False)
        src = pos[hs].copy()
        dst = np.empty(n, dtype=np.int64)
        for k in range(n):
            while True:
                if k > 0 and trial % 4 == 3:
                    j = src[k - 1]          # chain: enter the site the previous hole leaves
                else:
                    j = target(src[k], rng.integers(NMOVE), L, nw, MDW, MDY) if trial % 2 else rng.integers(geo.nsite)
                if (occ[j] == 0 or (j in src and j != src[k])) and j not in dst[:k]:
                    dst[k] = j
                    break
        if not valid_multi(src, dst, n, occ):
            continue
        if any(d in src for d in dst):
            nchain += 1
        d = d_multi(src, dst, n, V, geo.K, L, nw, Nw, geo.c2, geo.n0)
        pos2 = pos.copy()
        pos2[hs] = dst
        Nw2 = np.bincount(pos2 // L, minlength=nw)
        e2, _ = energy_direct(tab, sr, pos2, Nw2)
        worstn = max(worstn, abs(d - (e2 - ed)))
        if n == 1:
            d1 = d_move(src[0], dst[0], V, geo.K, L, nw, Nw, geo.c2, geo.n0)
            worst1 = max(worst1, abs(d1 - (e2 - ed)))
    # apply_multi against a rebuild
    hs = rng.choice(pos.size, size=3, replace=False)
    dst = np.empty(3, dtype=np.int64)
    k = 0
    while k < 3:
        j = rng.integers(geo.nsite)
        if occ[j] == 0 and j not in dst[:k]:
            dst[k] = j
            k += 1
    V2, occ2, pos2, Nw2 = V.copy(), occ.copy(), pos.copy(), Nw.copy()
    apply_multi(hs, dst, 3, V2, geo.K, L, nw, Nw2, occ2, pos2)
    V3 = potential(geo, Vsr, pos2)
    return dict(L=L, E=e, E_direct=ed, dE_energy=abs(e - ed), parts=parts.tolist(), worst_d_move=worst1,
                worst_d_multi=worstn, chains_tested=nchain, apply_multi=float(np.abs(V2 - V3).max()),
                symmetry=table_symmetry(tab))


if __name__ == "__main__":
    import sys
    r = selftest(sys.argv[1])
    for k, v in r.items():
        print(k, v)
