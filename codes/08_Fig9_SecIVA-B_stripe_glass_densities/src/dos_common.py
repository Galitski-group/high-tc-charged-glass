#!/usr/bin/env python3
"""dos_common.py: parts shared by dos_moves.py and dos_hw.py (stripe glass, analysis of quenched states). Module.

Purpose
    Model (Eq. (Ecl) of the paper; energies in eV, lengths in the Cu spacing a = 3.80 Angstrom, CGS-Gaussian, k_B = 1):
        E_cl = (1/2) sum_{i != j} h_i h_j U_ij - sum_{i,l} h_i Us_il + sum_w (lam/2L) (N_w - nu0 L)^2
        h_i = 0, 1: hole on wall site i;  l: Sr ions;  N_w: holes on wall w;  lam = 0.37 eV;  nu0 = 0.42.
        L x L Cu sites, periodic; L/4 walls along y, wall w = column x = 4 w, wall site (w, y).
        U_ij = Uh[(yj - yi) % L, (xj - xi) % L]: energy of two holes (table, eV, e^2/kappa included).
        Us_il = Us[(yi - py) % L, (xi - px) % L]: energy of a hole at site i and the Sr ion over the plaquette
                (px, py), whose centre is (px + 1/2, py + 1/2).
    Geometry, state files and table format: FORMAT.md in the folder 06_Fig7_SecIVA_stripe_glass_annealing/src.

    Potential used here: Vf[w, y] = -sum_l Us + sum over ALL holes j of Uh(i - j), the hole at i itself included
    with Uh[0, 0] (zero in the tables of the paper). The potential V of FORMAT.md is Vf - occ * Uh[0, 0].
    One hole from i to an empty site j:
        dE = (Vf[j] - Uh(j - i)) - (Vf[i] - Uh[0, 0])
             + (lam/2L) [(N_wi - 1 - n0)^2 - (N_wi - n0)^2 + (N_wj + 1 - n0)^2 - (N_wj - n0)^2]   (last line only for wi != wj)
        n0 = nu0 L.

    Energy bins of every histogram: logarithmic in kelvin, 20 per decade from 1e-4 K to 1e4 K (160 bins; column 0:
    below the range or not positive, columns 1..160: the bins, column 161: above). 1 K = 8.617333e-5 eV.
Inputs    a set folder of FORMAT.md (files sNNNN.npz with sr, occ; marker sNNNN.done; tables.bin).
          The second kind of source (class States, kind 'old', function old_tables) reads a result file of an earlier
          program, wallsea_v2.py, which is not part of this folder. It was used for a test against earlier numbers
          and is not needed for the paper.
Outputs   none by itself.
Usage     import dos_common as dc      (from a script in the same folder)
Needs     numpy, numba. check_against_core imports sw_core.py from ../../06_Fig7_SecIVA_stripe_glass_annealing/src (path line below).
Authors: see the paper.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
           "NUMBA_NUM_THREADS"):
    os.environ[_v] = "1"
import glob
import hashlib
import json
import math
import struct
import sys
# sw_core.py (core of the cooling program) is published once, in the folder 06_Fig7_SecIVA_stripe_glass_annealing of the folder codes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "06_Fig7_SecIVA_stripe_glass_annealing", "src"))

import numpy as np
from numba import njit

K_EV = 8.617333e-5          # eV per kelvin
LAM = 0.37                  # eV
NU0 = 0.42
SP = 4                      # distance between walls, in a
LOGK_MIN, LOGK_MAX, PER_DEC = -4.0, 4.0, 20
NB = int(round((LOGK_MAX - LOGK_MIN) * PER_DEC))
EDGES_K = 10.0 ** (LOGK_MIN + np.arange(NB + 1) / PER_DEC)
# the 20 moves of the draft, numbered as in FORMAT.md
MDW = np.array([0] * 6 + [1] * 7 + [-1] * 7, dtype=np.int64)
MDY = np.array([1, -1, 2, -2, 3, -3] + list(range(-3, 4)) + list(range(-3, 4)), dtype=np.int64)
NTYPE = 7
TYPE_NAMES = ["along1", "along2", "along3", "across_shift0", "across_shift1", "across_shift2", "across_shift3"]
MTYPE = np.array([abs(int(dy)) - 1 if dw == 0 else 3 + abs(int(dy)) for dw, dy in zip(MDW, MDY)], dtype=np.int64)


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def load_tables(path):
    """Tables Uh[dy, dx], Us[dy, dx] in eV from the binary format PWTB or from an npz with the keys Uh, Us."""
    if path.endswith(".npz"):
        Z = np.load(path)
        Uh = np.ascontiguousarray(Z["Uh"], dtype=np.float64)
        Us = np.ascontiguousarray(Z["Us"], dtype=np.float64)
        L = int(Uh.shape[0])
        hdr = None
    else:
        with open(path, "rb") as f:
            raw = f.read()
        if raw[:4] != b"PWTB":
            sys.exit("not a PWTB table file: " + path)
        L = struct.unpack("<i", raw[4:8])[0]
        if len(raw) != 48 + 16 * L * L:
            sys.exit("table file has the wrong size: %d bytes for L = %d" % (len(raw), L))
        hdr = struct.unpack("<5d", raw[8:48])
        arr = np.frombuffer(raw, dtype="<f8", offset=48, count=2 * L * L)
        Uh = np.ascontiguousarray(arr[:L * L].reshape(L, L))
        Us = np.ascontiguousarray(arr[L * L:].reshape(L, L))
    check_tables(Uh, Us)
    return dict(L=L, Uh=Uh, Us=Us, header=hdr, name=os.path.basename(path), md5=md5_of(path), path=path)


def check_tables(Uh, Us):
    """Symmetries that fix the index convention: fail loudly when a table does not have them."""
    L = Uh.shape[0]
    tol = 1e-9 * max(abs(Uh[0, 1]), 1e-12)
    if Uh.shape != (L, L) or Us.shape != (L, L):
        sys.exit("tables are not L x L")
    if abs(Uh[0, 1] - Uh[1, 0]) > tol or abs(Uh[0, 1] - Uh[0, L - 1]) > tol or abs(Uh[1, 2] - Uh[L - 1, 2]) > tol:
        sys.exit("Uh is not symmetric under dx <-> dy and d -> -d")
    tol = 1e-9 * abs(Us[0, 0])
    # the four corners of the plaquette (px, py) are the sites (px + dx, py + dy), dx, dy = 0, 1
    if abs(Us[0, 0] - Us[1, 1]) > tol or abs(Us[0, 0] - Us[0, 1]) > tol or abs(Us[0, 0] - Us[1, 0]) > tol:
        sys.exit("Us: the four corner sites of a plaquette are not equivalent; other convention of the Sr offset")
    if abs(Us[0, L - 1] - Us[0, 2]) > tol or abs(Us[L - 1, L - 1] - Us[2, 2]) > tol:
        sys.exit("Us is not symmetric about the plaquette centre")


class States:
    """List of quenched states. kind 'set': folder of FORMAT.md. kind 'old': npz of wallsea_v2.py."""

    def __init__(self, set_dir=None, old_npz=None, nsamp=0):
        self.kind = "set" if set_dir else "old"
        if set_dir:
            files = sorted(glob.glob(os.path.join(set_dir, "s[0-9][0-9][0-9][0-9].npz")))
            files = [f for f in files if os.path.exists(f[:-4] + ".done")]
            if nsamp > 0:
                files = files[:nsamp]
            if not files:
                sys.exit("no finished samples (sNNNN.npz with sNNNN.done) in " + set_dir)
            self.files = files
            self.n = len(files)
            z = np.load(files[0])
            self.L = int(z["L"])
            self.nw = int(z["nw"])
            self.ids = np.array([int(os.path.basename(f)[1:5]) for f in files], dtype=np.int64)
            self.source = set_dir
        else:
            d = np.load(old_npz)
            P = json.loads(str(d["params"]))
            if P["mode"] != "walls":
                sys.exit("old file is not mode walls")
            have = d["have"]
            n = int(have.sum()) if nsamp <= 0 else min(nsamp, int(have.sum()))
            if not have[:n].all():
                sys.exit("missing arrangements among the first %d" % n)
            self.P = P
            self.L, self.nw = int(P["L"]), int(P["Nw"])
            self.packed = d["states_packed"][:n]
            self.sr_index = d["sr_index"][:n]
            self.n = n
            self.ids = np.arange(n, dtype=np.int64)
            self.source = old_npz

    def get(self, k):
        """occ[nw, L] int8, px, py (int64 arrays of the Sr plaquettes), stored potential V of FORMAT.md or None."""
        if self.kind == "set":
            z = np.load(self.files[k])
            occ = np.ascontiguousarray(z["occ"], dtype=np.int8)
            sr = z["sr"]
            px = np.ascontiguousarray(sr[:, 0], dtype=np.int64)
            py = np.ascontiguousarray(sr[:, 1], dtype=np.int64)
            Vst = np.ascontiguousarray(z["V"], dtype=np.float64) if "V" in z.files else None
            tab = np.ascontiguousarray(z["table"], dtype=np.float64) if "table" in z.files else None
            return occ, px, py, Vst, tab
        occ = np.unpackbits(self.packed[k])[:self.nw * self.L].reshape(self.nw, self.L).astype(np.int8)
        v = self.sr_index[k].astype(np.int64)
        return np.ascontiguousarray(occ), v // self.L, v % self.L, None, None


def old_tables(wsdir, P):
    """Tables of the program of 2026-11-15 in the index convention of this run."""
    sys.path.insert(0, wsdir)
    import wallsea_v2 as ws
    L = int(P["L"])
    qs, Khh, KS = ws.build_tables(L, P["a"], P["kappa"], P["NF"], P["z"])
    # Khh[dx, dy]; KS[dx, dy] with the Sr ion displaced from the hole by (dx + 1/2, dy + 1/2):
    # hole minus plaquette index = (-dx, -dy)
    Uh = np.ascontiguousarray(Khh.T)
    idx = (-np.arange(L)) % L
    Us = np.ascontiguousarray(KS[np.ix_(idx, idx)].T)
    check_tables(Uh, Us)
    return dict(L=L, Uh=Uh, Us=Us, header=None, name="wallsea_v2.build_tables", md5="rebuilt", qs=qs)


@njit(cache=False)
def wall_potential(occ, px, py, Uh, Us, L, nw):
    """Vf[w, y] of the header: all Sr ions and all holes, direct sums over the tables."""
    V = np.zeros((nw, L))
    for a in range(px.size):
        for w in range(nw):
            dx = (SP * w - px[a]) % L
            for y in range(L):
                V[w, y] -= Us[(y - py[a]) % L, dx]
    for w2 in range(nw):
        for y2 in range(L):
            if occ[w2, y2] == 1:
                for w in range(nw):
                    dx = (SP * (w - w2)) % L
                    for y in range(L):
                        V[w, y] += Uh[(y - y2) % L, dx]
    return V


@njit(cache=False)
def move_energy(w, y, w2, y2, V, Uh, Nw, L, c2, n0):
    """Energy of one hole from (w, y) to the empty site (w2, y2)."""
    d = V[w2, y2] - Uh[(y2 - y) % L, (SP * (w2 - w)) % L] - V[w, y] + Uh[0, 0]
    if w2 != w:
        a = Nw[w] - n0
        b = Nw[w2] - n0
        d += c2 * ((a - 1.0) ** 2 - a * a + (b + 1.0) ** 2 - b * b)
    return d


@njit(cache=False)
def energy_direct(occ, px, py, Uh, Us, L, nw, lam, nu0):
    """E_cl by the double sums of the definition (no potential array). Slow; for checks."""
    nh = 0
    for w in range(nw):
        for y in range(L):
            if occ[w, y] == 1:
                nh += 1
    hx = np.empty(nh, np.int64)
    hy = np.empty(nh, np.int64)
    k = 0
    Ew = 0.0
    for w in range(nw):
        n = 0
        for y in range(L):
            if occ[w, y] == 1:
                hx[k] = SP * w
                hy[k] = y
                k += 1
                n += 1
        Ew += lam / (2.0 * L) * (n - nu0 * L) ** 2
    Ehh = 0.0
    for i in range(nh):
        for j in range(i):
            Ehh += Uh[(hy[i] - hy[j]) % L, (hx[i] - hx[j]) % L]
    Ehs = 0.0
    for i in range(nh):
        for a in range(px.size):
            Ehs -= Us[(hy[i] - py[a]) % L, (hx[i] - px[a]) % L]
    return Ehh + Ehs + Ew


@njit(cache=False)
def kbin(EK):
    """Column of the histograms for an energy in kelvin."""
    if EK <= 0.0:
        return 0
    b = int(math.floor((math.log10(EK) - LOGK_MIN) * PER_DEC))
    if b < 0:
        return 0
    if b >= NB:
        return NB + 1
    return b + 1


def set_params(set_dir, lam_arg=-1.0):
    """lam and nu0 of a set: from set.json of the set folder when it names them, else the draft's values;
    a non-negative lam_arg replaces lam."""
    lam, nu0 = LAM, NU0
    p = os.path.join(set_dir, "set.json") if set_dir else ""
    if p and os.path.exists(p):
        with open(p) as f:
            o = json.load(f)
        lam = float(o.get("lam", lam))
        nu0 = float(o.get("nu0", nu0))
    if lam_arg >= 0.0:
        lam = lam_arg
    return lam, nu0


def check_moves_direct(occ, px, py, V, tab, nmoves, seed, lam=LAM, nu0=NU0):
    """Largest difference between the fast move energy and E_cl(B) - E_cl(A) by the direct double sums, over
    nmoves moves drawn from the 20 moves of the draft (half along the wall, half across)."""
    L, Uh, Us = tab["L"], tab["Uh"], tab["Us"]
    nw = occ.shape[0]
    Nw = occ.sum(axis=1).astype(np.int64)
    rng = np.random.default_rng(seed)
    E0 = energy_direct(occ, px, py, Uh, Us, L, nw, lam, nu0)
    ws_, ys_ = np.nonzero(occ)
    worst = 0.0
    done = 0
    tries = 0
    while done < nmoves and tries < 100000:
        tries += 1
        h = int(rng.integers(ws_.size))
        m = int(rng.integers(6)) if done % 2 == 0 else int(6 + rng.integers(14))
        w, y = int(ws_[h]), int(ys_[h])
        w2, y2 = (w + int(MDW[m])) % nw, (y + int(MDY[m])) % L
        if occ[w2, y2] == 1:
            continue
        fast = move_energy(w, y, w2, y2, V, Uh, Nw, L, lam / (2.0 * L), nu0 * L)
        o2 = occ.copy()
        o2[w, y] = 0
        o2[w2, y2] = 1
        slow = energy_direct(o2, px, py, Uh, Us, L, nw, lam, nu0) - E0
        worst = max(worst, abs(fast - slow))
        done += 1
    return worst, done, E0


def save_npz(path, **arrays):
    """Atomic write: temporary file, then rename. Never overwrites."""
    if os.path.exists(path):
        sys.exit("result exists, not overwritten: " + path)
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        np.savez_compressed(f, **arrays)
    os.replace(tmp, path)


def prog_md5(*names):
    """md5 sums of the source files of this folder that made a result, as one string."""
    here = os.path.dirname(os.path.abspath(__file__))
    return " ".join("%s:%s" % (n, md5_of(os.path.join(here, n))) for n in names)


def check_against_core(sample_file, table_path, lam=LAM, nu0=NU0):
    """Move energies of this program against sw_core.local_moves (core of the cooling program) for every allowed
    move of the 20 of the draft in one sample file. Returns (largest difference in eV, number of moves, note)."""
    try:
        import sw_core as sw
    except Exception as exc:
        return float("nan"), 0, "sw_core not importable: %s" % exc
    try:
        ctab = sw.load_tables(table_path)
    except Exception as exc:
        return float("nan"), 0, "sw_core.load_tables refused the table: %s" % exc
    st = sw.load_state(sample_file)
    geo = sw.Geometry(ctab, lam=lam, nu0=nu0)
    Vsr = sw.sr_potential(geo, st["sr"])
    Vc = sw.potential(geo, Vsr, st["pos"])
    ref = sw.local_moves(st["pos"], st["occ_flat"], Vc, geo.K, geo.L, geo.nw, st["Nw"], geo.c2, geo.n0, sw.MDW, sw.MDY)
    L, nw = geo.L, geo.nw
    occ = np.ascontiguousarray(st["occ"], dtype=np.int8)
    px = np.ascontiguousarray(st["sr"][:, 0], dtype=np.int64)
    py = np.ascontiguousarray(st["sr"][:, 1], dtype=np.int64)
    V = wall_potential(occ, px, py, ctab["Uh"], ctab["Us"], L, nw)
    Nw = occ.sum(axis=1).astype(np.int64)
    worst = 0.0
    n = 0
    for h, i in enumerate(st["pos"]):
        w, y = divmod(int(i), L)
        for m in range(20):
            if np.isnan(ref[h, m]):
                continue
            w2, y2 = (w + int(MDW[m])) % nw, (y + int(MDY[m])) % L
            d = move_energy(w, y, w2, y2, V, ctab["Uh"], Nw, L, lam / (2.0 * L), nu0 * L)
            worst = max(worst, abs(d - ref[h, m]))
            n += 1
    return worst, n, getattr(sw, "STAMP", "sw_core")
