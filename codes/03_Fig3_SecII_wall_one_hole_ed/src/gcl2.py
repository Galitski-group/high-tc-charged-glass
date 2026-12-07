"""Basis generation and Lanczos diagonalization for one or two holes of the t1-t2-t3-J_z model on the infinite
square lattice (module, imported by wall_ed_driver.py).

  H = - sum_{i != j, s} t_ij P c+_{is} c_{js} P + J sum_<ij> (S^z_i S^z_j - D n_i n_j / 4),  D = 1 or 0.

P projects out doubly occupied sites, t_ij = t1, t2, t3 for first, second and third neighbours, J is the Ising
exchange of nearest neighbours, D = 1 keeps the density term of Eq. (HtJz) of the paper and D = 0 drops it.

Basis: hole positions and the set F of spin deviations from a reference pattern R, generated from a seed by
hole hops. Reference patterns: 'neel' (Neel state), 'wall0' (straight antiphase wall between columns m = 0 and
m = 1), 'wall1' (the same wall shifted by one column for rows n >= 0, a step). Symmetry frames: 'bulk' (the state is
translated so that the first hole is at the origin; a translation by an odd vector is combined with the flip
of all spins, which maps the reference pattern onto itself), 'y' (translations along the wall only), 'ystep'
(translations along the wall that carry the step with the hole; needs R = 'wall1'). The basis is truncated by
  * weighted hop distance from the seed <= Dmax (shortest path; a t1 hop counts w1, t2 hop w2, t3 hop w3),
  * optional Ising energy <= Ecut_J * J above the seed (density convention),
  * box (|m| <= Mx, |n| <= My in the canonical frame).
With Ecut_J = None the basis is independent of t1, t2, t3, J (only which hop types exist matters), so one
enumeration serves every parameter set. Stored per state: weighted depth, extents (max|m|, max|n|), the
Ising energy without the density term in units of J/4 (integer) relative to the seed, and the number of
nearest-neighbour hole pairs n_hh. On the infinite lattice (z = 4 everywhere) the density term changes
energies at fixed hole number only through -(J/4) n_hh.
Stored per link: target, source, signed hop type (sign -1 when the hop lands on the label-swapped form of a
two-hole state), canonical translation (dm, dn). H_K(target, source) = t_type * sign * exp(i K.(dm, dn)).
Subsets (depth <= D', extents <= box') are principal submatrices: variational upper bounds.
Fermion signs: +t_ij in the basis c_{h_A} c_{h_B} |filled>, antisymmetric under label exchange.

Inputs: none (parameters are arguments of Basis and of its methods).
Outputs: Basis.save(path) writes one .npz file with the arrays of the basis; load(path) reads it back.
Usage: import gcl2; B = gcl2.Basis(...); B.enumerate([gcl2.code(m, n)]); E = B.lowest((t1, t2, t3), J).
Caution: load() reads the .npz file with pickling allowed and evaluates the stored string 'meta' with eval.
Load only basis files that you generated yourself.

Authors: see the paper.
"""
import time, struct, collections, sys
from array import array
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

OFF = 64
W = 128
NN = ((1, 0), (-1, 0), (0, 1), (0, -1))
DIAG = ((1, 1), (1, -1), (-1, 1), (-1, -1))
THIRD = ((2, 0), (-2, 0), (0, 2), (0, -2))


def code(m, n):
    return (m + OFF) * W + (n + OFF)


def decode(c):
    return c // W - OFF, c % W - OFF


def neel(m, n):
    return 1 if (m + n) % 2 == 0 else -1


def ref_neel(m, n):
    return neel(m, n)


def ref_wall0(m, n):
    return neel(m, n) if m <= 0 else -neel(m, n)


def ref_wall1(m, n):
    if m <= 0:
        return neel(m, n)
    if m >= 2:
        return -neel(m, n)
    return -neel(m, n) if n < 0 else neel(m, n)


REFS = {'neel': ref_neel, 'wall0': ref_wall0, 'wall1': ref_wall1}


def pack(hs, F):
    c = list(hs) + sorted(F)
    return struct.pack(f'<{len(c)}H', *c)


class Basis:
    def __init__(self, types=(1,), weights=(1, 2, 2), ref='neel', frame='bulk', box=(12, 12), Dmax=10,
                 Ecut_J=None, max_states=400_000_000, verbose=True, progress_every=2_000_000):
        self.types = tuple(types); self.weights = weights; self.ref = ref; self.frame = frame
        self.box = box; self.Dmax = Dmax; self.Ecut_J = Ecut_J; self.max_states = max_states
        self.verbose = verbose; self.progress_every = progress_every
        if frame == 'ystep' and ref != 'wall1':
            raise ValueError("'ystep' needs ref='wall1'")
        if frame == 'bulk' and ref != 'neel':
            raise ValueError("'bulk' needs ref='neel'")
        Rf = REFS[ref]
        self.R = [0] * (W * W)
        for m in range(-OFF, OFF):
            for n in range(-OFF, OFF):
                self.R[code(m, n)] = Rf(m, n)
        self.nb_off = [d[0] * W + d[1] for d in NN]
        hops = []
        for ty, dirs in ((1, NN), (2, DIAG), (3, THIRD)):
            if ty in self.types:
                hops += [(d[0] * W + d[1], ty, weights[ty - 1]) for d in dirs]
        self.hop_off = hops
        self.nn_set = set(self.nb_off)

    # ---- frame --------------------------------------------------------------------------------------------
    def canon(self, hs, F):
        """translate so that hs[0] is at the anchor; returns key, (dm, dn), hs', F'"""
        m, n = decode(hs[0])
        if self.frame == 'bulk':
            dm, dn = -m, -n
        elif self.frame in ('y', 'ystep'):
            dm, dn = 0, -n
        else:
            dm, dn = 0, 0
        o = dm * W + dn
        if o:
            hs2 = tuple(h + o for h in hs); F2 = [c + o for c in F]
        else:
            hs2 = tuple(hs); F2 = list(F)
        return hs2, F2, dm, dn

    def extent(self, hs, F):
        if self.frame == 'bulk':
            a = hs[0]; am, an = decode(a); e = 0
            for c in list(hs[1:]) + list(F):
                m, n = decode(c); e = max(e, abs(m - am), abs(n - an))
            return e, e
        em = 0; en = 0
        for c in list(hs) + list(F):
            m, n = decode(c); em = max(em, abs(m)); en = max(en, abs(n))
        return em, en

    def in_box(self, hs, F):
        Mx, My = self.box
        if self.frame == 'bulk':
            am, an = decode(hs[0])
            for c in list(hs[1:]) + list(F):
                m, n = decode(c)
                if abs(m - am) > Mx or abs(n - an) > My:
                    return False
            return True
        for c in list(hs) + list(F):
            m, n = decode(c)
            if abs(m) > Mx or abs(n) > My:
                return False
        return True

    # ---- static energy of the seed -------------------------------------------------------------------------
    def static_energy(self, hs, F, D):
        R = self.R
        sites = set(hs) | set(F)
        def sig(q):
            if q in hs: return 0
            return -R[q] if q in F else R[q]
        bl = set()
        for q in sites:
            for o in self.nb_off:
                p = q + o; bl.add((min(p, q), max(p, q)))
        E = 0.0
        for (p, q) in bl:
            a, b = sig(p), sig(q)
            E += 0.25 * (a * b - D * abs(a) * abs(b)) - 0.25 * (R[p] * R[q] - D)
        return E          # in units of J

    # ---- enumeration -------------------------------------------------------------------------------------
    def enumerate(self, holes0, F0=()):
        t0 = time.time()
        R = self.R; nb_off = self.nb_off; hop_off = self.hop_off; nn_set = self.nn_set
        two = len(holes0) == 2
        self.nholes = len(holes0)
        step = self.frame == 'ystep'
        Dmax = self.Dmax; Ecut4 = None if self.Ecut_J is None else 4 * self.Ecut_J + 1e-9
        uniform = len(set(w for (_, _, w) in hop_off)) == 1
        hs0, F0c, _, _ = self.canon(tuple(holes0), list(F0))
        key0 = pack(hs0, F0c)
        index = {key0: 0}
        keys = [key0]
        E4 = array('i', [0])                 # 4 E_without / J relative to the seed
        nhh0 = 1 if (two and (hs0[1] - hs0[0]) in nn_set) else 0
        NHH = array('b', [nhh0])
        dist = array('i', [0])
        buckets = collections.defaultdict(collections.deque); buckets[0].append(0)
        cur = 0
        rows, cols, codes, shm, shn = array('i'), array('i'), array('b'), array('b'), array('b')
        record_links = uniform
        while cur <= Dmax:
            bq = buckets.get(cur)
            if not bq:
                cur += 1; continue
            i = bq.popleft()
            if dist[i] != cur:
                continue                     # stale bucket entry (distance was lowered later)
            for (cands, ty, w, e4, nhh) in self._expand(keys[i], E4[i], two, step, R, nb_off, hop_off, nn_set):
                found = None
                for (key, sgn, dm, dn, hs2, F2) in cands:
                    k = index.get(key)
                    if k is not None:
                        found = (k, sgn, dm, dn); break
                nd = cur + w
                if found is None:
                    if nd > Dmax:
                        continue
                    if Ecut4 is not None and (e4 - nhh + nhh0) > Ecut4:
                        continue
                    if not all(self.in_box(hs2, F2) for (_, _, _, _, hs2, F2) in cands):
                        continue                 # label-symmetric box condition
                    key, sgn, dm, dn, _, _ = cands[0]
                    k = len(keys)
                    if k >= self.max_states:
                        raise RuntimeError("max_states reached")
                    index[key] = k; keys.append(key); E4.append(e4); NHH.append(nhh); dist.append(nd)
                    buckets[nd].append(k)
                    found = (k, 1, dm, dn)
                    if self.verbose and k % self.progress_every == 0:
                        print(f"    ... {k} states, distance {cur}, {time.time()-t0:.0f}s", flush=True)
                else:
                    k = found[0]
                    if nd < dist[k]:
                        dist[k] = nd; buckets[nd].append(k)
                if record_links:
                    k, sgn, dm, dn = found
                    rows.append(k); cols.append(i); codes.append(sgn * ty); shm.append(dm); shn.append(dn)
        self.t_enum1 = time.time() - t0
        if not record_links:
            # non-uniform weights: second pass collects every link among the final set
            for i in range(len(keys)):
                for (cands, ty, w, e4, nhh) in self._expand(keys[i], E4[i], two, step, R, nb_off, hop_off, nn_set):
                    for (key, sgn, dm, dn, hs2, F2) in cands:
                        k = index.get(key)
                        if k is not None:
                            rows.append(k); cols.append(i); codes.append(sgn * ty); shm.append(dm); shn.append(dn)
                            break
        self.index = index; self.keys = keys
        self.E4 = np.frombuffer(E4, dtype=np.int32).copy()
        self.nhh = np.frombuffer(NHH, dtype=np.int8).copy()
        self.dist = np.frombuffer(dist, dtype=np.int32).copy()
        self.rows = np.frombuffer(rows, dtype=np.int32).copy(); self.cols = np.frombuffer(cols, dtype=np.int32).copy()
        self.codes = np.frombuffer(codes, dtype=np.int8).copy()
        self.shm = np.frombuffer(shm, dtype=np.int8).copy(); self.shn = np.frombuffer(shn, dtype=np.int8).copy()
        self.n_states = len(keys); self.n_links = len(rows)
        self.nhh_seed = nhh0
        self.E_static = {D: self.static_energy(tuple(holes0), set(F0), D) for D in (0, 1)}
        ext = np.array([self.extent(*self.unpack(k)) for k in keys], dtype=np.int16).reshape(-1, 2)
        self.extm = ext[:, 0]; self.extn = ext[:, 1]
        self.t_enum = time.time() - t0
        if self.verbose:
            print(f"  enumerated {self.n_states} states, {self.n_links} links, frame={self.frame}, ref={self.ref}, "
                  f"box={self.box}, Dmax={self.Dmax}, Ecut_J={self.Ecut_J}, {self.t_enum:.1f}s", flush=True)
        return self.n_states

    def unpack(self, key):
        v = struct.unpack(f'<{len(key)//2}H', key)
        nh = self.nholes
        return tuple(v[:nh]), v[nh:]

    def _expand(self, key, e4i, two, step, R, nb_off, hop_off, nn_set):
        """all hops out of one state: list of (candidate framings, type, weight, e4, n_hh)"""
        nh = 2 if two else 1
        v = struct.unpack(f'<{len(key)//2}H', key)
        hs = v[:nh]; F = set(v[nh:])
        out = []
        for X in range(nh):
            h = hs[X]
            other = hs[1 - X] if two else -1
            for (o, ty, w) in hop_off:
                j = h + o
                if j == other:
                    continue
                rj = R[j]; sj = -rj if j in F else rj
                Sh = 0
                for oo in nb_off:
                    q = h + oo
                    if q == j or q == other: continue
                    rq = R[q]; Sh += sj * (-rq if q in F else rq)
                Sj = 0
                for oo in nb_off:
                    q = j + oo
                    if q == h or q == other: continue
                    rq = R[q]; Sj += sj * (-rq if q in F else rq)
                e4 = e4i + Sh - Sj
                Fn = set(F); Fn.discard(j)
                if sj != R[h]:
                    Fn.add(h)
                if step:
                    dnr = (j % W) - (h % W)
                    if dnr:
                        lo, hi = (0, dnr) if dnr > 0 else (dnr, 0)
                        for n in range(lo, hi):
                            c = code(1, n)
                            if c != j:
                                Fn ^= {c}
                nhs = [hs[0], hs[1]] if two else [hs[0]]
                nhs[X] = j
                nhh = 1 if (two and (nhs[1] - nhs[0]) in nn_set) else 0
                hs2, F2, dm, dn = self.canon(tuple(nhs), Fn)
                cands = [(pack(hs2, F2), 1, dm, dn, hs2, F2)]
                if two:
                    hs3, F3, dm3, dn3 = self.canon((nhs[1], nhs[0]), Fn)
                    cands.append((pack(hs3, F3), -1, dm3, dn3, hs3, F3))
                out.append((cands, ty, w, e4, nhh))
        return out

    # ---- Hamiltonian ---------------------------------------------------------------------------------------
    def subset(self, D=None, box=None):
        m = np.ones(self.n_states, dtype=bool)
        if D is not None:
            m &= self.dist <= D
        if box is not None:
            m &= (self.extm <= box[0]) & (self.extn <= box[1])
        return m

    def H_K(self, t, J, density, K=(0.0, 0.0), mask=None):
        """t = (t1, t2, t3); K = (Kx, Ky); mask = boolean subset of states (principal submatrix)"""
        tv = np.array([0.0, t[0], t[1], t[2]])
        amp = np.sign(self.codes) * tv[np.abs(self.codes)]
        diag = (J / 4.0) * (self.E4 - (self.nhh - self.nhh_seed) * (1 if density else 0))
        rows, cols = self.rows, self.cols
        if mask is not None:
            keep = mask[rows] & mask[cols]
            newidx = -np.ones(self.n_states, dtype=np.int64); newidx[mask] = np.arange(mask.sum())
            rows = newidx[rows[keep]]; cols = newidx[cols[keep]]; amp = amp[keep]
            ph = K[0] * self.shm[keep] + K[1] * self.shn[keep]
            diag = diag[mask]; N = int(mask.sum())
        else:
            ph = K[0] * self.shm + K[1] * self.shn; N = self.n_states
        if np.all(np.abs(np.sin(ph)) < 1e-14):
            H = sp.csr_matrix((amp * np.cos(ph), (rows, cols)), shape=(N, N))
            return H + sp.diags(diag)
        H = sp.csr_matrix((amp * np.exp(1j * ph), (rows, cols)), shape=(N, N))
        return H + sp.diags(diag.astype(np.complex128))

    def lowest(self, t, J, density=True, K=(0.0, 0.0), nev=1, mask=None, return_vec=False, tol=1e-10,
               check_herm=False):
        H = self.H_K(t, J, density, K, mask)
        if check_herm:
            herm = abs(H - H.getH()).max()
            if herm > 1e-9:
                raise RuntimeError(f"H not Hermitian: {herm}")
        N = H.shape[0]
        if N <= 800:
            w, v = np.linalg.eigh(H.toarray()); w = w[:nev]; v = v[:, :nev]
        else:
            w, v = eigsh(H, k=nev, which='SA', tol=tol, ncv=max(24, 4 * nev + 8))
            o = np.argsort(w); w = w[o]; v = v[:, o]
        return (w, v) if return_vec else w

    # ---- persistence ---------------------------------------------------------------------------------------
    def save(self, path, keys=False):
        meta = dict(types=self.types, weights=self.weights, ref=self.ref, frame=self.frame, box=self.box,
                    Dmax=self.Dmax, Ecut_J=self.Ecut_J, nholes=self.nholes, nhh_seed=self.nhh_seed,
                    E_static0=self.E_static[0], E_static1=self.E_static[1], t_enum=self.t_enum)
        arrs = dict(E4=self.E4, nhh=self.nhh, dist=self.dist, rows=self.rows, cols=self.cols, codes=self.codes,
                    shm=self.shm, shn=self.shn, extm=self.extm, extn=self.extn, meta=np.array(repr(meta)))
        if keys:
            arrs['keys'] = np.array(self.keys, dtype=object)
        tmp = path + '.tmp'
        with open(tmp, 'wb') as f:
            np.savez(f, **arrs)
        import os
        os.replace(tmp, path)


def load(path):
    d = np.load(path, allow_pickle=True)
    meta = eval(str(d['meta']))
    b = Basis.__new__(Basis)
    for k in ('types', 'weights', 'ref', 'frame', 'box', 'Dmax', 'Ecut_J', 'nholes', 'nhh_seed', 't_enum'):
        setattr(b, k, meta[k])
    b.E_static = {0: meta['E_static0'], 1: meta['E_static1']}
    for k in ('E4', 'nhh', 'dist', 'rows', 'cols', 'codes', 'shm', 'shn', 'extm', 'extn'):
        setattr(b, k, d[k])
    b.n_states = len(b.E4); b.n_links = len(b.rows)
    return b
