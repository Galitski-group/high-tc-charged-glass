"""t-J_z and t-J models on finite square-lattice clusters: geometry and term lists (module, imported by the DMRG
drivers tjz_dmrg_b2.py and tj_dmrg_b2.py and by analyze_tjz.py).

Model (Eq. (HtJz) of the paper; N_h fixed, so the -mu sum n_i term is a constant and is dropped):
  H = - sum_{i != j, sigma} t_ij P c+_{i sigma} c_{j sigma} P + J sum_<ij> ( S^z_i S^z_j - c_d n_i n_j / 4 )
      + sum_i ( a_i S^z_i + b_i n_i )
  c_d = 1: density term on (the paper); c_d = 0: control without it.
The transverse part of the Heisenberg exchange of the t-J model is added by the driver tj_dmrg_b2.py on the bonds
listed here.
Sites (m, n): m = column (x) = 0..Lx-1, n = row (y) = 0..Ly-1. Jordan-Wigner / MPS order i = m*Ly + n.
x open (periodic allowed for validation only); y periodic ("pbc") or open ("obc").
t_ij: t1 for displacements (+-1,0),(0,+-1); t2 for (+-1,+-1); t3 for (+-2,0),(0,+-2).
  Each unordered pair enters as  amp * sum_sigma (c+_i c_j + c+_j c_i)  with amp = -sum_shell t_shell * mult.
  mult = number of displacement vectors (up to sign) that join the pair. On small periodic sizes two vectors
  can join the same pair (t3 along y on Ly = 4). multipath="count" keeps both (the finite-size version of the
  infinite-lattice sum over displacements, which samples the infinite-lattice band at the allowed momenta);
  "single" caps mult at 1 per shell. Reported in meta. The 12 x 6 box of the paper is open in both directions,
  so mult = 1 everywhere.
Static terms a_i (coefficient of S^z_i) and b_i (coefficient of n_i):
  frozen frame: spins s_f = +-1/2 on sites just outside an open edge, never vacated (the h_p -> infinity
    limit of pinning an outer layer). Each frame neighbour f of interior site i adds J s_f to a_i and
    -c_d J / 4 to b_i. No hopping into the frame. Frame-frame bonds are constants and are omitted.
  finite pinning: a_i += -h_p eta_i on pinned sites, eta_i = eps (-1)^(m+n).

Inputs and outputs: none (classes and functions only).
Usage: import tjz_lattice as lat; cl = lat.box(12, 6, "anti", r_left=2, r_right=2, t1=1.0, t2=-0.17, t3=0.10,
J=0.14/0.43, cd=1); cl.hops, cl.zz, cl.a, cl.b are the term lists.

Authors: see the paper.
"""
import numpy as np

SHELLS = (("t1", ((1, 0), (0, 1))), ("t2", ((1, 1), (1, -1))), ("t3", ((2, 0), (0, 2))))
NNV = ((1, 0), (-1, 0), (0, 1), (0, -1))


def neel(m, n):
    """+1 (up) on sites with m + n even."""
    return 1 if (m + n) % 2 == 0 else -1


class Cluster:
    def __init__(self, Lx, Ly, ybc="pbc", xbc="obc", t1=1.0, t2=0.0, t3=0.0, J=0.3, cd=1,
                 frame=None, pins=None, hp=0.0, multipath="count", label=""):
        assert ybc in ("pbc", "obc") and xbc in ("pbc", "obc") and multipath in ("count", "single")
        self.Lx, self.Ly, self.ybc, self.xbc = Lx, Ly, ybc, xbc
        self.t = {"t1": t1, "t2": t2, "t3": t3}
        self.J, self.cd, self.hp, self.multipath, self.label = J, cd, hp, multipath, label
        self.N = N = Lx * Ly
        self.coords = [(m, n) for m in range(Lx) for n in range(Ly)]

        pair_mult = {}                                   # (i, j) -> {shell: multiplicity}
        for name, vecs in SHELLS:
            for (m, n) in self.coords:
                i = self.idx(m, n)
                for dx, dy in vecs:
                    j = self.wrap(m + dx, n + dy)
                    if j is None or j == i:
                        continue
                    key = (min(i, j), max(i, j))
                    d = pair_mult.setdefault(key, {})
                    d[name] = d.get(name, 0) + 1
        if multipath == "single":
            for d in pair_mult.values():
                for k in d:
                    d[k] = 1
        self.pair_mult = pair_mult
        self.hops = []                                   # (i, j, amp), i < j
        for key in sorted(pair_mult):
            amp = -sum(self.t[s] * mlt for s, mlt in pair_mult[key].items())
            if amp != 0.0:
                self.hops.append((key[0], key[1], amp))
        self.zz = [(i, j, J * d["t1"]) for (i, j), d in sorted(pair_mult.items()) if d.get("t1", 0)]

        self.a = np.zeros(N)
        self.b = np.zeros(N)
        self.z = np.zeros(N, dtype=int)                  # coordination incl. frame neighbours (identity check)
        for (i, j, Jm) in self.zz:
            self.z[i] += Jm / J if J else 0
            self.z[j] += Jm / J if J else 0
        self.n_frame_bonds = 0
        self.frame = frame
        if frame is not None:
            for (m, n) in self.coords:
                i = self.idx(m, n)
                for dx, dy in NNV:
                    if self.wrap(m + dx, n + dy) is not None:
                        continue
                    s = frame(m + dx, n + dy)
                    if s:
                        self.a[i] += J * 0.5 * s
                        self.b[i] += -cd * J / 4.0
                        self.z[i] += 1
                        self.n_frame_bonds += 1
        self.pins = dict(pins or {})
        for (m, n), eta in self.pins.items():
            self.a[self.idx(m, n)] += -hp * eta

    def idx(self, m, n):
        return m * self.Ly + n

    def wrap(self, m, n):
        if not 0 <= m < self.Lx:
            if self.xbc != "pbc":
                return None
            m %= self.Lx
        if not 0 <= n < self.Ly:
            if self.ybc != "pbc":
                return None
            n %= self.Ly
        return self.idx(m, n)

    def classical_energy(self, conf):
        """energy of a product configuration conf[i] in {0 (hole), +1 (up), -1 (down)}"""
        c = np.asarray(conf, dtype=float)
        s, nn = c / 2.0, (c != 0).astype(float)
        E = sum(Jm * (s[i] * s[j] - self.cd * nn[i] * nn[j] / 4.0) for (i, j, Jm) in self.zz)
        return E + float(self.a @ s + self.b @ nn)

    def n_bonds(self):
        """nearest-neighbour bonds seen by interior sites: interior-interior (with multiplicity) + interior-frame"""
        return sum(Jm for (_, _, Jm) in self.zz) / self.J + self.n_frame_bonds

    def meta(self):
        mp = sorted({tuple(sorted(d.items())) for d in self.pair_mult.values()})
        return dict(label=self.label, Lx=self.Lx, Ly=self.Ly, ybc=self.ybc, xbc=self.xbc, J=self.J, cd=self.cd,
                    t1=self.t["t1"], t2=self.t["t2"], t3=self.t["t3"], hp=self.hp, multipath=self.multipath,
                    n_hops=len(self.hops), n_zz=len(self.zz), n_frame_bonds=self.n_frame_bonds,
                    shell_multiplicities=[list(x) for x in mp])


class Relabeled:
    """same Hamiltonian with site labels permuted (new label = perm[old]); for Jordan-Wigner order checks"""
    def __init__(self, cl, perm):
        perm = np.asarray(perm)
        self.N, self.cd, self.J = cl.N, cl.cd, cl.J
        self.hops = [(min(perm[i], perm[j]), max(perm[i], perm[j]), amp) for (i, j, amp) in cl.hops]
        self.zz = [(min(perm[i], perm[j]), max(perm[i], perm[j]), Jm) for (i, j, Jm) in cl.zz]
        self.a = np.zeros(cl.N); self.a[perm] = cl.a
        self.b = np.zeros(cl.N); self.b[perm] = cl.b


# ------------------------------------------------------------------ geometries
def cylinder(Lx, Ly, sector, frame=True, hp=0.0, **model):
    """periodic y, open x, wall (if any) along y, length L = Ly.
    sector 'in': eps_left = eps_right = +1 (even number of walls); 'anti': eps_right = -1 (odd number).
    frame=True: frozen frame columns at m = -1 and m = Lx, spins eps (-1)^(m+n) / 2 (h_p = infinity).
    frame=False: finite staggered pinning h_p on columns 0 and Lx-1."""
    eL, eR = 1, (1 if sector == "in" else -1)
    if frame:
        def fr(m, n):
            if m == -1:
                return eL * neel(m, n)
            if m == Lx:
                return eR * neel(m, n)
            return 0
        return Cluster(Lx, Ly, ybc="pbc", frame=fr, label=f"cyl{Lx}x{Ly}_{sector}_frame", **model)
    pins = {}
    for n in range(Ly):
        pins[(0, n)] = eL * neel(0, n)
        pins[(Lx - 1, n)] = eR * neel(Lx - 1, n)
    return Cluster(Lx, Ly, ybc="pbc", pins=pins, hp=hp, label=f"cyl{Lx}x{Ly}_{sector}_hp{hp}", **model)


def box(Lx, Ly, sector, r_left=None, r_right=None, **model):
    """open x and y, frozen frame on all four sides (rows n = -1, Ly; columns m = -1, Lx).
    'in': frame = neel everywhere. 'anti': frame below the wall line = neel, above = -neel; the wall line lies
    between rows r and r+1 with r = r_left on the left frame column and r = r_right on the right one.
    The wall then runs along x, length L = Lx; r_right - r_left = net step (0 for even N_h, +-1 for odd)."""
    if sector == "in":
        def fr(m, n):
            return neel(m, n)
        lab = f"box{Lx}x{Ly}_in"
    else:
        rl = (Ly - 1) // 2 if r_left is None else r_left
        rr = rl if r_right is None else r_right

        def fr(m, n):
            if n == -1:
                return neel(m, n)
            if n == Ly:
                return -neel(m, n)
            r = rl if m == -1 else rr
            return neel(m, n) if n <= r else -neel(m, n)
        lab = f"box{Lx}x{Ly}_anti_r{rl}_{rr}"
    return Cluster(Lx, Ly, ybc="obc", frame=fr, label=lab, **model)
