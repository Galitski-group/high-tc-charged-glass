#!/usr/bin/env python3
"""rt_set_v6.py <set folder> <label> <list> <outdir> --ktables a.npz[,b.npz] [--seeds 1-128] [--nproc N] [--resamplings 2000] [--stamp S]

Transport numbers of ONE list of two-level systems of one set of glass samples, with the coupling of every system to
the itinerant holes computed from the tables K(R) written by rt_tmatrix.py (all orders, with the excluded site).

    hbar/tau - hbar/tau_0 = 2 pi N_F (1/N) sum_s g_s^2 x_s / sinh(x_s),  x_s = E_s / T,  k_B = 1,  N_F = 4.5 per eV per Cu
    g_s^2 = sum_ij rho_i rho_j K(r_i - r_j)   (rho_i = transition weights of system s on the sites r_i)
    alpha(T) = d(hbar/tau)/dT (pure number), exact term by term
    unweighted: S(T) = (1/N) sum_s x_s/sinh(x_s); n_0 = (4/pi^2) dS/dT at 1 K; g_1 = [(pi^3/2) N_F n_0]^(-1/2): the one
                coupling a slope of 1 at 1 K needs; counted density = systems with 0.1 K <= E < 10 K per Cu per 9.9 K
    g_rms  = [mean of g_s^2 over the systems with 0.1 K <= E < 10 K]^(1/2);  g_eff(T) = [dS_w/dT / dS/dT]^(1/2) at T
    p      = least-squares slope of ln(hbar/tau - hbar/tau_0) against ln T, 240 temperatures evenly spaced in ln T, 0.1 to 10 K

<list>, stripe glass (lists written by dos_moves.py and dos_hw.py of the folder of the stripe-glass densities; one npz
per set, the newest file of the pattern). These are the lists behind the numbers of this folder:
    smoves         classical one-hole moves of dos_moves_*.npz (list_dE_eV, site A = (4 wall, y), B = (4 wall2, y2)),
                   full weight; N = L^2 per sample. <set folder> may be several folders separated by commas: their
                   lists are pooled into one set (the 128-sample set and its extension to 1024 samples)
    stls:<tw meV>  the two lowest levels of each wall hole of H_w, Eq. (14) of the paper, at hop tw (meV), from
                   tls_list_*.npz: E = E_eV; rows with stored states (E < 100 K): exact weights
                   rho_i = psi_1(i) psi_0(i) on the chain sites (4 wall, y_i); rows above: two-site form
                   (d0/E)^2 [K(0) - K(0, yB - yA)]/2
    stls2:<tw meV> the same rows with the two-site form for every row
Other kinds of <list>. The program also reads the list formats of the loop-glass programs (kinds moves, site, gaps,
gapspsi) and of the programs for moves of several holes (kinds mm1, mlist, mlistall, q2rho, q3rho, smulti, smultiall,
sqmulti). That code is kept unchanged. It is not used for the numbers of this folder. The formats are documented
by the reading functions themselves.
Weight columns: for every potential of the K tables the variants tr_all (transport, all pairs; the one of record),
tr_in (pairs within one pocket), plain_all, plain_in.
Errors: standard deviation over `resamplings` draws of the samples with replacement (fixed random seed).
Output: <outdir>/rt_<label>_<list>_<stamp>.json (numbers) and .npz (curves on the temperature grids, histograms).
        The key status of the json is a fixed string of the program. The keys folder and list_file record the absolute
        input paths on the machine that runs the program.
Cost: one process per sample; stripe lists: one npz of about 0.2 GB read once, then seconds.
Authors: see the paper.
"""
import argparse
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import multiprocessing as mp
import numpy as np

KB, NF, PI, RGAS = 8.617333e-5, 4.5, math.pi, 8.314463e7
VARS = ("tr_all", "tr_in", "plain_all", "plain_in")
TQ = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0])
TG = np.exp(np.linspace(math.log(0.1), math.log(10.0), 240))
TL = np.linspace(0.1, 10.0, 400)
TX = np.exp(np.linspace(math.log(1e-3), math.log(300.0), 111))
TA = np.concatenate([TQ, TG, TL, TX])
NQ, NG, NL, NX = len(TQ), len(TG), len(TL), len(TX)
DEC = np.array([1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0])            # decades of E in K for the low-energy counts
GBINS = np.arange(0.0, 402.0, 2.0)                             # meV, histogram of g_s in the band

ap = argparse.ArgumentParser()
ap.add_argument("folder")
ap.add_argument("label")
ap.add_argument("list")
ap.add_argument("outdir")
ap.add_argument("--ktables", required=True)
ap.add_argument("--seeds", default="1-128")
ap.add_argument("--nproc", type=int, default=0)
ap.add_argument("--resamplings", type=int, default=2000)
ap.add_argument("--stamp", default=None)
ap.add_argument("--info-folder", default=None)
args = ap.parse_args()
INFOF = args.info_folder or args.folder
STAMP = args.stamp or time.strftime("%Y%m%d-%H%M%S")
tag = args.list.replace(":", "_")
OUTJ = os.path.join(args.outdir, "rt_" + args.label + "_" + tag + "_" + STAMP + ".json")
OUTZ = OUTJ[:-5] + ".npz"
if os.path.exists(OUTJ) or os.path.exists(OUTZ):
    sys.exit("output exists; use another stamp")
t0 = time.perf_counter()

# ---- K tables -> W(R) = [K(0) - K(R)]/2 for every potential and variant -----------------------------------------------
WCOLS, WTAB, KTAB = [], [], []
KW = None
for path in args.ktables.split(","):
    z = np.load(path)
    w_ = int(z["window"])
    if KW is None:
        KW = w_
    elif KW != w_:
        sys.exit("K tables with different windows")
    pots = sorted(set(k[2:].rsplit("_", 2)[0] for k in z.files if k.startswith("K_")))
    for pot in pots:
        if any(c[0] == pot for c in WCOLS):
            continue
        for var in VARS:
            K = z["K_" + pot + "_" + var]
            K = 0.5 * (K + K.T)                                 # the two orientations of a displacement
            WCOLS.append((pot, var))
            WTAB.append(0.5 * (K[KW, KW] - K))
            KTAB.append(K)
WTAB = np.array(WTAB)                                           # [ncol, 2W+1, 2W+1], eV^2, index [Ry + W, Rx + W]
KTAB = np.array(KTAB)
NW = len(WCOLS) + 1                                             # column 0 = unweighted
POTS = []
for c in WCOLS:
    if c[0] not in POTS:
        POTS.append(c[0])
kind, _, par = args.list.partition(":")
lo, hi = (int(v) for v in args.seeds.split("-"))


SD = None                                                       # stripe lists, loaded once before the processes start
if kind in ("smoves", "stls", "stls2"):
    import glob
    pat = "dos_moves_*_L*_R*.npz" if kind == "smoves" else "tls_list_*.npz"
    SD = {"file": [], "nsamp": 0}
    acc = {}
    for fold in args.folder.split(","):                         # several folders = one pooled set (sample indices follow each other)
        cand = [c for c in sorted(glob.glob(os.path.join(fold, pat))) if "pool" not in os.path.basename(c)]
        if not cand:
            sys.exit("no file " + pat + " in " + fold)
        Z = np.load(cand[-1])
        Lz, nz = int(Z["L"]), int(Z["nsamp"])
        if "L" in SD and SD["L"] != Lz:
            sys.exit("lists of different lattice sizes")
        SD["L"] = Lz
        SD["file"].append(cand[-1])
        off = SD["nsamp"]
        SD["nsamp"] += nz
        if kind == "smoves":
            part = {"k": Z["list_sample"].astype(int) + off, "E": Z["list_dE_eV"] / KB,
                    "dx": 4 * (Z["list_wall2"].astype(int) - Z["list_wall"].astype(int)),
                    "dy": Z["list_y2"].astype(int) - Z["list_y"].astype(int)}
        else:
            li, lf = Z["li"], Z["lf"]
            tw_all = [float(t) for t in Z["tw_meV"]]
            itw = min(range(len(tw_all)), key=lambda i: abs(tw_all[i] - float(par)))
            if abs(tw_all[itw] - float(par)) > 1e-9:
                sys.exit("hop not in the list: " + par)
            m = li[:, 3] == itw
            li, lf = li[m], lf[m]
            poff = sum(len(v) for v in acc.get("prod_y", []))    # the stored products of the earlier files come first
            part = {"k": li[:, 0].astype(int) + off, "E": lf[:, 0] / KB, "dy2": li[:, 6].astype(int) - li[:, 5].astype(int),
                    "fac2": np.where(lf[:, 0] > 0, (lf[:, 2] / np.maximum(lf[:, 0], 1e-300)) ** 2, 0.0),
                    "pstart": li[:, 9].astype(np.int64) + poff, "plen": li[:, 10].astype(int),
                    "prod_y": Z["prod_y"].astype(int), "prod_val": Z["prod_val"].astype(float)}
        for k_, v_ in part.items():
            acc.setdefault(k_, []).append(v_)
        del Z
    for k_, v_ in acc.items():
        SD[k_] = np.concatenate(v_) if len(v_) > 1 else v_[0]
    SD["file"] = ",".join(SD["file"])
    lo, hi = 0, SD["nsamp"] - 1                                 # sample index, not seed
if kind in ("smulti", "smultiall", "sqmulti"):
    import glob
    pp = par.split(":")
    nm = int(pp[0])
    SD = {"file": [], "nsamp": 0, "seeds": []}
    acc = {}
    for fold in args.folder.split(","):                         # several folders = one pooled set
        cand = sorted(glob.glob(os.path.join(fold, "multi3", "tls_multi_list_*.npz")))
        if not cand:
            cand = sorted(glob.glob(os.path.join(fold, "multi", "tls_multi_list_*.npz")) + glob.glob(os.path.join(fold, "tls_multi_list_*.npz")))
        if not cand:
            sys.exit("no file tls_multi_list_*.npz in " + fold)
        Z = np.load(cand[-1], allow_pickle=False)
        seeds_m = [int(v) for v in Z["seeds"]]
        pos_m = {v: i_ for i_, v in enumerate(seeds_m)}
        Lm = int(Z["L"]) if "L" in Z.files else int(round(math.sqrt(float(Z["ncu"]) / len(seeds_m))))
        if "L" in SD and SD["L"] != Lm:
            sys.exit("lists of different lattice sizes")
        SD["L"] = Lm
        SD["file"].append(cand[-1])
        off = SD["nsamp"]
        SD["nsamp"] += len(seeds_m)
        SD["seeds"] += seeds_m
        if kind in ("smulti", "smultiall"):
            m = Z["c_n"].astype(int) == nm
            if kind == "smulti" and "c_local" in Z.files:       # class of record: passes the rule without the wall part
                m = m & (Z["c_local"].astype(int) == 1)
            src, dst = Z["c_src_wy"][m].astype(int)[:, :nm], Z["c_dst_wy"][m].astype(int)[:, :nm]      # (wall, y)
            part = {"k": np.array([pos_m[int(v)] for v in Z["c_seed"][m]], int) + off, "E": np.abs(Z["c_eps_eV"][m]) / KB,
                    "X": np.concatenate([4 * dst[:, :, 0], 4 * src[:, :, 0]], axis=1),
                    "Y": np.concatenate([dst[:, :, 1], src[:, :, 1]], axis=1),
                    "RHO": np.concatenate([np.full((int(m.sum()), nm), 0.5), np.full((int(m.sum()), nm), -0.5)], axis=1)}
        else:
            twm = float(pp[1])
            qflag = Z["q_all_move"] if (nm >= 2 and "q_all_move" in Z.files) else Z["q_class_n"]
            m = (Z["q_n"].astype(int) == nm) & (np.abs(Z["q_tw_meV"] - twm) < 1e-9) & (qflag.astype(int) == 1)
            roff = sum(len(v) for v in acc.get("rho01", []))
            part = {"k": np.array([pos_m[int(v)] for v in Z["q_seed"][m]], int) + off, "E": Z["q_E_eV"][m] / KB,
                    "wall": Z["q_wall"][m].astype(int), "yL": Z["q_yL"][m].astype(int), "M": Z["q_M"][m].astype(int),
                    "ptr": Z["q_rho_ptr"][m].astype(np.int64) + roff, "rho01": Z["rho01"].astype(float)}
        for k_, v_ in part.items():
            acc.setdefault(k_, []).append(v_)
        del Z
    for k_, v_ in acc.items():
        SD[k_] = np.concatenate(v_) if len(v_) > 1 else v_[0]
    SD["file"] = ",".join(SD["file"])
    lo, hi = 0, SD["nsamp"] - 1


def g2_sites(Lsz, X, Y, RHO):
    """g^2 [rows, ncol] = sum_ij rho_i rho_j K(r_i - r_j) for padded site lists X, Y, RHO [rows, nmax]"""
    out = np.zeros((len(X), len(WCOLS)))
    for c0 in range(0, len(X), 1000):
        sl = slice(c0, c0 + 1000)
        DX = X[sl, :, None] - X[sl, None, :]
        DY = Y[sl, :, None] - Y[sl, None, :]
        DX = (DX + Lsz // 2) % Lsz - Lsz // 2
        DY = (DY + Lsz // 2) % Lsz - Lsz // 2
        Kc = KTAB[:, np.clip(DY, -KW, KW) + KW, np.clip(DX, -KW, KW) + KW]     # [ncol, rows, nmax, nmax]
        out[sl] = np.einsum("cnij,ni,nj->nc", Kc, RHO[sl], RHO[sl])
    return out


def g2_chain(Lsz, pstart, plen, ys, vals):
    """systems on one wall (x fixed): products stored in ys, vals at pstart .. pstart + plen - 1"""
    out = np.zeros((len(pstart), len(WCOLS)))
    order = np.argsort(plen, kind="stable")
    for c0 in range(0, len(order), 2000):
        rows = order[c0:c0 + 2000]
        nmax = int(plen[rows].max())
        Y = np.zeros((len(rows), nmax), int)
        RHO = np.zeros((len(rows), nmax))
        for a_, r in enumerate(rows):
            n_ = plen[r]
            Y[a_, :n_] = ys[pstart[r]:pstart[r] + n_]
            RHO[a_, :n_] = vals[pstart[r]:pstart[r] + n_]
        out[rows] = g2_sites(Lsz, np.zeros_like(Y), Y, RHO)
    return out


def read_info(path):
    kv = {}
    with open(path) as fh:
        for line in fh:
            q = line.split()
            if len(q) >= 2:
                kv[q[0]] = q[1]
    return kv


def decode(kc):
    dx = np.rint(kc / 100.0)
    return dx.astype(int), (kc - 100 * dx).astype(int)


def load_sample(seed):
    """returns nc, L, E (K), dx, dy (int), fac (factor on g^2), exact g^2 or None; or None"""
    if SD is not None:
        m = SD["k"] == seed
        Lsz = SD["L"]
        e = SD["E"][m]
        if kind == "smoves":
            return float(Lsz * Lsz), Lsz, e, SD["dx"][m], SD["dy"][m], np.ones(len(e)), None
        if kind in ("smulti", "smultiall"):
            ex = g2_sites(Lsz, SD["X"][m], SD["Y"][m], SD["RHO"][m])
            d0x = SD["X"][m][:, 0] - SD["X"][m][:, nm]          # displacement of the first hole (for the distance counts)
            d0y = SD["Y"][m][:, 0] - SD["Y"][m][:, nm]
            return float(Lsz * Lsz), Lsz, e, d0x, d0y, np.ones(len(e)), ex
        if kind == "sqmulti":
            Mq, ptr, yL = SD["M"][m], SD["ptr"][m], SD["yL"][m]
            nmax = int(Mq.max()) if len(Mq) else 1
            Y = np.zeros((len(e), nmax), int)
            RHO = np.zeros((len(e), nmax))
            for a_ in range(len(e)):
                Y[a_, :Mq[a_]] = (yL[a_] + 1 + np.arange(Mq[a_])) % Lsz
                RHO[a_, :Mq[a_]] = SD["rho01"][ptr[a_]:ptr[a_] + Mq[a_]]
            ex = g2_sites(Lsz, np.zeros_like(Y), Y, RHO)
            return float(Lsz * Lsz), Lsz, e, np.zeros(len(e), int), np.ones(len(e), int), np.ones(len(e)), ex
        dy2, fac2 = SD["dy2"][m], SD["fac2"][m]
        ex = None
        if kind == "stls":
            ps, pl = SD["pstart"][m], SD["plen"][m]
            ex = np.full((len(e), len(WCOLS)), np.nan)
            has = pl > 0
            if has.any():
                ex[has] = g2_chain(Lsz, ps[has], pl[has], SD["prod_y"], SD["prod_val"])
        return float(Lsz * Lsz), Lsz, e, np.zeros(len(e), int), dy2, fac2, ex
    if kind in ("mm1", "mlist", "mlistall", "q2rho", "q3rho"):
        import glob
        suf = {"mm1": ".m1", "mlist": ".mlist", "mlistall": ".mlist", "q2rho": ".q2rho", "q3rho": ".q3rho"}[kind]
        fl = sorted(glob.glob(os.path.join(args.folder, "s%04d.mm" % seed + suf)) + glob.glob(os.path.join(args.folder, "s%04d.p*.mm" % seed + suf)))
        il = sorted(glob.glob(os.path.join(args.folder, "s%04d.mm.minfo" % seed)) + glob.glob(os.path.join(args.folder, "s%04d.p*.mm.minfo" % seed)))
        if not fl or not il:
            return None
        kv = read_info(il[0])
        L = int(kv["L"])
        if "nparts" in kv and int(kv["nparts"]) != len(fl):
            return None                                         # a sample with missing parts is left out
        nc = float(L * L)                                       # every hole and every group within the ranges is treated
        if kind == "mm1":
            a = np.concatenate([np.loadtxt(f_, usecols=(3, 4, 5), ndmin=2) for f_ in fl])
            a = a[np.abs(a[:, 2]) > 1e-10]
            return nc, L, np.abs(a[:, 2]) / KB, a[:, 0].astype(int), a[:, 1].astype(int), np.ones(len(a)), None
        E_, X_, Y_, R_ = [], [], [], []
        nmax = 1
        nq_ = 3 if kind == "q3rho" else 2                       # hole indices in front of a quantum line
        mlo_, mhi_ = (2.3, 3.3) if kind == "q3rho" else (1.3, 2.3)
        lines_ = []
        for f_ in fl:
            with open(f_) as fh:
                lines_ += fh.readlines()
        if True:
            for line in lines_:
                if not line.strip() or line[0] == "#":
                    continue
                if kind in ("mlist", "mlistall"):
                    seg = line.split("|")
                    h = seg[0].split()
                    nh_ = int(h[0])
                    if nh_ != int(par) or (kind == "mlist" and int(h[2]) != 1):
                        continue
                    v = [int(t) for t in seg[1].split()]
                    xs_ = [v[5 * k_ + 3] for k_ in range(nh_)] + [v[5 * k_ + 1] for k_ in range(nh_)]
                    ys_ = [v[5 * k_ + 4] for k_ in range(nh_)] + [v[5 * k_ + 2] for k_ in range(nh_)]
                    rh_ = [0.5] * nh_ + [-0.5] * nh_
                    e_ = abs(float(h[1]))
                else:
                    h = line.split()[nq_ - 2:]                 # columns from here: i j tw Ep m nent x:y:rho01 ...
                    if abs(float(h[2]) - float(par)) > 1e-9 or not (mlo_ <= float(h[4]) < mhi_):
                        continue
                    ent = [t.split(":") for t in h[6:6 + int(h[5])]]
                    xs_ = [int(t[0]) for t in ent]
                    ys_ = [int(t[1]) for t in ent]
                    rh_ = [float(t[2]) for t in ent]
                    e_ = float(h[3])
                if e_ <= 1e-10:
                    continue
                E_.append(e_); X_.append(xs_); Y_.append(ys_); R_.append(rh_)
                nmax = max(nmax, len(xs_))
        n_ = len(E_)
        X = np.zeros((n_, nmax), int); Y = np.zeros((n_, nmax), int); RHO = np.zeros((n_, nmax))
        for a_ in range(n_):
            m_ = len(X_[a_])
            X[a_, :m_] = X_[a_]; Y[a_, :m_] = Y_[a_]; RHO[a_, :m_] = R_[a_]
        ex = g2_sites(L, X, Y, RHO) if n_ else np.zeros((0, len(WCOLS)))
        if kind in ("q2rho", "q3rho") or n_ == 0:
            d0x, d0y = np.zeros(n_, int), np.ones(n_, int)
        else:
            nh_ = int(par)
            d0x, d0y = X[:, 0] - X[:, nh_], Y[:, 0] - Y[:, nh_]
        return nc, L, np.array(E_) / KB, d0x, d0y, np.ones(n_), ex
    if kind == "moves":
        pre = os.path.join(args.folder, "s%04d.%s" % (seed, par))
        f, fi = pre + ".moves", pre + ".info"
        if not (os.path.exists(f) and os.path.exists(fi)):
            return None
        kv = read_info(fi)
        L = int(kv["L"])
        nc = L * L * float(kv["holes_used"]) / float(kv["holes"])
        a = np.loadtxt(f, usecols=(3, 4, 5), ndmin=2)
        a = a[a[:, 2] > 1e-10]
        return nc, L, a[:, 2] / KB, a[:, 0].astype(int), a[:, 1].astype(int), np.ones(len(a)), None
    pre = os.path.join(args.folder, "s%04d.mv" % seed)
    fi = os.path.join(INFOF, "s%04d.mv.info" % seed)
    if not os.path.exists(fi):
        return None
    kv = read_info(fi)
    L = int(kv["L"])
    tw = float(par)
    if kind == "site":
        f = pre + ".site"
        if not os.path.exists(f):
            return None
        a = np.loadtxt(f, usecols=(0, 1, 4, 7, 10, 11), ndmin=2)   # ih tw Ep Delta kL kR
        good = np.ones(len(a), bool)
        nc = L * L * len(np.unique(a[:, 0])) / float(kv["holes"])
    else:
        import glob
        parts = glob.glob(os.path.join(args.folder, "s%04d.mvqp*of*.gaps" % seed)) + glob.glob(os.path.join(args.folder, "s%04d.mvqp*of*.done" % seed))
        if parts:                                               # a sample divided in parts: all markers must exist
            npart = int(os.path.basename(parts[0]).split("of")[1].split(".")[0])
            if len(glob.glob(os.path.join(args.folder, "s%04d.mvqp*of%d.done" % (seed, npart)))) != npart:
                return None
        fl = [f_ for f_ in sorted(glob.glob(os.path.join(args.folder, "s%04d.mv.gaps" % seed)) + glob.glob(os.path.join(args.folder, "s%04d.mvq*.gaps" % seed)))
              if os.path.getsize(f_) > 0]
        if not fl:
            return None
        a = np.concatenate([np.loadtxt(f_, usecols=(0, 1, 4, 7, 11, 12, 15), ndmin=2) for f_ in fl])   # ih t Ep Delta kL kR iters
        at = np.abs(a[:, 1] - tw) < 1e-9
        if not at.any():
            return None
        good = a[:, 6] >= 0
        nc = L * L * len(np.unique(a[at & good, 0])) / float(kv["holes"])   # holes with a converged line at this hop (the denominator of the loop density program)
    m = (np.abs(a[:, 1] - tw) < 1e-9) & (a[:, 2] > 0) & good
    a = a[m]
    kL, kR = a[:, 4], a[:, 5]
    has = (kL > -9000) & (kR > -9000)
    xl, yl = decode(np.where(has, kL, 0.0))
    xr, yr = decode(np.where(has, kR, 0.0))
    dx, dy = xr - xl, yr - yl
    two = has & ((dx != 0) | (dy != 0))
    if kind in ("gaps", "gapspsi"):                             # class two_sites only
        a, dx, dy, two = a[two], dx[two], dy[two], two[two]
    fac = np.where(two, (a[:, 3] / a[:, 2]) ** 2, 0.0)
    ex = None
    if kind == "gapspsi":
        import glob
        pl = [f_ for f_ in sorted(glob.glob(os.path.join(args.folder, "s%04d.mv.psi" % seed)) + glob.glob(os.path.join(args.folder, "s%04d.mvq*.psi" % seed)))
              if os.path.getsize(f_) > 0]
        ex = np.full((len(a), len(WCOLS)), np.nan)
        if pl:
            ps = np.concatenate([np.loadtxt(f_, usecols=(0, 1, 2, 3, 6), ndmin=2) for f_ in pl])    # ih t dx dy P01
            ps = ps[np.abs(ps[:, 1] - tw) < 1e-9]
            if len(ps):
                order = np.argsort(ps[:, 0], kind="stable")
                ps = ps[order]
                ihs, start, cnt = np.unique(ps[:, 0].astype(int), return_index=True, return_counts=True)
                pos = {int(h_): (int(s_), int(c_)) for h_, s_, c_ in zip(ihs, start, cnt)}
                rows = [r_ for r_ in range(len(a)) if int(a[r_, 0]) in pos]
                if rows:
                    nmax = max(pos[int(a[r_, 0])][1] for r_ in rows)
                    X = np.zeros((len(rows), nmax), int); Y = np.zeros((len(rows), nmax), int); RHO = np.zeros((len(rows), nmax))
                    for a_, r_ in enumerate(rows):
                        s_, c_ = pos[int(a[r_, 0])]
                        X[a_, :c_] = ps[s_:s_ + c_, 2]; Y[a_, :c_] = ps[s_:s_ + c_, 3]; RHO[a_, :c_] = ps[s_:s_ + c_, 4]
                    ex[rows] = g2_sites(L, X, Y, RHO)
    return nc, L, a[:, 2] / KB, dx, dy, fac, ex


def work(seed):
    r = load_sample(seed)
    if r is None:
        return None
    nc, L, e, dx, dy, fac, ex = r
    dx = (dx + L // 2) % L - L // 2
    dy = (dy + L // 2) % L - L // 2
    ix = np.clip(dx, -KW, KW) + KW
    iy = np.clip(dy, -KW, KW) + KW
    n = len(e)
    Wg = np.ones((n, NW))
    Wg[:, 1:] = (WTAB[:, iy, ix] * fac[None, :]).T              # eV^2
    nexact = 0
    if ex is not None:                                          # exact weights where the states are stored
        hasx = np.isfinite(ex[:, 0])
        Wg[hasx, 1:] = np.maximum(ex[hasx], 0.0)
        nexact = int((hasx & (e >= 0.1) & (e < 10.0)).sum())
    S = np.zeros((len(TA), NW))
    DS = np.zeros((len(TA), NW))
    CT = np.zeros(len(TA))
    for c0 in range(0, n, 8192):
        sl = slice(c0, c0 + 8192)
        x = np.minimum(e[None, sl] / TA[:, None], 700.0)
        sh = np.sinh(x)
        S += (x / sh) @ Wg[sl]
        DS += ((x * (x / np.tanh(x) - 1.0) / sh) / TA[:, None]) @ Wg[sl]
        CT += ((0.5 * x / np.cosh(0.5 * x)) ** 2).sum(axis=1) / TA
    band = (e >= 0.1) & (e < 10.0)
    cnt = np.array([band.sum(), (e < 10.0).sum(), (e < 0.1).sum(), ((e >= 1.0) & (e < 10.0)).sum(), n], float)
    win = np.array([((e >= 1.4 * t) & (e < 5.8 * t)).sum() for t in TQ], float)
    g2band = Wg[band].sum(axis=0)
    dec = np.zeros((len(DEC) - 1, NW))
    for b in range(len(DEC) - 1):
        m = (e >= DEC[b]) & (e < DEC[b + 1])
        dec[b] = Wg[m].sum(axis=0)
    hist = np.zeros((len(POTS), len(GBINS) - 1))
    for ip, pot in enumerate(POTS):
        j = 1 + WCOLS.index((pot, "tr_all"))
        hist[ip] = np.histogram(1e3 * np.sqrt(np.maximum(Wg[band, j], 0.0)), bins=GBINS)[0]
    rr = np.hypot(dx[band], dy[band])
    wt = fac[band] > 0
    dist = np.array([(wt & (rr < 1.2)).sum(), (wt & (rr > 1.2) & (rr < 1.6)).sum(), (wt & (rr >= 1.6) & (rr < 2.2)).sum(), (wt & (rr >= 2.2)).sum(), (~wt).sum()], float)
    facs = np.array([fac[band].sum(), (fac[band] ** 0.5).sum(), float(nexact)])
    return seed, nc, L, S, DS, CT, cnt, win, g2band, dec, hist, dist, facs


if __name__ == "__main__":
    nproc = args.nproc or len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (args.nproc or os.cpu_count())
    seeds = list(range(lo, hi + 1))
    with mp.get_context("fork").Pool(min(nproc, len(seeds))) as pool:
        out = [r for r in pool.imap(work, seeds) if r is not None]
    if not out:
        sys.exit("no sample found")
    ns = len(out)
    L = out[0][2]
    NC = np.array([r[1] for r in out])
    S = np.array([r[3] for r in out])
    DS = np.array([r[4] for r in out])
    CT = np.array([r[5] for r in out])
    CNT = np.array([r[6] for r in out])
    WIN = np.array([r[7] for r in out])
    G2B = np.array([r[8] for r in out])
    DECS = np.array([r[9] for r in out])
    HIST = np.array([r[10] for r in out]).sum(axis=0)
    DIST = np.array([r[11] for r in out]).sum(axis=0)
    FACS = np.array([r[12] for r in out]).sum(axis=0)
    nT = len(TA)
    lt = np.log(TG)
    ltc = lt - lt.mean()

    def power(y):                                               # y [draws, NG]
        ly = np.log(np.maximum(y, 1e-300))
        return ((ly - ly.mean(axis=1, keepdims=True)) * ltc).sum(axis=1) / (ltc ** 2).sum()

    def quantities(w):
        """w [draws, ns] -> dict of arrays [draws] or [draws, ...]"""
        N = w @ NC
        Sw = (w @ S.reshape(ns, -1)).reshape(-1, nT, NW) / N[:, None, None]
        dSw = (w @ DS.reshape(ns, -1)).reshape(-1, nT, NW) / N[:, None, None]   # per kelvin
        CTw = RGAS * (w @ CT) / N[:, None]
        cw = w @ CNT
        gb = w @ G2B
        q = {}
        q["counted_density_0.1_to_10_K"] = cw[:, 0] / (N * 9.9 * KB)
        q["n0"] = (4 / PI ** 2) * dSw[:, 6, 0] / KB
        q["n0_at_TQ"] = (4 / PI ** 2) * dSw[:, :NQ, 0] / KB
        q["g1_meV"] = 1e3 / np.sqrt((PI ** 3 / 2) * NF * q["n0"])
        q["p_unweighted"] = power(Sw[:, NQ:NQ + NG, 0])
        q["C_over_T_erg_per_mol_K2_at_TQ"] = CTw[:, :NQ]
        q["slope_relative_to_1K_at_TQ_unweighted"] = dSw[:, :NQ, 0] / dSw[:, 6:7, 0]
        q["rate_K_for_slope_1_at_TQ"] = Sw[:, :NQ, 0] / dSw[:, 6:7, 0]
        for j, (pot, var) in enumerate(WCOLS, start=1):
            k = pot + "_" + var
            q["alpha_at_TQ_" + k] = 2 * PI * NF * dSw[:, :NQ, j] / KB
            q["rate_K_at_TQ_" + k] = 2 * PI * NF * Sw[:, :NQ, j] / KB
            q["p_" + k] = power(Sw[:, NQ:NQ + NG, j])
            q["g_eff_meV_at_TQ_" + k] = 1e3 * np.sqrt(np.maximum(dSw[:, :NQ, j], 0.0) / dSw[:, :NQ, 0])
            q["g_rms_meV_" + k] = 1e3 * np.sqrt(np.maximum(gb[:, j], 0.0) / np.maximum(cw[:, 0], 1.0))
        return q, Sw, dSw, CTw

    Q, Sw, dSw, CTw = quantities(np.ones((1, ns)))
    rng = np.random.default_rng(20261126)
    Wd = rng.multinomial(ns, np.full(ns, 1.0 / ns), size=args.resamplings).astype(float)
    B = {}
    for c0 in range(0, args.resamplings, 250):
        b, _, _, _ = quantities(Wd[c0:c0 + 250])
        for k, v in b.items():
            B.setdefault(k, []).append(v)
    B = {k: np.concatenate(v) for k, v in B.items()}

    def pack(k):
        v, s = Q[k][0], B[k].std(axis=0)
        if np.ndim(v) == 0:
            return {"value": float(v), "std": float(s)}
        return {"value": [float(t) for t in v], "std": [float(t) for t in s]}

    Ntot = NC.sum()
    dec_cnt = DECS[:, :, 0].sum(axis=0)
    res = {"stamp": STAMP, "status": "not yet confirmed", "label": args.label, "folder": os.path.abspath(args.folder), "list": args.list,
           "ktables": args.ktables, "N_F_per_eV_per_Cu": NF, "samples": ns, "L": int(L), "N_Cu_per_sample_mean": float(NC.mean()),
           "systems_listed": int(CNT[:, 4].sum()), "systems_between_0.1_and_10_K": int(CNT[:, 0].sum()), "systems_below_0.1_K": int(CNT[:, 2].sum()),
           "T_K": TQ.tolist(), "systems_between_1.4T_and_5.8T": [int(v) for v in WIN.sum(axis=0)],
           "decades_K": DEC.tolist(), "systems_per_decade": [int(v) for v in dec_cnt],
           "counted_density_per_decade_per_eV_per_Cu": [float(dec_cnt[b] / (Ntot * (DEC[b + 1] - DEC[b]) * KB)) for b in range(len(DEC) - 1)],
           "band_0.1_to_10_K": {"with_weight": int(DIST[:4].sum()), "without_weight_same_site_or_no_sites": int(DIST[4]),
                                "distance_1": int(DIST[0]), "distance_sqrt2": int(DIST[1]), "distance_2": int(DIST[2]), "farther": int(DIST[3]),
                                "mean_of_(d0/E)^2": float(FACS[0] / max(CNT[:, 0].sum(), 1)), "mean_of_d0/E": float(FACS[1] / max(CNT[:, 0].sum(), 1)),
                                "systems_with_exact_site_weights": int(FACS[2])},
           "list_file": (SD["file"] if SD is not None else None),
           "resamplings": args.resamplings, "random_seed": 20261126, "columns": [p + "_" + v for p, v in WCOLS],
           "quantities": {k: pack(k) for k in Q}}
    for j, (pot, var) in enumerate(WCOLS, start=1):               # weighted density per decade: alpha of a flat density at that level
        res.setdefault("alpha_flat_per_decade", {})[pot + "_" + var] = [
            float((PI ** 3 / 2) * NF * DECS[:, b, j].sum() / (Ntot * (DEC[b + 1] - DEC[b]) * KB)) for b in range(len(DEC) - 1)]
    res["seconds"] = time.perf_counter() - t0
    tmpz = OUTZ[:-4] + ".tmp.npz"
    np.savez_compressed(tmpz, T_all=TA, nq=NQ, ng=NG, nl=NL, nx=NX, columns=np.array(["unweighted"] + [p + "_" + v for p, v in WCOLS]),
                        S=Sw[0], dS_per_K=dSw[0], C_over_T=CTw[0], rate_K=2 * PI * NF * Sw[0] / KB, alpha=2 * PI * NF * dSw[0] / KB,
                        g_hist_bins_meV=GBINS, g_hist=HIST, pots=np.array(POTS),
                        boot_alpha_1K=np.array([B["alpha_at_TQ_" + p + "_" + v][:, 6] for p, v in WCOLS]),
                        boot_n0=B["n0"])
    os.replace(tmpz, OUTZ)
    with open(OUTJ + ".tmp", "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(OUTJ + ".tmp", OUTJ)
    q = res["quantities"]
    print("%s %s: %d samples, N_Cu %.0f; %d systems in 0.1 to 10 K; counted %.3f +- %.3f; n_0 %.3f +- %.3f; g_1 %.1f meV; p %.3f +- %.3f; C/T(1 K) %.3e"
          % (args.label, args.list, ns, NC.mean(), res["systems_between_0.1_and_10_K"], q["counted_density_0.1_to_10_K"]["value"],
             q["counted_density_0.1_to_10_K"]["std"], q["n0"]["value"], q["n0"]["std"], q["g1_meV"]["value"], q["p_unweighted"]["value"],
             q["p_unweighted"]["std"], q["C_over_T_erg_per_mol_K2_at_TQ"]["value"][6]))
    for pot in POTS:
        k = pot + "_tr_all"
        a = q["alpha_at_TQ_" + k]
        print("   %-12s g_rms %7.2f meV, g_eff(1 K) %7.2f meV; alpha at 0.1, 1, 10 K: %.4g +- %.2g, %.4g +- %.2g, %.4g +- %.2g; p %.3f +- %.3f; share within a pocket at 1 K %.3f"
              % (pot, q["g_rms_meV_" + k]["value"], q["g_eff_meV_at_TQ_" + k]["value"][6], a["value"][3], a["std"][3], a["value"][6], a["std"][6],
                 a["value"][9], a["std"][9], q["p_" + k]["value"], q["p_" + k]["std"],
                 q["alpha_at_TQ_" + pot + "_tr_in"]["value"][6] / max(a["value"][6], 1e-300)))
    print("wrote %s [%.0f s]" % (OUTJ, res["seconds"]))
