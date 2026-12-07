"""DMRG (density-matrix renormalization group, library block2, SZ mode: electron number N_e and 2S^z conserved)
for the t-J model (Heisenberg or Ising exchange) on the clusters of tjz_lattice.py. This driver produced the t-J
data of the paper (task field heis = 1). It has the structure of tjz_dmrg_b2.py (same sweep ladder, early stop,
restart and handling of the linear-algebra library, see the header of that file) with two additions, both
switched by task fields:
  heis = 1: exchange J (S_i.S_j - c_d n_i n_j/4) on nearest-neighbour bonds: the Ising part ZZ as before plus
            (J/2)(S+_i S-_j + S-_i S+_j), written with the site operators c = c+_up, d = c_up, C = c+_dn, D = c_dn as
            S+_i S-_j = c_i D_i C_j d_j ("cDCd", indices [i, i, j, j]); heis = 0 reproduces the t-J_z driver.
  coul = {"kappa": 10, "a_A": 3.78, "images": 20, "x_bg": N_h/N}: E_C = (1/2) sum_{i != j} V_ij (h_i - x)(h_j - x),
            h_i = 1 - n_i the hole number, x the uniform Sr background density, V_ij = (e^2/kappa a) phi_ij,
            phi_ij = sum_m 1/sqrt(dx^2 + (dy + m Ly)^2) over images along the periodic direction (|m| <= images;
            none when y is open). Written in electrons: two-body V_ij n_i n_j (i < j) and one-body
            (x - 1) S_i n_i with S_i = sum_{j != i} V_ij (the constant dropped).
            The tasks of the paper have no field coul: this term is off.
Energies in units of t1 (the task gives t1 = 1 and J in those units).
Observables per stage: hole density and S^z per site, row-averaged hole density and staggered magnetization along x.

Inputs: a task JSON file (or string). Outputs: --out result JSON, block2 files in --scratch, MPS copies in --persist.
Usage: python3 tj_dmrg_b2.py task.json --out result.json --scratch DIR [--persist DIR] [--threads N] [--mem_gb G]
(called by run_tasks_tj.py).

Authors: see the paper.
"""
import os, sys, json, time, argparse, importlib.util

ap = argparse.ArgumentParser()
ap.add_argument("task", help="task JSON file (one task) or JSON string")
ap.add_argument("--out", required=True, help="result JSON path")
ap.add_argument("--scratch", required=True, help="block2 scratch dir (node-local is fastest)")
ap.add_argument("--persist", default=None, help="dir for MPS checkpoints (KET_c<chi>), used for restart")
ap.add_argument("--threads", type=int, default=1)
ap.add_argument("--mem_gb", type=float, default=4.0, help="block2 stack memory")
args = ap.parse_args()
for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[v] = str(args.threads)
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("tjz_lattice", os.path.join(HERE, "tjz_lattice.py"))
lat = importlib.util.module_from_spec(spec); spec.loader.exec_module(lat)

_dl = sys.getdlopenflags()
sys.setdlopenflags(_dl | os.RTLD_GLOBAL)          # MKL symbols of block2.so's bundled core must be global (see header)
import block2                                       # pyblock2 imports it lazily; load it here under the global flags
sys.setdlopenflags(_dl)
from pyblock2.driver.core import DMRGDriver, SymmetryTypes, MPOAlgorithmTypes

T = json.load(open(args.task)) if os.path.isfile(args.task) else json.loads(args.task)
T0 = time.time()


def log(msg):
    print(f"[{T['label']}] {time.time() - T0:8.1f}s  {msg}", flush=True)


def build_cluster(T):
    model = dict(t1=T["t1"], t2=T["t2"], t3=T["t3"], J=T["J"], cd=T["cd"], multipath=T.get("multipath", "count"))
    if T["geom"] == "cyl":
        return lat.cylinder(T["Lx"], T["Ly"], T["sector"], frame=T.get("frame", True), hp=T.get("hp", 0.0), **model)
    if T["geom"] == "box":
        return lat.box(T["Lx"], T["Ly"], T["sector"], r_left=T.get("r_left"), r_right=T.get("r_right"), **model)
    if T["geom"] == "custom":                      # validation clusters: explicit Cluster kwargs
        kw = dict(T["cluster_kwargs"]); kw.update(model)
        pins = kw.pop("pins_list", None)
        if pins:
            kw["pins"] = {(m, n): e for (m, n, e) in pins}
        return lat.Cluster(**kw)
    raise ValueError(T["geom"])


cl = build_cluster(T)
N, Nh, tsz = cl.N, T["Nh"], T["two_sz"]


def coulomb_terms(cl, c, Nh):
    """(pairs [(i, j, V_ij)], onebody[N]) of E_C = (1/2) sum_{i != j} V_ij (h_i - x)(h_j - x) written in electrons."""
    if not c:
        return None
    e2a = 14.3996 / c.get("a_A", 3.78) / c["kappa"] / c.get("t1_eV", 0.43)     # e^2/(kappa a) in units of t1
    M = int(c.get("images", 20)) if cl.ybc == "pbc" else 0
    x = c.get("x_bg", Nh / cl.N)
    V = np.zeros((cl.N, cl.N))
    for i in range(cl.N):
        mi, ni = cl.coords[i]
        for j in range(i + 1, cl.N):
            mj, nj = cl.coords[j]
            dx, dy = mi - mj, ni - nj
            V[i, j] = V[j, i] = e2a * sum(1.0 / np.sqrt(dx * dx + (dy + m * cl.Ly) ** 2) for m in range(-M, M + 1))
    S = V.sum(axis=1)
    pairs = [(i, j, float(V[i, j])) for i in range(cl.N) for j in range(i + 1, cl.N)]
    return pairs, (x - 1.0) * S


COUL = coulomb_terms(cl, T.get("coul"), Nh)
os.makedirs(args.scratch, exist_ok=True)
driver = DMRGDriver(scratch=args.scratch, symm_type=SymmetryTypes.SZ, n_threads=args.threads,
                    stack_mem=int(args.mem_gb * (1 << 30)), clean_scratch=False)
driver.initialize_system(n_sites=N, n_elec=N - Nh, spin=tsz)
Q = driver.bw.SX
basis = [(Q(0, 0, 0), 1), (Q(1, 1, 0), 1), (Q(1, -1, 0), 1)]          # [0, a, b]
ops = {
    "": np.eye(3),
    "c": np.array([[0, 0, 0], [1, 0, 0], [0, 0, 0]], dtype=float),     # c+_up : |0> -> |a>
    "d": np.array([[0, 1, 0], [0, 0, 0], [0, 0, 0]], dtype=float),     # c_up
    "C": np.array([[0, 0, 0], [0, 0, 0], [1, 0, 0]], dtype=float),     # c+_dn : |0> -> |b>
    "D": np.array([[0, 0, 1], [0, 0, 0], [0, 0, 0]], dtype=float),     # c_dn
    "N": np.diag([0.0, 1.0, 1.0]),
    "Z": np.diag([0.0, 0.5, -0.5]),
}
driver.ghamil = driver.get_custom_hamiltonian([basis] * N, [ops] * N)


def make_mpo(extra_N=None, extra_Z=None):
    b = driver.expr_builder()
    hop_idx, hop_val = [], []
    for (i, j, amp) in cl.hops:
        hop_idx += [[i, j], [j, i]]; hop_val += [amp, amp]
    b.add_terms("cd", hop_val, hop_idx)
    b.add_terms("CD", hop_val, hop_idx)
    b.add_terms("ZZ", [Jm for (_, _, Jm) in cl.zz], [[i, j] for (i, j, _) in cl.zz])
    if cl.cd:
        b.add_terms("NN", [-cl.cd * Jm / 4.0 for (_, _, Jm) in cl.zz], [[i, j] for (i, j, _) in cl.zz])
    if T.get("heis", 0):
        b.add_terms("cDCd", [0.5 * Jm for (_, _, Jm) in cl.zz] * 2,
                    [[i, i, j, j] for (i, j, _) in cl.zz] + [[j, j, i, i] for (i, j, _) in cl.zz])
    if COUL is not None:
        pairs, one = COUL
        b.add_terms("NN", [v for (_, _, v) in pairs], [[i, j] for (i, j, _) in pairs])
    a = cl.a + (0 if extra_Z is None else extra_Z)
    bb = cl.b + (0 if extra_N is None else extra_N) + (0 if COUL is None else COUL[1])
    b.add_terms("Z", list(a), [[i] for i in range(N)])
    b.add_terms("N", list(bb), [[i] for i in range(N)])
    return driver.get_mpo(b.finalize(adjust_order=True, fermionic_ops="cdCD"),
                          algo_type=MPOAlgorithmTypes.FastBipartite, iprint=1)


def profiles(mps):
    """hole density and S^z per site from the diagonal of the spin-resolved 1-RDMs"""
    dms = driver.get_npdm(mps, pdm_type=1, npdm_expr=["cd", "CD"], fermionic_ops="cdCD", iprint=0)
    nu, nd = np.real(np.diag(dms[0])), np.real(np.diag(dms[1]))
    return (1.0 - nu - nd).tolist(), (0.5 * (nu - nd)).tolist()


def hh_mpo():
    """O = sum over nearest-neighbour bonds between dynamical sites of h_i h_j (with bond multiplicity),
    h = 1 - n:  h_i h_j = 1 - n_i - n_j + n_i n_j"""
    b = driver.expr_builder()
    mult = [Jm / cl.J for (_, _, Jm) in cl.zz]
    b.add_terms("NN", mult, [[i, j] for (i, j, _) in cl.zz])
    cn = np.zeros(N)
    for (i, j, _), m in zip(cl.zz, mult):
        cn[i] -= m; cn[j] -= m
    b.add_terms("N", list(cn), [[i] for i in range(N)])
    b.add_const(float(sum(mult)))
    return driver.get_mpo(b.finalize(adjust_order=True, fermionic_ops="cdCD"),
                          algo_type=MPOAlgorithmTypes.FastBipartite, iprint=0)


def maxrss_gb():
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / (1 << 30) if sys.platform == "darwin" else r / (1 << 20)     # bytes on macOS, kB on Linux


def save(res):
    tmp = args.out + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(res, fh)
    os.replace(tmp, args.out)


def mps_files(d, tag):
    import glob
    return [p for p in glob.glob(os.path.join(d, "*"))
            if f".MPS.{tag}." in os.path.basename(p) or f".MPS.INFO.{tag}." in os.path.basename(p)
            or os.path.basename(p) == f"{tag}-mps_info.bin"]


def persist_mps(tag):
    """copy the block2 files of MPS `tag` from scratch to the persistent dir (atomic per file)"""
    import shutil
    if not args.persist:
        return
    os.makedirs(args.persist, exist_ok=True)
    for p in mps_files(args.scratch, tag):
        dst = os.path.join(args.persist, os.path.basename(p))
        shutil.copyfile(p, dst + ".tmp")
        os.replace(dst + ".tmp", dst)


def restore_mps(tag):
    import shutil
    if not args.persist:
        return
    for p in mps_files(args.persist, tag):
        shutil.copyfile(p, os.path.join(args.scratch, os.path.basename(p)))


mpo = make_mpo()
log(f"N={N} Nh={Nh} 2Sz={tsz} hops={len(cl.hops)} zz={len(cl.zz)} (MPO summary line above)")


def mkl_libs():
    """MKL shared libraries mapped into this process (Linux /proc/self/maps); [] elsewhere"""
    try:
        with open("/proc/self/maps") as fh:
            return sorted({ln.split()[-1].rsplit("/", 1)[-1] for ln in fh if "libmkl" in ln})
    except OSError:
        return []


res = json.load(open(args.out)) if os.path.isfile(args.out) else dict(task=T, meta=cl.meta(), stages=[])
res["mkl_libs_after_mpo"] = mkl_libs()
res["ld_preload"] = os.environ.get("LD_PRELOAD", "")
log(f"MKL libraries mapped: {res['mkl_libs_after_mpo']}  LD_PRELOAD={res['ld_preload']!r}")
done = {s["chi"] for s in res["stages"]}
if res.get("done"):
    log("task already done")
    sys.exit(0)
chis = T["chis"]
if done:
    last = max(done)
    restore_mps(f"KET_c{last}")
    mps = driver.load_mps(f"KET_c{last}")
    mps = driver.copy_mps(mps, "KET")
    log(f"restart from stage chi={last}")
else:
    driver.bw.b.Random.rand_seed(int(T.get("seed", 1)))
    init = T.get("init", "random")
    mps = driver.get_random_mps(tag="KET", bond_dim=min(chis[0], 100), nroots=1)
    if init == "bias":                             # few sweeps with temporary onsite fields, then remove them
        bz = np.array(T["bias_Z"]) if "bias_Z" in T else None
        bn = np.array(T["bias_N"]) if "bias_N" in T else None
        mpo_b = make_mpo(extra_N=bn, extra_Z=bz)
        Eb = driver.dmrg(mpo_b, mps, n_sweeps=T.get("bias_sweeps", 6), bond_dims=[min(chis[0], 200)] * 10,
                         noises=[1e-4] * 3 + [1e-5] * 3 + [0], thrds=[1e-6] * 10, iprint=0)
        log(f"bias stage done, E_bias={Eb:.8f}")

tol = T.get("tol", 1e-8)
for chi in chis:
    if chi in done:
        continue
    t_stage = time.time()
    first = chi == min(chis)
    nsw = T.get("max_sweeps_first", T.get("max_sweeps_per_stage", 12)) if first else T.get("max_sweeps_per_stage", 12)
    nz = T.get("noise_sweeps", 4) + (2 if first and "noise_first" in T else 0)
    nb = T.get("noise_first", T.get("noise", 1e-5)) if first else T.get("noise", 1e-5)
    noises = [nb] * (nz // 2) + [nb / 10] * (nz - nz // 2) + [0.0] * max(0, nsw - nz)
    E = driver.dmrg(mpo, mps, n_sweeps=nsw, bond_dims=[chi] * nsw, noises=noises,
                    thrds=[T.get("dav_tol", 1e-9)] * nsw, tol=tol, iprint=T.get("iprint", 0))
    bds, dws, Es = driver.get_dmrg_results()
    ent = driver.get_bipartite_entanglement()
    res["mkl_libs_after_dmrg"] = mkl_libs()
    st = dict(chi=chi, E=float(E), dw_last=float(dws[-1]), sweeps=len(Es),
              E_sweeps=[float(np.atleast_1d(x)[0]) for x in Es], dw_sweeps=[float(x) for x in dws],
              S_bond=[float(x) for x in ent], t_stage=time.time() - t_stage,
              mps_maxbond=int(mps.info.get_max_bond_dimension()), threads=args.threads,
              core_hours=(time.time() - t_stage) * args.threads / 3600.0, maxrss_gb=maxrss_gb())
    if True:                                       # profiles every stage (early stop may end the ladder anywhere)
        h, sz = profiles(mps)
        hh = float(np.real(driver.expectation(mps, hh_mpo(), mps)))
        zdyn = np.zeros(N)
        for (i, j, Jm) in cl.zz:
            zdyn[i] += Jm / cl.J; zdyn[j] += Jm / cl.J
        H2 = np.array(h).reshape(cl.Lx, cl.Ly); Z2 = np.array(sz).reshape(cl.Lx, cl.Ly)
        sg = np.array([[(-1) ** (m + n) for n in range(cl.Ly)] for m in range(cl.Lx)])
        st.update(holes_x=H2.mean(axis=1).tolist(), stag_x=(sg * Z2).mean(axis=1).tolist())
        st.update(holes=h, sz=sz, N_holes_sum=float(np.sum(h)), hh=hh,
                  zh_dynamical=float(zdyn @ np.array(h)), zh_with_frame=float(cl.z @ np.array(h)))
    driver.copy_mps(mps, f"KET_c{chi}")
    persist_mps(f"KET_c{chi}")
    res["stages"].append(st)
    res["wall_s"] = time.time() - T0
    prev = [x for x in res["stages"] if x["chi"] < chi]
    if len(res["stages"]) >= T.get("min_stages_stop", 3) and prev and st["dw_last"] < T.get("dw_stop", 0.0) and \
            abs(st["E"] - max(prev, key=lambda x: x["chi"])["E"]) < T.get("dE_stop", 0.0):
        res["stopped_early"] = dict(chi=chi, dw=st["dw_last"], dE=st["E"] - max(prev, key=lambda x: x["chi"])["E"])
        res["done"] = True
        res["stop_reason"] = "early_stop"
        save(res)
        log(f"early stop at chi={chi}: {res['stopped_early']}")
        break
    save(res)
    log(f"chi={chi} E={E:.10f} dw={dws[-1]:.2e} sweeps={len(Es)} stage {st['t_stage']:.0f}s Smax={max(ent):.3f}")
res["done"] = True
res.setdefault("stop_reason", "ladder_complete")
save(res)
log("DONE")
