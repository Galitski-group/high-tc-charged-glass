"""Driver of the one-hole (and two-hole) exact diagonalization in a basis of configurations generated from a
seed by hole hops, on the infinite square lattice. Engine: gcl2.py (same folder).

Model: Eq. (HtJz) of the paper with hoppings t1, t2, t3 and Ising exchange J, density term on (D = 1) or off
(D = 0), J/t1 = 0.14/0.43 at the parameters of the paper. Hopping by lattice displacement vectors (infinite
lattice: every ordered pair of sites once).

modes
  enum    --name MODEL_SECTOR_D<n>       enumerate one parameter-free basis and save it atomically
  tasks   --set prod2 --out F             write the task list (JSON)
  lanczos --tasks F --cores N            run the tasks on fork Pools; one JSON line per finished task (resumable),
                                         atomic snapshots at 10/25/50/75/90/100 percent, "[done/total] wall Xs"
MODEL: NN (t1 only, hop weights 1,1,1) or T123 (t1, t2, t3, weights 1,3,3).
SECTOR: bulk (Neel, all flip-translations, one hole), comp (stepped wall in the hole frame, one hole; its seed's
        static energy is relative to the STEPPED empty wall, i.e. straight wall + J/2: composite = 3J/2 above the
        straight wall, the same static reference as the wall0 seed), wall0 (straight wall, S = 0, one hole),
        pair (Neel, two holes, seed = nearest-neighbour pair, S^z = 0).
Energies returned are eigenvalues of H_K relative to the seed configuration.

The task set of the paper is prod2 (function make_tasks_prod2). Depth subsets D' = 10..16 (NN), 11..14 (T123),
pair 8..14 / 9..12. The largest subsets use nev = 1 and the bound part of the band of the stepped wall
(q <= 0.25), the smaller ones nev = 2 and q <= 0.5. The Lanczos stage is memory-aware (tasks with N >= 1e7 on
32 workers, then the rest on the number of cores given; environment variables LFS_BIG_N and LFS_BIG_WORKERS
change the two numbers). ARPACK matrix-vector products are counted per task.
The other task sets (mini, pilot, nn, t123, prod) are earlier or smaller sets. They are not used for the paper.

Inputs: none for enum and tasks. lanczos reads the task list and the basis files basis_<name>.npz and .json.
Outputs: basis files in the folder $BASIS_DIR (default ../output/bases), the task list, the result files
<out> (snapshot) and <out>.jsonl (one line per task). The .json file written beside each basis records the
name of the machine (key host).
Usage: see ../README.md and run_prod2.sh.

Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_k] = "1"
import sys, json, time, argparse, importlib.util, resource, socket
import numpy as np
from multiprocessing import get_context

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('gcl2', os.path.join(HERE, 'gcl2.py'))
G2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(G2)
code = G2.code

MODELS = {'NN': dict(types=(1,), weights=(1, 1, 1)), 'T123': dict(types=(1, 2, 3), weights=(1, 3, 3))}
SECTORS = {'bulk': ('neel', 'bulk', [(0, 0)]), 'comp': ('wall1', 'ystep', [(1, 0)]),
           'wall0': ('wall0', 'y', [(1, 0)]), 'pair': ('neel', 'bulk', [(0, 0), (1, 0)])}
BASIS_DIR = os.environ.get('BASIS_DIR', os.path.join(HERE, '..', 'output', 'bases'))
PI = np.pi


def rss_gb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 2**30 if sys.platform == 'darwin' else r / 2**20          # macOS: bytes, Linux: kB


def do_enum(name):
    model, sector, Dtag = name.split('_')
    D = int(Dtag[1:])
    ref, frame, holes = SECTORS[sector]
    B = G2.Basis(ref=ref, frame=frame, box=(D + 2, D + 2), Dmax=D, verbose=True,
                 progress_every=5_000_000, **MODELS[model])
    t0 = time.time()
    B.enumerate([code(*h) for h in holes])
    partner = -1
    if sector == 'wall0':
        partner = B.index.get(G2.pack((code(0, 0),), []), -1)
    os.makedirs(BASIS_DIR, exist_ok=True)
    path = os.path.join(BASIS_DIR, f"basis_{name}.npz")
    B.save(path)
    meta = dict(name=name, n_states=B.n_states, n_links=B.n_links, t_enum=B.t_enum, partner=int(partner),
                E_static=B.E_static, host=socket.gethostname(), maxrss_GB=rss_gb())
    with open(path.replace('.npz', '.json') + '.tmp', 'w') as f:
        json.dump(meta, f, indent=1)
    os.replace(path.replace('.npz', '.json') + '.tmp', path.replace('.npz', '.json'))
    print(f"[enum done] {name}: {B.n_states} states, {B.n_links} links, {time.time()-t0:.0f}s, "
          f"maxrss {rss_gb():.1f} GB, saved {path}", flush=True)


def make_tasks(which):
    tasks = []
    def add(basis, t, J, dens, K, nev, D, lab):
        tasks.append(dict(basis=basis, t=list(t), J=J, density=dens, K=list(K), nev=nev, D=D, label=lab))
    qs = [round(0.05 * i, 2) for i in range(11)]
    if which == 'mini':                      # local smoke test of the driver
        for D in (6, 8):
            add("NN_bulk_D8", (1, 0, 0), 0.14 / 0.43, 1, (0, 0), 1, D, f"mini bulk D={D}")
            add("NN_comp_D8", (1, 0, 0), 0.14 / 0.43, 1, (0, PI), 2, D, f"mini comp D={D}")
            add("NN_wall0_D8", (1, 0, 0), 0.14 / 0.43, 1, (0, PI), 2, D, f"mini wall0 D={D}")
            add("NN_pair_D8", (1, 0, 0), 0.14 / 0.43, 1, (0, 0), 1, D, f"mini pair D={D}")
        return tasks
    if which in ('nn', 'pilot'):
        Js = [4.0, 2.0, 1.0, 2 / 3, 0.5, 1 / 3, 0.14 / 0.43, 0.25, 1 / 6, 0.1] if which == 'nn' else [0.14 / 0.43, 0.1]
        Dl = [12, 14, 16] if which == 'nn' else [8, 10, 12]
        Dp = [10, 12, 14] if which == 'nn' else [8, 10]
        Db = 16 if which == 'nn' else 12
        Dpb = 14 if which == 'nn' else 10
        for J in Js:
            for D in Dl:
                for K in [(0, 0), (PI / 2, PI / 2), (PI, 0)]:
                    add(f"NN_bulk_D{Db}", (1, 0, 0), J, 1, K, 1, D, f"NN bulk J={J:.6f} K=({K[0]/PI:.2f},{K[1]/PI:.2f})pi D={D}")
                for q in qs:
                    add(f"NN_comp_D{Db}", (1, 0, 0), J, 1, (0, PI * (1 - q)), 2, D, f"NN comp J={J:.6f} q={q:.2f} D={D}")
                for K in [PI, 0.75 * PI, 0.5 * PI]:
                    add(f"NN_wall0_D{Db}", (1, 0, 0), J, 1, (0, K), 2, D, f"NN wall0 J={J:.6f} K={K/PI:.2f}pi D={D}")
            for D in Dp:
                for dens in (1, 0):
                    for K in [(0, 0), (PI, 0)]:
                        add(f"NN_pair_D{Dpb}", (1, 0, 0), J, dens, K, 1, D,
                            f"NN pair J={J:.6f} dens={dens} K=({K[0]/PI:.2f},{K[1]/PI:.2f})pi D={D}")
    if which in ('t123', 'pilot'):
        pts = [(-0.17, 0.10, 0.14 / 0.43), (-0.17, 0.10, 0.30), (-0.17, 0.08, 0.30), (-0.30, 0.20, 0.40)]
        if which == 'pilot':
            pts = pts[:1]
        Dl = [12, 13, 14] if which == 't123' else [8, 9, 10]
        Db = 14 if which == 't123' else 10
        for (t2, t3, J) in pts:
            tt = (1.0, t2, t3)
            for D in Dl:
                for K in [(0, 0), (PI / 2, PI / 2), (PI, 0), (PI, PI)]:
                    add(f"T123_bulk_D{Db}", tt, J, 1, K, 1, D,
                        f"T123 bulk t2={t2} t3={t3} J={J:.6f} K=({K[0]/PI:.2f},{K[1]/PI:.2f})pi D={D}")
                for q in qs:
                    add(f"T123_comp_D{Db}", tt, J, 1, (0, PI * (1 - q)), 2, D, f"T123 comp t2={t2} t3={t3} J={J:.6f} q={q:.2f} D={D}")
                for K in [PI, 0.75 * PI, 0.5 * PI, 0.25 * PI, 0.0]:
                    add(f"T123_wall0_D{Db}", tt, J, 1, (0, K), 2, D, f"T123 wall0 t2={t2} t3={t3} J={J:.6f} K={K/PI:.2f}pi D={D}")
            if which == 't123':
                for D in (10, 11, 12):
                    for dens in (1, 0):
                        add("T123_pair_D12", tt, J, dens, (0, 0), 1, D,
                            f"T123 pair t2={t2} t3={t3} J={J:.6f} dens={dens} K=(0.00,0.00)pi D={D}")
    return tasks


def make_tasks_prod2():
    tasks = []
    def add(basis, t, J, dens, K, nev, D, lab):
        tasks.append(dict(basis=basis, t=list(t), J=J, density=dens, K=list(K), nev=nev, D=D, label=lab))
    q_all = [round(0.05 * i, 2) for i in range(11)]
    q_bound = [round(0.05 * i, 2) for i in range(6)]
    Js = [4.0, 2.0, 1.0, 2 / 3, 0.5, 0.4, 0.35, 1 / 3, 0.14 / 0.43, 0.25, 1 / 6, 0.1]
    for J in Js:
        Dl = [10, 12, 14] + ([16] if J <= 0.5 else [])
        for D in Dl:
            big = D == 16
            nev2 = 1 if big else 2
            for K in [(0, 0), (PI / 2, PI / 2), (PI, 0)]:
                add("NN_bulk_D16", (1, 0, 0), J, 1, K, 1, D, f"NN bulk J={J:.6f} K=({K[0]/PI:.2f},{K[1]/PI:.2f})pi D={D}")
            for q in (q_bound if big else q_all):
                add("NN_comp_D16", (1, 0, 0), J, 1, (0, PI * (1 - q)), nev2, D, f"NN comp J={J:.6f} q={q:.2f} D={D}")
            for K in [PI, 0.75 * PI, 0.5 * PI]:
                add("NN_wall0_D16", (1, 0, 0), J, 1, (0, K), nev2, D, f"NN wall0 J={J:.6f} K={K/PI:.2f}pi D={D}")
        for D in (8, 10, 12, 14):
            for dens in (1, 0):
                add("NN_pair_D14", (1, 0, 0), J, dens, (0, 0), 1, D, f"NN pair J={J:.6f} dens={dens} K=(0.00,0.00)pi D={D}")
                if D == 12:
                    add("NN_pair_D14", (1, 0, 0), J, dens, (PI, 0), 1, D, f"NN pair J={J:.6f} dens={dens} K=(1.00,0.00)pi D={D}")
    pts = [(-0.17, 0.10, 0.14 / 0.43), (-0.17, 0.10, 0.30), (-0.17, 0.08, 0.30), (-0.30, 0.20, 0.40)]
    for (t2, t3, J) in pts:
        tt = (1.0, t2, t3)
        for D in (11, 12, 13, 14):
            big = D == 14
            nev2 = 1 if big else 2
            for K in [(0, 0), (PI / 2, PI / 2), (PI, 0), (PI, PI)]:
                add("T123_bulk_D14", tt, J, 1, K, 1, D, f"T123 bulk t2={t2} t3={t3} J={J:.6f} K=({K[0]/PI:.2f},{K[1]/PI:.2f})pi D={D}")
            for q in (q_bound if big else q_all):
                add("T123_comp_D14", tt, J, 1, (0, PI * (1 - q)), nev2, D, f"T123 comp t2={t2} t3={t3} J={J:.6f} q={q:.2f} D={D}")
            for K in [PI, 0.75 * PI, 0.5 * PI, 0.25 * PI, 0.0]:
                add("T123_wall0_D14", tt, J, 1, (0, K), nev2, D, f"T123 wall0 t2={t2} t3={t3} J={J:.6f} K={K/PI:.2f}pi D={D}")
        for D in (9, 10, 11, 12):
            for dens in (1, 0):
                add("T123_pair_D12", tt, J, dens, (0, 0), 1, D,
                    f"T123 pair t2={t2} t3={t3} J={J:.6f} dens={dens} K=(0.00,0.00)pi D={D}")
    return tasks


def make_tasks_set(which):
    if which == 'prod2':
        return make_tasks_prod2()
    if which == 'prod':
        return make_tasks('nn') + make_tasks('t123')
    return make_tasks(which)


BASES = {}
PARTNER = {}
CSR = {}
BIG_N = int(os.environ.get('LFS_BIG_N', 10_000_000))     # tasks at or above this size: first, memory-limited phase
BIG_WORKERS = int(os.environ.get('LFS_BIG_WORKERS', 32))  # largest task about 12 GiB (N = 5.6e7, nev 1, ncv 10,
                                                          # complex): 32 x 12 = 387 GiB of 503


def prepare_csr(name):
    """row-sorted link order of a basis (done once in the parent, shared copy-on-write by the workers)"""
    B = BASES[name]
    order = np.lexsort((B.cols, B.rows))
    indptr = np.zeros(B.n_states + 1, dtype=np.int64)
    np.cumsum(np.bincount(B.rows, minlength=B.n_states), out=indptr[1:])
    CSR[name] = dict(indptr=indptr, indices=B.cols[order].astype(np.int32), codes=B.codes[order],
                     shm=B.shm[order], shn=B.shn[order])


def build_full(B, C, t, J, dens, K, chunk=20_000_000):
    """H_K on the full basis, built directly in CSR form (no COO copies)"""
    import scipy.sparse as sp
    tv = np.array([0.0, t[0], t[1], t[2]])
    nnz = len(C['indices'])
    ph_real = all(abs(np.sin(k)) < 1e-14 for k in K)
    data = np.empty(nnz, dtype=np.float64 if ph_real else np.complex128)
    for a in range(0, nnz, chunk):
        b = min(nnz, a + chunk)
        c = C['codes'][a:b]
        amp = np.sign(c) * tv[np.abs(c)]
        ph = K[0] * C['shm'][a:b] + K[1] * C['shn'][a:b]
        data[a:b] = amp * (np.cos(ph) if ph_real else np.exp(1j * ph))
    H = sp.csr_matrix((data, C['indices'], C['indptr']), shape=(B.n_states, B.n_states))
    diag = (J / 4.0) * (B.E4 - (B.nhh - B.nhh_seed) * (1 if dens else 0))
    return H, diag


def run_task(task):
    t0 = time.time()
    B = BASES[task['basis']]
    mask = B.subset(D=task['D'])
    N = int(mask.sum())
    if N == B.n_states and task['basis'] in CSR:
        Hoff, diag = build_full(B, CSR[task['basis']], tuple(task['t']), task['J'], bool(task['density']),
                                tuple(task['K']))
    else:
        Hfull = B.H_K(tuple(task['t']), task['J'], bool(task['density']), tuple(task['K']), mask=mask)
        Hoff, diag = Hfull, np.zeros(N)
    nev = task['nev']
    conv = True; nmv = [0]
    if N <= 1500:
        Hd = Hoff.toarray() + np.diag(diag)
        w, v = np.linalg.eigh(Hd); w = w[:nev]; v = v[:, :nev]
    else:
        from scipy.sparse.linalg import eigsh, LinearOperator
        dt = Hoff.dtype
        nmv = [0]
        def mv(x):
            nmv[0] += 1
            return Hoff @ x + diag * x
        op = LinearOperator((N, N), matvec=mv, dtype=dt)
        rng = np.random.default_rng(12345)
        v0 = rng.standard_normal(N).astype(dt)
        if np.iscomplexobj(np.zeros(1, dtype=dt)):
            v0 = v0 + 1j * rng.standard_normal(N)
        v0[0] += 0.3 * np.sqrt(N)
        from scipy.sparse.linalg import ArpackNoConvergence
        conv = True
        try:
            w, v = eigsh(op, k=nev, which='SA', tol=1e-10, ncv=max(2 * nev + 8, 10), v0=v0, maxiter=4000)
        except ArpackNoConvergence as e:          # keep what converged, flag the task
            conv = False
            w, v = e.eigenvalues, e.eigenvectors
            if len(w) == 0:
                return dict(task, E=[], Z=[], Z_partner=None, N=N, E_static=B.E_static, converged=False,
                            seconds=time.time() - t0, maxrss_GB=rss_gb())
            nev = len(w)
        o = np.argsort(w); w = w[o]; v = v[:, o]
    idx = np.flatnonzero(mask)
    Z = [float(abs(v[0, i]) ** 2) for i in range(nev)]
    p = PARTNER.get(task['basis'], -1)
    Zp = None
    if p >= 0 and mask[p]:
        jp = int(np.searchsorted(idx, p))
        Zp = [float(abs(v[jp, i]) ** 2) for i in range(nev)]
    return dict(task, E=[float(x) for x in w], Z=Z, Z_partner=Zp, N=N, E_static=B.E_static,
                converged=(conv if N > 1500 else True), matvecs=(nmv[0] if N > 1500 else 0),
                seconds=time.time() - t0, maxrss_GB=rss_gb())


def do_lanczos(taskfile, cores, out):
    tasks = json.load(open(taskfile))
    done = set()
    jl = out + '.jsonl'
    results = []
    if os.path.exists(jl):
        for line in open(jl):
            try:
                r = json.loads(line); done.add(r['label']); results.append(r)
            except Exception:
                pass
    todo = [t for t in tasks if t['label'] not in done]
    names = sorted(set(t['basis'] for t in tasks))
    t0 = time.time()
    for n in names:
        BASES[n] = G2.load(os.path.join(BASIS_DIR, f"basis_{n}.npz"))
        mj = os.path.join(BASIS_DIR, f"basis_{n}.json")
        if os.path.exists(mj):
            PARTNER[n] = json.load(open(mj)).get('partner', -1)
        prepare_csr(n)
        print(f"loaded {n}: {BASES[n].n_states} states ({time.time()-t0:.0f}s, rss {rss_gb():.1f} GB)", flush=True)
    # largest tasks first
    todo.sort(key=lambda t: -int(BASES[t['basis']].subset(D=t['D']).sum()) * t['nev'])
    total = len(tasks); ndone = len(done)
    size = lambda t: int(BASES[t['basis']].subset(D=t['D']).sum())
    big = [t for t in todo if size(t) >= BIG_N]; small = [t for t in todo if size(t) < BIG_N]
    phases = [(big, min(cores, BIG_WORKERS)), (small, cores)]
    print(f"{len(todo)} tasks to run ({ndone} already done): {len(big)} with N >= {BIG_N:.0e} on "
          f"{min(cores, BIG_WORKERS)} workers, then {len(small)} on {cores} workers", flush=True)
    marks = set(int(total * f) for f in (0.1, 0.25, 0.5, 0.75, 0.9))
    with open(jl, 'a') as fj:
        for (ph, nw) in phases:
            if not ph:
                continue
            with get_context('fork').Pool(processes=nw) as pool:
                for r in pool.imap_unordered(run_task, ph):
                    results.append(r); ndone += 1
                    fj.write(json.dumps(r) + '\n'); fj.flush()
                    e0 = f"{r['E'][0]:+.7f}" if r['E'] else "none"
                    z0 = f"{r['Z'][0]:.3f}" if r['Z'] else "-"
                    print(f"[{ndone}/{total}] wall {time.time()-t0:.0f}s  {r['label']}  N={r['N']}  E={e0}"
                          f"  Z={z0}  conv={r.get('converged')}  mv={r.get('matvecs')}  {r['seconds']:.0f}s  "
                          f"rss {r['maxrss_GB']:.1f} GB", flush=True)
                    if ndone in marks:
                        snap(out, results)
    snap(out, results)
    print(f"all done, wall {time.time()-t0:.0f}s", flush=True)


def snap(out, results):
    tmp = out + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(dict(driver=os.path.basename(__file__), results=results), f)
    os.replace(tmp, out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', required=True, choices=['enum', 'tasks', 'lanczos'])
    ap.add_argument('--name'); ap.add_argument('--set'); ap.add_argument('--out'); ap.add_argument('--tasks')
    ap.add_argument('--cores', type=int, default=1)
    a = ap.parse_args()
    print(f"wall_ed_driver mode={a.mode} host={socket.gethostname()} python={sys.version.split()[0]} "
          f"numpy={np.__version__}", flush=True)
    if a.mode == 'enum':
        do_enum(a.name)
    elif a.mode == 'tasks':
        ts = make_tasks_set(a.set)
        with open(a.out, 'w') as f:
            json.dump(ts, f, indent=0)
        print(f"{len(ts)} tasks -> {a.out}; bases: {sorted(set(t['basis'] for t in ts))}")
    else:
        do_lanczos(a.tasks, a.cores, a.out)
