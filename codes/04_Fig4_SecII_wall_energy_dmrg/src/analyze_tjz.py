"""Analysis of the t-J_z DMRG results (reads the result JSON files of run_tasks_tjz.py, prints only, writes nothing).

For every task: energy per chi stage, discarded weight, linear extrapolation in the discarded weight (last 3 stages, or
2), error bar = max(|E_0 - E_last| / 2, spread of the 2- and 3-point fits); engine and MKL path used. A task that
stopped early at its second chi stage is flagged and its error bar is |E(chi2) - E(chi1)|. Tasks without 'done' are
flagged.
Per parameter point (box 12x6): exact classical E(0) of each frame (in; anti net step 0; anti net step +1, which holds
one exposed kink J/2); E_in(N_h), E_anti(N_h) = lowest over 2S^z sectors and initial states; Delta = E_anti - E_in;
f = Delta / L_x with the error bar hypot(err_anti, err_in) / L_x (the spread between initial states is not added);
first zero nu_c by linear interpolation with the error from the f error bars; wall and bulk increments; hole-density
map summary, staggered magnetization by row, <hh> = <sum_<ij> h_i h_j>.
Optional parts, whose data are not in this folder: a one-hole test on other geometries (second argument, called
L33 in the code), a benchmark on an 11x8 cylinder (tasks with label prefix cwcn, after A. L. Chernyshev,
S. R. White and A. H. Castro Neto, Phys. Rev. B 65, 214527 (2002), abbreviated CWCN in the printed lines), and
a list of the CPU models found in the job logs (fourth argument).

Inputs: a folder of result JSON files. Outputs: printed tables.
Usage: python3 src/analyze_tjz.py data/tjz

Authors: see the paper.
"""
import os, sys, json, glob, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("lat", os.path.join(HERE, "tjz_lattice.py"))
lat = importlib.util.module_from_spec(spec); spec.loader.exec_module(lat)


def load_dir(d):
    R = {}
    for p in sorted(glob.glob(os.path.join(d, "*.json"))):
        if p.endswith(".task.json"):
            continue
        try:
            r = json.load(open(p))
        except ValueError:
            continue
        if r.get("stages"):
            R[r["task"]["label"]] = r
    return R


def extrapolate(stages):
    st = sorted(stages, key=lambda s: s["chi"])
    E = np.array([s["E"] for s in st]); dw = np.array([s["dw_last"] for s in st])
    if len(st) == 1:
        return float(E[-1]), float("nan"), "single stage (no error bar)"
    if dw[-1] < 1e-12:
        return float(E[-1]), float(abs(E[-1] - E[-2])), "converged (dw < 1e-12)"
    fits = [np.polyfit(dw[-k:], E[-k:], 1)[1] for k in (2, 3) if len(st) >= k]
    e0 = float(fits[-1])
    err = max(abs(e0 - E[-1]) / 2.0, abs(fits[-1] - fits[0]) if len(fits) > 1 else 0.0)
    return e0, float(err), f"linear in dw, {min(3, len(st))} stages"


def cluster_of(t):
    m = dict(t1=t["t1"], t2=t["t2"], t3=t["t3"], J=t["J"], cd=t["cd"])
    if t["geom"] == "cyl":
        return lat.cylinder(t["Lx"], t["Ly"], t["sector"], frame=t.get("frame", True), hp=t.get("hp", 0.0), **m)
    return lat.box(t["Lx"], t["Ly"], t["sector"], r_left=t.get("r_left"), r_right=t.get("r_right"), **m)


def e0_classical(t):
    """exact N_h = 0 energy: the frame-consistent classical configuration (wall straight, or one step at mid-length)"""
    cl = cluster_of(t)
    conf = []
    for (m, n) in cl.coords:
        s = lat.neel(m, n)
        if t["sector"] == "anti":
            if t["geom"] == "box":
                rl = t.get("r_left") if t.get("r_left") is not None else (t["Ly"] - 1) // 2
                rr = t.get("r_right") if t.get("r_right") is not None else rl
                r = rl if m < t["Lx"] // 2 else rr
                s = s if n <= r else -s
            else:
                s = s if m < t["Lx"] // 2 else -s
        conf.append(s)
    return cl.classical_energy(conf)


def row_summary(t, st):
    if "holes" not in st:
        return ""
    h = np.array(st["holes"]).reshape(t["Lx"], t["Ly"]); sz = np.array(st["sz"]).reshape(t["Lx"], t["Ly"])
    ms = [float(np.mean([sz[m, n] * lat.neel(m, n) for m in range(t["Lx"])])) for n in range(t["Ly"])]
    rows = " ".join(f"{x:.2f}" for x in h.sum(0))
    cols = " ".join(f"{x:.2f}" for x in h.sum(1))
    stag = " ".join(f"{x:+.2f}" for x in ms)
    return f"holes by row [{rows}] by column [{cols}] stag. magn. by row [{stag}] <hh> {st.get('hh', float('nan')):.4f}"


def describe(lab, r):
    t = r["task"]
    e0, err, how = extrapolate(r["stages"])
    st = sorted(r["stages"], key=lambda x: x["chi"])
    if r.get("stopped_early") and len(st) == 2:
        e0, err, how = st[-1]["E"], abs(st[-1]["E"] - st[0]["E"]), "FLAG: stopped at 2nd stage; error = |E(chi2) - E(chi1)|"
    if not r.get("done"):
        how += "; FLAG: not done (cut by the deadline or crashed)"
    s = r["stages"][-1]
    eng = t.get("engine_used", "b2") + ("+shim" if (t.get("engine_choice") or {}).get("preload") else "")
    ladder = ", ".join(f"chi {x['chi']}: {x['E']:.8f} (dw {x['dw_last']:.1e}, {x['sweeps']} sw)" for x in sorted(r["stages"], key=lambda x: x["chi"]))
    return e0, err, f"  {lab}\n     [{eng}{', done' if r.get('done') else ', NOT done'}] {ladder}\n     extrapolated {e0:.8f} +- {err:.1e} ({how})"


def main():
    res = load_dir(sys.argv[1]) if len(sys.argv) > 1 else {}
    print(f"results: {len(res)} tasks with at least one stage")
    groups = {}
    for lab, r in res.items():
        t = r["task"]
        if t["geom"] != "box":
            continue
        key = (lab.split("_box")[0], t["Lx"], t["Ly"])
        groups.setdefault(key, []).append((lab, r))
    for key, items in sorted(groups.items()):
        name, Lx, Ly = key
        t0 = items[0][1]["task"]
        print("=" * 110)
        print(f"{name}: box {Lx}x{Ly}, (t2, t3, J) = ({t0['t2']}, {t0['t3']}, {t0['J']:.10f}), c_d = {t0['cd']}")
        best = {}
        for lab, r in sorted(items):
            e0x, err, txt = describe(lab, r)
            print(txt)
            print("     " + row_summary(r["task"], r["stages"][-1]))
            k = (r["task"]["sector"], r["task"]["Nh"])
            if k not in best or e0x < best[k][0]:
                best[k] = (e0x, err, lab, r)
        J = t0["J"]
        fs = []
        print(f"  f(N_h) = [E_anti(N_h) - E_in(N_h)] / L_x, L_x = {Lx} (lowest over 2S^z and initial states):")
        for Nh in range(0, 8):
            if Nh == 0:
                tin = dict(t0, sector="in"); tan = dict(t0, sector="anti", r_left=(Ly - 1) // 2, r_right=(Ly - 1) // 2)
                D = e0_classical(tan) - e0_classical(tin)
                fs.append((0, D / Lx, 0.0)); print(f"    N_h = 0: Delta = {D:+.6f} (exact; J L/2 = {J * Lx / 2:.6f})"); continue
            if ("in", Nh) in best and ("anti", Nh) in best:
                ea, ei = best[("anti", Nh)], best[("in", Nh)]
                D = ea[0] - ei[0]; dD = float(np.hypot(np.nan_to_num(ea[1]), np.nan_to_num(ei[1])))
                fs.append((Nh, D / Lx, dD / Lx))
                print(f"    N_h = {Nh}: nu = {Nh / Lx:.4f}  Delta = {D:+.6f} +- {dD:.1e}  f = {D / Lx:+.6f} +- {dD / Lx:.1e}"
                      f"   [anti: {ea[2]}; in: {ei[2]}]   wall incr. E_anti - E_anti(0) = {ea[0] - e0_classical(ea[3]['task']):+.6f},"
                      f" bulk incr. E_in - E_in(0) = {ei[0] - e0_classical(ei[3]['task']):+.6f}")
        for (n1, f1, e1), (n2, f2, e2) in zip(fs, fs[1:]):
            if f1 > 0 >= f2:
                x = n1 + f1 / (f1 - f2) * (n2 - n1)
                lo = n1 + (f1 - e1) / ((f1 - e1) - (f2 + e2)) * (n2 - n1)
                hi = n1 + (f1 + e1) / ((f1 + e1) - (f2 - e2)) * (n2 - n1)
                print(f"  FIRST ZERO: nu_c = {x / Lx:.4f}  (from f error bars: {min(lo, hi) / Lx:.4f} .. {max(lo, hi) / Lx:.4f});"
                      f" single size L_x = {Lx}, L_y = {Ly}: finite-size extrapolation still needed")
                break
        else:
            print("  no sign change of f within the computed N_h")
    # CWCN benchmark
    cw = {lab: r for lab, r in res.items() if lab.startswith("cwcn")}
    if cw:
        print("=" * 110 + "\nCWCN benchmark (11x8 cylinder, open x, no field, NN, J = 0.35): E - E_0, E_0 = -29.4 t (classical)")
        for lab, r in sorted(cw.items()):
            e0x, err, txt = describe(lab, r)
            print(txt + f"\n     E - E_0 = {e0x + 29.4:+.4f} t  (CWCN: N_h = 2 no stripe -3.72 t; N_h = 4 stripe -7.82 t)")
            print("     " + row_summary(r["task"], r["stages"][-1]))
    # L33
    if len(sys.argv) > 2:
        L = load_dir(sys.argv[2])
        print("=" * 110 + f"\nL33 one-hole test ({len(L)} tasks): E_1 - E_0 with E_0 exact classical of the same frame")
        for lab, r in sorted(L.items()):
            t = r["task"]; e0x, err, txt = describe(lab, r)
            E0 = e0_classical(t); J = t["J"]
            extra = ""
            if t["sector"] == "anti" and t["geom"] == "box" and t.get("r_right") != t.get("r_left"):
                extra = f"; composite rel. empty straight wall = E_1 - E_0(step) + J/2 = {e0x - E0 + J / 2:+.5f} (generated basis -2.5076)"
            elif t["sector"] == "anti":
                extra = " (closed wall: dimer bound <= -2.395 vs CWCN unbound -2.33)"
            else:
                extra = f"; bulk polaron rel. static hole = E_1 - E_0 - 2J = {e0x - E0 - 2 * J:+.5f}"
            print(txt + f"\n     E_0 = {E0:.6f}  E_1 - E_0 = {e0x - E0:+.5f} +- {err:.1e}{extra}")
            print("     " + row_summary(t, r["stages"][-1]))


def cpu_models(logdir):
    import re
    print("=" * 110 + "\nCPU models per Slurm job (reference: AMD EPYC 7763):")
    for p in sorted(glob.glob(os.path.join(logdir, "wallnc_*.out"))):
        txt = open(p, errors="replace").read()
        m = re.findall(r"model name\s*:\s*([^\n]+?)\s+(?:start:|$)", txt)
        models = sorted(set(x.strip() for x in m))
        flag = "" if all("EPYC 7763" in x for x in models) else "   FLAG: differs from the reference, recheck the MKL choice"
        print(f"  {os.path.basename(p)}: {models}{flag}")


if __name__ == "__main__":
    main()
    if len(sys.argv) > 4:
        cpu_models(sys.argv[4])
