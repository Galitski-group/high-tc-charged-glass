"""Analysis of the t-J DMRG results on the 12x6 box (reads the result JSON files of run_tasks_tj.py, prints only,
writes nothing). Per task: last-stage energy, linear extrapolation in the discarded weight over the last 2-3
stages, error bar = max(|E_0 - E_last| / 2, |E_0(2 stages) - E_0(3 stages)|); per (sector, N_h): lowest
extrapolated energy over 2S^z sectors and starts, spread between starts (printed in its own column, not added to
the error bar); f(N_h) = [E_anti(N_h) - E_in(N_h)] / L_x with the error bar hypot(err_anti, err_in) / L_x; first
zero nu_c by linear interpolation; row profiles of the lowest anti state (hole density per row, staggered
magnetization per row).

Inputs: a folder of result JSON files (default ../data/tj). Outputs: printed tables. The output of 2026-10-25 is
stored as ../data/tj_analysis_20261025.txt.
Usage: python3 src/analyze_tj.py [folder]

Authors: see the paper.
"""
import json, glob, os, sys
import numpy as np
D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "tj")
R = {}
for f in glob.glob(os.path.join(D, "*.json")):
    if f.endswith(".task.json"): continue
    r = json.load(open(f)); t = r["task"]; st = r.get("stages", [])
    if not st: continue
    chis = np.array([s["chi"] for s in st]); E = np.array([s["E"] for s in st]); dw = np.array([s["dw_last"] for s in st])
    k = min(3, len(st)); fit = np.polyfit(dw[-k:], E[-k:], 1) if k >= 2 else [0, E[-1]]
    E0 = fit[1]; err = max(abs(E0 - E[-1]) / 2, 0.0)
    if k == 3:
        fit2 = np.polyfit(dw[-2:], E[-2:], 1); err = max(err, abs(fit2[1] - E0))
    R[t["label"]] = dict(task=t, E_last=E[-1], E0=E0, err=err, chi=int(chis[-1]), dw=dw[-1], done=r.get("done", False), stop=r.get("stop_reason"), st=st)
Lx = 12
print(f"{len(R)} tasks; done {sum(r['done'] for r in R.values())}; reached chi 3000: {sum(r['chi']==3000 for r in R.values())}; early stop: {sum(r['stop']=='early_stop' for r in R.values())}")
best = {}
for lab, r in R.items():
    t = r["task"]; key = (t["sector"], t["Nh"])
    best.setdefault(key, []).append(r)
print(f"\n{'sector':6s} {'Nh':>3s} {'E_best':>12s} {'err':>8s} {'dw':>8s} {'chi':>5s} {'spread(starts, core sz)':>24s}  best task")
tab = {}
for key in sorted(best, key=lambda k: (k[1], k[0])):
    rs = sorted(best[key], key=lambda r: r["E0"]); b = rs[0]
    core = [r for r in rs if r["task"]["two_sz"] == b["task"]["two_sz"]]
    spread = max(r["E0"] for r in core) - min(r["E0"] for r in core)
    tab[key] = b
    print(f"{key[0]:6s} {key[1]:3d} {b['E0']:12.5f} {b['err']:8.1e} {b['dw']:8.1e} {b['chi']:5d} {spread:24.4f}  {b['task']['label']}")
print(f"\nf(N_h) = [E_anti - E_in] / {Lx}  (t1 = 1)")
f = {}
for Nh in range(8):
    if ("in", Nh) in tab and ("anti", Nh) in tab:
        a, i = tab[("anti", Nh)], tab[("in", Nh)]
        f[Nh] = ((a["E0"] - i["E0"]) / Lx, np.hypot(a["err"], i["err"]) / Lx)
        print(f"  N_h={Nh}  nu={Nh/Lx:.3f}  f={f[Nh][0]:+.5f} +- {f[Nh][1]:.5f}   E_anti-E_in = {a['E0']-i['E0']:+.4f}")
ks = sorted(f)
for a, b in zip(ks, ks[1:]):
    if f[a][0] > 0 >= f[b][0]:
        nu = (a + f[a][0] * (b - a) / (f[a][0] - f[b][0])) / Lx
        print(f"first zero between N_h={a} and {b}: nu_c = {nu:.4f}")
print("\nrow profiles of the lowest anti states (rows 0..5; wall rows 2,3 for even N_h, 2|3 -> 3|4 step for odd):")
for Nh in range(8):
    if ("anti", Nh) in tab:
        s = tab[("anti", Nh)]["st"][-1]
        h = np.array(s["holes"]).reshape(Lx, 6); sz = np.array(s["sz"]).reshape(Lx, 6)
        stag = np.array([[(-1) ** (m + n) * sz[m, n] for n in range(6)] for m in range(Lx)])
        print(f"  N_h={Nh}: holes/row " + " ".join(f"{x:.2f}" for x in h.sum(0)) + " | stag m/row " + " ".join(f"{x:+.2f}" for x in stag.mean(0)))
for Nh in (0, 1, 4):
    if ("in", Nh) in tab:
        s = tab[("in", Nh)]["st"][-1]; sz = np.array(s["sz"]).reshape(Lx, 6)
        stag = np.array([[(-1) ** (m + n) * sz[m, n] for n in range(6)] for m in range(Lx)])
        print(f"  in N_h={Nh}: stag m/row " + " ".join(f"{x:+.2f}" for x in stag.mean(0)))
