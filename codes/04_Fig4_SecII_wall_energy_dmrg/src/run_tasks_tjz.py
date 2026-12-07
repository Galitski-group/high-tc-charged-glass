"""Task runner of the t-J_z DMRG production. Runs DMRG tasks concurrently on one allocation, each in its own
subprocess (block2 keeps global state per process), --threads OpenMP threads each, at most --procs at a time.
- Order: tasks sorted by (priority, order, label), lower first, then sharded round-robin (--shard k of --nshards),
  so a wall-time cap cuts the low-priority tail.
- Complete = result JSON with "done": true (ladder finished or early stop). A partial task resumes from its last
  completed bond-dimension stage.
- Engine: optional --engine_choice JSON {"engine": "b2"|"tp", "preload": path|""}. Default and production value:
  engine "b2" (block2, driver tjz_dmrg_b2.py) with no preload. Engine "tp" names a second driver (library TeNPy) that was
  not used for the paper and is not included.
- Time: no task starts after --deadline (epoch s) minus --min_start; a running task is stopped at the deadline
  (its completed stages are already saved).
Progress lines "[done/total] wall Xs". Per-task logs in <logdir>/<label>.log.

Inputs: --tasks task list (JSON). Outputs: <resdir>/<label>.task.json and <resdir>/<label>.json per task, logs.
Usage: see the job script and ../README.md.

Authors: see the paper.
"""
import os, sys, json, time, argparse, subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed

ap = argparse.ArgumentParser()
ap.add_argument("--tasks", required=True)
ap.add_argument("--procs", type=int, default=8)
ap.add_argument("--threads", type=int, default=16)
ap.add_argument("--mem_gb", type=float, default=40.0)
ap.add_argument("--resdir", required=True)
ap.add_argument("--logdir", required=True)
ap.add_argument("--scratch", required=True)
ap.add_argument("--persist_root", default=None)
ap.add_argument("--python", default=sys.executable)
ap.add_argument("--shard", type=int, default=0)
ap.add_argument("--nshards", type=int, default=1)
ap.add_argument("--engine_choice", default=None)
ap.add_argument("--deadline", type=float, default=0.0, help="epoch seconds; 0 = none")
ap.add_argument("--min_start", type=float, default=1800.0, help="do not start a task with less than this left (s)")
a = ap.parse_args()

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVERS = {"b2": os.path.join(HERE, "tjz_dmrg_b2.py"),
           "tp": os.path.join(HERE, "tjz_dmrg_tp.py")}
choice = json.load(open(a.engine_choice)) if a.engine_choice else {"engine": "b2", "preload": ""}
tasks = sorted(json.load(open(a.tasks)), key=lambda t: (t.get("priority", 0), t.get("order", 0), t["label"]))
tasks = [t for k, t in enumerate(tasks) if k % a.nshards == a.shard]
for d in (a.resdir, a.logdir, a.scratch):
    os.makedirs(d, exist_ok=True)


def complete(t):
    p = os.path.join(a.resdir, t["label"] + ".json")
    try:
        return bool(json.load(open(p)).get("done"))
    except (OSError, ValueError):
        return False


todo = [t for t in tasks if not complete(t)]
print(f"shard {a.shard}/{a.nshards}: tasks {len(tasks)}, to run {len(todo)}, procs {a.procs}, threads/proc {a.threads}, "
      f"engine choice {choice}", flush=True)
T0 = time.time()


def run(t):
    left = (a.deadline - time.time()) if a.deadline else 1e9
    if left < a.min_start:
        return t["label"], "skipped (deadline)", 0.0
    eng = "tp" if choice.get("engine") == "tp" else t.get("engine", "b2")
    tp = os.path.join(a.resdir, t["label"] + ".task.json")
    with open(tp, "w") as fh:
        json.dump(dict(t, engine_used=eng, engine_choice=choice), fh)
    thr = t.get("threads", a.threads)
    cmd = [a.python, DRIVERS[eng], tp, "--out", os.path.join(a.resdir, t["label"] + ".json"), "--threads", str(thr)]
    if eng == "b2":
        cmd += ["--scratch", os.path.join(a.scratch, t["label"]), "--mem_gb", str(t.get("mem_gb", a.mem_gb))]
        if a.persist_root:
            cmd += ["--persist", os.path.join(a.persist_root, t["label"])]
    env = dict(os.environ, OMP_NUM_THREADS=str(thr))
    env.pop("LD_PRELOAD", None)
    if eng == "b2" and choice.get("preload"):
        env["LD_PRELOAD"] = choice["preload"]
    t1 = time.time()
    with open(os.path.join(a.logdir, t["label"] + ".log"), "a") as lf:
        lf.write(f"\n=== start {time.ctime()} engine {eng} preload {env.get('LD_PRELOAD', '')!r}\n"); lf.flush()
        try:
            rc = subprocess.call(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, timeout=max(60.0, left - 120.0))
        except subprocess.TimeoutExpired:
            rc = "timeout (deadline)"
    return t["label"], rc, time.time() - t1


done = 0
with ThreadPoolExecutor(max_workers=a.procs) as ex:
    futs = [ex.submit(run, t) for t in todo]
    for f in as_completed(futs):
        lab, rc, dt = f.result()
        done += 1
        print(f"[{done}/{len(todo)}] wall {time.time() - T0:.0f}s  {lab}  rc={rc}  ({dt:.0f}s)", flush=True)
print("ALL DONE", flush=True)
