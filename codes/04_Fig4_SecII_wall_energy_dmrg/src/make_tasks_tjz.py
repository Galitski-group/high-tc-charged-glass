"""Task list of the t-J_z DMRG production (221 tasks, 64 of them at the parameters of the paper, label prefix
paper_). Box geometry with frozen frames (wall along x, L = Lx = 12, Ly = 6; anti wall line between rows 2|3; net
step 0 for even N_h, +1 for odd N_h). Density term on unless stated. Hopping by displacement sum (no effect here:
y is open; the 11x8 cylinder has t1 only).
Initial states per core sector: seed 1 random, seed 2 random, biased (staggered field of the sector's classical
pattern; holes drawn to the wall rows (anti) or to the box centre (in)); the analysis takes the lowest and reports the
spread. Order key: (priority, N_h, initial state, sector) so each anti task sits next to its in-sector partner.
Task groups by priority:
  10 paper point (t2, t3, J) = (-0.17, 0.10, 0.14/0.43), N_h = 1..7, core 2S^z sectors, 3 initial states
  11 paper point, secondary 2S^z (even N_h: 2 both sectors; odd: in-sector 3), seed 1
  20 NN (t1 only), J/t = 0.14/0.43 (t/J = 3.07), core, seed 1 + biased;  21 NN J/t = 0.5, 0.25 (t/J = 2, 4), same
  25 NN secondary 2S^z, seed 1
  30 density-term-off control, paper point, c_d = 0, N_h = 3, 4, 5, core, seed 1 + biased
  40 11x8 cylinder, open x, no field, NN, J/t = 0.35: N_h = 2 random; N_h = 4 stripe-biased and no-stripe-biased.
     The labels of this group start with cwcn, for the authors of the calculation it repeats: A. L. Chernyshev,
     S. R. White and A. H. Castro Neto, Phys. Rev. B 65, 214527 (2002).
Only group 10 and 11 enter the paper.
Chi ladder 250, 500, 1000, 2000 (cylinder 500, 1000, 2000); first stage 10 sweeps with noise 1e-4, later stages 8
sweeps with noise 1e-5; early stop only after >= 3 stages when dw < 1e-7 and |dE| < 1e-4 t.

Inputs: none. Output: <outdir>/overnight_tasks_<stamp>.json.
Usage: python3 src/make_tasks_tjz.py <outdir> <stamp>

Authors: see the paper.
"""
import os, sys, json
from collections import Counter

outdir, stamp = sys.argv[1], sys.argv[2]
JP = 0.14 / 0.43
LX, LY, R = 12, 6, 2
ladder = dict(chis=[250, 500, 1000, 2000], max_sweeps_first=10, max_sweeps_per_stage=8, noise_sweeps=4, noise_first=1e-4,
              noise=1e-5, tol=1e-7, dav_tol=1e-8, dw_stop=1e-7, dE_stop=1e-4, min_stages_stop=3, iprint=1, mem_gb=40,
              threads=16)


def neel(m, n):
    return 1 if (m + n) % 2 == 0 else -1


def bias_box(sector, rr):
    bz, bn = [], []
    for m in range(LX):
        for n in range(LY):
            r = R if m < LX // 2 else rr
            s = neel(m, n) if (sector == "in" or n <= r) else -neel(m, n)
            bz.append(-0.5 * s)
            if sector == "anti":
                bn.append(0.0 if n in (r, r + 1) else 1.0)
            else:
                bn.append(0.5 * (abs(m - (LX - 1) / 2) + abs(n - (LY - 1) / 2)))
    return bz, bn


def box_tasks(name, mdl, prio_core, prio_sec, inits, Nhs=range(1, 8), secondary=True):
    out = []
    for Nh in Nhs:
        odd = Nh % 2
        rr = R + 1 if odd else R
        core = [("in", odd)] + ([("anti", +1), ("anti", -1)] if odd else [("anti", 0)])
        for ii, init in enumerate(inits):
            for si, (sector, tsz) in enumerate(core):
                lab = f"{name}_box{LX}x{LY}_{sector}_Nh{Nh}_s{tsz:+d}" + (f"_step{rr - R:+d}" if sector == "anti" else "") + f"_{init}"
                t = dict(geom="box", Lx=LX, Ly=LY, Nh=Nh, sector=sector, two_sz=tsz, label=lab, priority=prio_core,
                         order=Nh * 100 + ii * 10 + si, **mdl, **ladder)
                if sector == "anti":
                    t.update(r_left=R, r_right=rr)
                if init.startswith("seed"):
                    t["seed"] = int(init[4:])
                else:
                    bz, bn = bias_box(sector, rr if sector == "anti" else R)
                    t.update(seed=3, init="bias", bias_Z=bz, bias_N=bn, bias_sweeps=6)
                out.append(t)
        if secondary:
            sec = [("in", 3)] if odd else [("in", 2), ("anti", 2)]
            for si, (sector, tsz) in enumerate(sec):
                lab = f"{name}_box{LX}x{LY}_{sector}_Nh{Nh}_s{tsz:+d}" + (f"_step{rr - R:+d}" if sector == "anti" else "") + "_seed1"
                t = dict(geom="box", Lx=LX, Ly=LY, Nh=Nh, sector=sector, two_sz=tsz, label=lab, priority=prio_sec,
                         order=Nh * 100 + si, seed=1, **mdl, **ladder)
                if sector == "anti":
                    t.update(r_left=R, r_right=rr)
                out.append(t)
    return out


tasks = []
tasks += box_tasks("paper", dict(t1=1.0, t2=-0.17, t3=0.10, J=JP, cd=1), 10, 11, ["seed1", "seed2", "bias"])
tasks += box_tasks("nnJp", dict(t1=1.0, t2=0.0, t3=0.0, J=JP, cd=1), 20, 25, ["seed1", "bias"])
tasks += box_tasks("nnJ0.5", dict(t1=1.0, t2=0.0, t3=0.0, J=0.5, cd=1), 21, 25, ["seed1", "bias"])
tasks += box_tasks("nnJ0.25", dict(t1=1.0, t2=0.0, t3=0.0, J=0.25, cd=1), 21, 25, ["seed1", "bias"])
tasks += box_tasks("ctrl_cd0", dict(t1=1.0, t2=-0.17, t3=0.10, J=JP, cd=0), 30, 99, ["seed1", "bias"], Nhs=(3, 4, 5),
                   secondary=False)
cw = dict(geom="cyl", Lx=11, Ly=8, frame=False, hp=0.0, t1=1.0, t2=0.0, t3=0.0, J=0.35, cd=1, two_sz=0, sector="in",
          priority=40, **dict(ladder, chis=[500, 1000, 2000]))


def bias_cyl(stripe):
    bz, bn = [], []
    for m in range(11):
        for n in range(8):
            s = neel(m, n) if (not stripe or m <= 5) else -neel(m, n)
            bz.append(-0.5 * s)
            bn.append((0.0 if m in (5, 6) else 1.0) if stripe else 0.5 * abs(m - 5))
    return bz, bn


tasks.append(dict(cw, label="cwcn11x8_h0_Nh2_seed1", Nh=2, seed=1, order=1))
bz, bn = bias_cyl(True)
tasks.append(dict(cw, label="cwcn11x8_h0_Nh4_stripebias", Nh=4, seed=3, init="bias", bias_Z=bz, bias_N=bn, bias_sweeps=6, order=2))
bz, bn = bias_cyl(False)
tasks.append(dict(cw, label="cwcn11x8_h0_Nh4_nostripebias", Nh=4, seed=3, init="bias", bias_Z=bz, bias_N=bn, bias_sweeps=6, order=3))
labels = [t["label"] for t in tasks]
assert len(labels) == len(set(labels))
os.makedirs(outdir, exist_ok=True)
p = os.path.join(outdir, f"overnight_tasks_{stamp}.json")
json.dump(tasks, open(p, "w"), indent=0)
print("wrote", p, len(tasks), "tasks; by priority", sorted(Counter(t["priority"] for t in tasks).items()))
srt = sorted(tasks, key=lambda t: (t["priority"], t["order"], t["label"]))
print("first 12 in run order:", [t["label"] for t in srt[:12]])
