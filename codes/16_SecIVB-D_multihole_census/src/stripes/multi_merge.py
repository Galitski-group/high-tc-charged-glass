#!/usr/bin/env python
"""multi_merge.py: merges the per-sample files mNNNN.npz of multi_moves.py into three files.

  python multi_merge.py --multi <set>/multi --name <SET> [--out <folder>]

Written (stamp = time of the merge, never overwritten):
  multi_summary_<SET>_<stamp>.npz   sums and per-sample arrays of the histograms, windows, convergence, sizes
  tls_multi_list_<SET>_<stamp>.npz  the lists for the transport calculation (documented in its array `doc`)
  multi_numbers_<SET>_<stamp>.json  densities between 0.1 and 10 K per eV per Cu with errors, counts, cuts
Densities: counts / (samples * L^2 * window width in eV); error = standard deviation of the per-sample counts times
sqrt(samples), over the same denominator (holes of one sample are not independent, samples are).
Definitions and cuts: header of multi_moves.py. 1 K = 8.617333e-5 eV.

Inputs    --multi: folder with the files mNNNN.npz and mNNNN.done of multi_moves.py. --name: name used in the file names.
          --seed0, --nsamp: merge only the seeds seed0 .. seed0 + nsamp - 1 (a block of a set with more seeds).
Outputs   the three files above, in --out (default: the folder --multi).
Usage     python3 src/stripes/multi_merge.py --multi <set folder>/multi3 --name WB1q3
Needs     numpy.
In comments and output strings of this file the word "draft" means the paper.
Authors: see the paper.
"""
import argparse
import glob
import json
import os
import sys
import time

import numpy as np

KELVIN = 8.617333e-5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--multi", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--seed0", type=int, default=None, help="first seed of the block to merge (default: every finished sample)")
    ap.add_argument("--nsamp", type=int, default=None, help="number of seeds of the block")
    a = ap.parse_args()
    out = a.out or a.multi
    os.makedirs(out, exist_ok=True)
    files = sorted(f for f in glob.glob(os.path.join(a.multi, "m[0-9][0-9][0-9][0-9].npz"))
                   if os.path.exists(f[:-4] + ".done"))
    if a.seed0 is not None:
        hi = a.seed0 + (a.nsamp if a.nsamp is not None else 10 ** 6)
        files = [f for f in files if a.seed0 <= int(os.path.basename(f)[1:5]) < hi]
    if not files:
        sys.exit("no finished sample files in " + a.multi)
    stamp = time.strftime("%Y%m%d-%H%M%S")
    keys_sum = ["c_hist", "c_win", "c_conv", "c_cnt", "q_hist", "q_win", "q_mhist", "q_dimhist", "q_cnt"]
    per = {k: [] for k in keys_sum}
    seeds, nh, secs, chk, dV, lost = [], [], [], [], [], []
    cl, ql, rho, rho_off, qa = [], [], [], 0, []
    meta = None
    for f in files:
        z = np.load(f)
        if meta is None:
            meta = z["meta"]
            tw = z["tw_meV"]
            windows = z["windows_K"]
            edges = z["E_edges_K"]
            L = int(z["L"])
            nw = int(z["nw"])
            R2, R3, dmax = float(z["R2"]), float(z["R3"]), int(z["dmax"])
            cut = {m.split("=")[0]: float(m.split("=")[1]) for m in meta
                   if m.split("=")[0] in ("ECAP_K", "ECAPALL_K", "ELIST_K", "ELIST1_K", "ELISTQ_K", "lam", "MKMIN")}
            mkmin = cut["MKMIN"]
        if int(z["L"]) != L or float(z["R2"]) != R2 or float(z["R3"]) != R3 or int(z["dmax"]) != dmax:
            sys.exit("sample files with different options: " + f)
        s = int(z["seed"])
        seeds.append(s)
        nh.append(int(z["nh"]))
        secs.append([float(z["sec_classical"]), float(z["sec_quantum"])])
        chk.append(float(z["c_check"]))
        dV.append(float(z["dV"]))
        lost.append([int(z["c_lost"]), int(z["q_lost"])])
        for k in keys_sum:
            per[k].append(z[k])
        c = z["c_list"]
        cl.append(np.column_stack([np.full(c.shape[0], s), c]))
        q = z["q_list"].copy()
        # rows kept in the list: one hole all; n holes only the n-hole systems (m > n - 0.7); the densities are repacked
        mk = q[:, 22:25]
        allmove = np.where(mk >= 0.0, mk, 9.0).min(1) > mkmin
        keep = (q[:, 0] == 1) | (q[:, 5] > q[:, 0] - 0.7) | allmove
        q = q[keep]
        starts = q[:, 19].astype(np.int64)
        lens = q[:, 9].astype(np.int64)
        newptr = np.cumsum(lens) - lens
        idx = np.repeat(starts - newptr, lens) + np.arange(int(lens.sum()))
        r = z["q_rho"][idx].astype(np.float32)
        q[:, 19] = newptr + rho_off
        ql.append(np.column_stack([np.full(q.shape[0], s), q]))
        rho.append(r)
        rho_off += r.shape[0]
        qa.append(np.column_stack([np.full(z["q_all"].shape[0], s), z["q_all"]]).astype(np.float32))
    ns = len(files)
    per = {k: np.array(v) for k, v in per.items()}
    cl = np.vstack(cl)
    ql = np.vstack(ql)
    rho = np.vstack(rho)
    qa = np.vstack(qa)
    nt = tw.size
    ncu = ns * L * L
    # ---- summary file
    path = os.path.join(out, "multi_summary_%s_%s.npz" % (a.name, stamp))
    with open(path + ".tmp", "wb") as f:
        np.savez_compressed(f, meta=meta, set=a.name, seeds=np.array(seeds), nh=np.array(nh), L=L, nw=nw, ncu=ncu,
                            R2=R2, R3=R3, dmax=dmax, tw_meV=tw, windows_K=windows, E_edges_K=edges,
                            seconds=np.array(secs), c_check=np.array(chk), dV=np.array(dV), lost=np.array(lost),
                            **{k + "_sum": v.sum(0) for k, v in per.items()},
                            c_win_per_sample=per["c_win"], q_win_per_sample=per["q_win"], c_cnt_per_sample=per["c_cnt"],
                            q_cnt_per_sample=per["q_cnt"], c_conv_per_sample=per["c_conv"])
    os.replace(path + ".tmp", path)
    # ---- list file for the transport calculation
    n_c = cl[:, 1].astype(np.int8)
    sites = cl[:, 6:12].astype(np.int64)                      # i1 j1 i2 j2 i3 j3
    src = sites[:, 0::2]
    dst = sites[:, 1::2]
    def wy(s):
        o = np.full(s.shape + (2,), -1, np.int32)
        m = s >= 0
        o[..., 0][m] = s[m] // L
        o[..., 1][m] = s[m] % L
        return o
    n_q = ql[:, 1].astype(np.int8)
    doc = np.array([
        "Lists of moves and two-level systems of n = 1, 2, 3 holes, set %s, %d samples of %d x %d Cu sites (ncu = %d)." % (a.name, ns, L, L, ncu),
        "Geometry: wall w = 0..%d is the column x = 4 w; position along the wall y = 0..%d; periodic. Energies in eV." % (nw - 1, L - 1),
        "CLASSICAL (one row per move): c_seed, c_n, c_eps_eV = E_cl(B) - E_cl(A) (sign kept; n = 2, 3 can be negative), "
        "c_flag = 1: not a sum of cheaper smaller moves (every listed move passes; n = 1 passes by definition), "
        "c_local = 1: passes the rule also when the quadratic part of the parabola term, (lam/2L) sum_w (change of N_w)^2, is dropped "
        "from the move and from its partial moves; c_local = 0: passes only through that part, which couples holes of the same walls "
        "at any distance along the wall (count grows with the search range; weight per hole falls as 1/L); c_wallquad_eV = that part, "
        "c_submin_eV = cheapest arrangement with only part of the displacements (1e30 for n = 1), c_range_a = distance of the "
        "two holes (n = 2) or smallest group range (n = 3), c_nassign = number of assignments of the holes to the new sites, "
        "c_src_wy[row, k, 0:2] = (w, y) of hole k in A, c_dst_wy[row, k, 0:2] = (w, y) of its site in B, -1 for k >= n, "
        "c_move_index = index 0..19 of the move for n = 1 (FORMAT.md). Rows: n = 1 with |eps| < %g K (to 600 K: the files of dos_moves.py); "
        "n = 2, 3 that pass the rule with |eps| < %g K (joint moves are tested below %g K)." % (cut["ELIST1_K"], cut["ELIST_K"], cut["ECAP_K"]),
        "QUANTUM (one row per group of n neighbouring holes of one wall and per hop t_w; the lowest pair of levels; rows: every "
        "pair for n = 1, only the n-hole systems (m > n - 0.7) for n = 2, 3; densities in single precision): q_seed, q_n, "
        "q_tw_meV, q_E_eV = E_1 - E_0, q_d0_eV = E 2 sqrt(p_a p_b), q_asym_eV = E |p_a - p_b|, q_m = total moved charge, "
        "q_mk[row, k] = moved charge of hole k (-1 for k >= n), q_all_move = 1 when every hole of the group has moved charge above "
        "%g (NUMBER OF RECORD for n = 2, 3: an n-hole two-level system), q_class_n = 1 when m > n - 0.7 (the earlier column; "
        "for n = 1 the draft counts every row), q_Y01 = <1|sum of hole " % mkmin +
        "positions|0> in lattice constants, q_wall = w, q_yL = y of the fixed hole below the segment, q_M = sites of the segment "
        "(segment site s = 0..M-1 is y = (yL + 1 + s) mod L), q_sA[row, k] = segment site of hole k in A, q_shift[row, k] = shift of "
        "the mean position of hole k between the two localized combinations, q_wA0 = weight of level 0 on A, q_E0_eV = E_0 - E_cl(A), "
        "q_rho_ptr: rho01[ptr : ptr + M] = <1|n_s|0> (transition density) and drho[ptr : ptr + M] = <1|n_s|1> - <0|n_s|0> on the "
        "segment sites. Rows: E < %g K. Coupling of a carrier with potential v(s): off-diagonal sum_s rho01(s) v(s), diagonal "
        "difference sum_s drho(s) v(s)." % cut["ELISTQ_K"],
        "ALL SPLITTINGS (one row per solved group, no energy cut, single precision): qa_seed, qa_n, qa_wall, qa_yL, qa_M, qa_E_eV[row, t] = E_1 - E_0 for "
        "the hop tw_meV[t], qa_m[row, t] = total moved charge, qa_mkmin[row, t] = smallest moved charge of a hole of the group; an n-hole "
        "two-level system (number of record) has qa_mkmin > %g; the earlier column is qa_m > n - 0.7 (n = 1: the draft counts every row)." % mkmin,
        "Per sample: seeds, nh (holes), q_groups[sample, n-1, 0..3] = groups, with one arrangement, skipped (more than dmax "
        "arrangements), solved. Cuts: R2 = %g a, R3 = %g a, dmax = %d, lam = %g eV." % (R2, R3, dmax, cut["lam"])])
    path2 = os.path.join(out, "tls_multi_list_%s_%s.npz" % (a.name, stamp))
    with open(path2 + ".tmp", "wb") as f:
        np.savez_compressed(f, doc=doc, set=a.name, L=L, nw=nw, ncu=ncu, nsamples=ns, seeds=np.array(seeds), nh=np.array(nh),
                            tw_meV=tw, R2=R2, R3=R3, dmax=dmax, q_groups=per["q_cnt"],
                            c_seed=cl[:, 0].astype(np.int32), c_n=n_c, c_eps_eV=cl[:, 2], c_flag=np.ones(cl.shape[0], np.int8),
                            c_submin_eV=cl[:, 3], c_range_a=cl[:, 4], c_nassign=cl[:, 5].astype(np.int8),
                            c_src_wy=wy(src), c_dst_wy=wy(dst), c_move_index=cl[:, 13].astype(np.int8),
                            c_wallquad_eV=cl[:, 14], c_local=cl[:, 15].astype(np.int8),
                            q_seed=ql[:, 0].astype(np.int32), q_n=n_q, q_tw_meV=tw[ql[:, 2].astype(np.int64)],
                            q_E_eV=ql[:, 3], q_d0_eV=ql[:, 4], q_asym_eV=ql[:, 5], q_m=ql[:, 6],
                            q_class_n=(ql[:, 6] > n_q - 0.7).astype(np.int8), q_Y01=ql[:, 7],
                            q_wall=ql[:, 8].astype(np.int32), q_yL=ql[:, 9].astype(np.int32), q_M=ql[:, 10].astype(np.int32),
                            q_dim=ql[:, 11].astype(np.int32), q_sA=ql[:, 12:15].astype(np.int32), q_shift=ql[:, 15:18],
                            q_wA0=ql[:, 18], q_E0_eV=ql[:, 19], q_rho_ptr=ql[:, 20].astype(np.int64), q_dY0=ql[:, 21],
                            q_pa=ql[:, 22], q_mk=ql[:, 23:26].astype(np.float32),
                            q_all_move=(np.where(ql[:, 23:26] >= 0.0, ql[:, 23:26], 9.0).min(1) > mkmin).astype(np.int8),
                            rho01=rho[:, 0], drho=rho[:, 1],
                            qa_seed=qa[:, 0].astype(np.int32), qa_n=qa[:, 1].astype(np.int8), qa_wall=qa[:, 2].astype(np.int32),
                            qa_yL=qa[:, 3].astype(np.int32), qa_M=qa[:, 4].astype(np.int32), qa_E_eV=qa[:, 5:5 + nt].astype(np.float32),
                            qa_m=qa[:, 5 + nt:5 + 2 * nt].astype(np.float32), qa_mkmin=qa[:, 5 + 2 * nt:5 + 3 * nt].astype(np.float32))
    os.replace(path2 + ".tmp", path2)
    # ---- numbers
    def dens(cnt_per_sample, lo, hi):
        w = (hi - lo) * KELVIN
        tot = cnt_per_sample.sum()
        err = cnt_per_sample.std(ddof=1) * np.sqrt(ns) if ns > 1 else float("nan")
        return dict(count=int(tot), density=float(tot / (ncu * w)), error=float(err / (ncu * w)))
    num = dict(set=a.name, stamp=stamp, samples=ns, L=L, ncu=ncu, table=[m for m in meta if m.startswith("table=") or m.startswith("md5=")],
               program=[m for m in meta if m.startswith("stamp=") or m.startswith("core=")],
               cuts=dict(R2_a=R2, R3_a=R3, dmax=dmax, joint_moves_below_K=cut["ECAP_K"], all_joint_moves_binned_below_K=cut["ECAPALL_K"],
                         list_n23_below_K=cut["ELIST_K"],
                         list_n1_below_K=cut["ELIST1_K"], quantum_list_below_K=cut["ELISTQ_K"], lam_eV=cut["lam"], tw_meV=tw.tolist(),
                         class_rule="m > n - 0.7", all_move_rule="moved charge of every hole of the group above %g" % mkmin),
               units="density per eV per Cu; windows in K", windows_K=windows.tolist(),
               checks=dict(joint_formula_against_d_multi_eV=float(np.max(chk)), V_rebuilt_against_file_eV=float(np.nanmax(dV)) if np.isfinite(dV).any() else None,
                           list_rows_lost=np.array(lost).sum(0).tolist(), n1_moves_with_eps_le_0=int(per["c_cnt"][:, 7].sum())),
               seconds_per_sample=dict(classical=float(np.mean(secs, 0)[0]), quantum=float(np.mean(secs, 0)[1])),
               classical={}, quantum={}, convergence={}, groups={})
    kinds = ["all_joint_moves", "pass_rule", "pass_rule_eps_negative", "all_eps_negative", "pass_rule_local"]
    for n in (1, 2, 3):
        num["classical"]["n%d" % n] = {kinds[k]: {"%g-%g" % (windows[v, 0], windows[v, 1]): dens(per["c_win"][:, n - 1, k, v], windows[v, 0], windows[v, 1])
                                                 for v in range(windows.shape[0])} for k in range(5)}
        num["quantum"]["n%d" % n] = {}
        for t in range(tw.size):
            num["quantum"]["n%d" % n]["tw_%g_meV" % tw[t]] = {
                which: {"%g-%g" % (windows[v, 0], windows[v, 1]): dens(per["q_win"][:, n - 1, c, t, v], windows[v, 0], windows[v, 1])
                        for v in range(windows.shape[0])} for c, which in ((0, "all_lowest_pairs"), (1, "class_n"), (2, "all_move"))}
        qc = per["q_cnt"][:, n - 1].sum(0)
        num["groups"]["quantum_n%d" % n] = dict(groups=int(qc[0]), one_arrangement=int(qc[1]), skipped=int(qc[2]), solved=int(qc[3]))
    # ---- numbers of record of the two-level systems, from the listed pairs (double precision):
    # window 0.1 K <= E < min(10 K, 2 t_w); an n-hole system: every hole of the group has moved charge above mkmin;
    # beside it the total moved charge above n - 0.7 and the block shifts (per-hole yes, total no)
    smap = np.full(max(seeds) + 1, -1, np.int64)
    smap[np.array(seeds)] = np.arange(ns)
    si = smap[ql[:, 0].astype(np.int64)]
    nq_ = ql[:, 1].astype(np.int64)
    tq_ = ql[:, 2].astype(np.int64)
    Eq_ = ql[:, 3]
    mkq = ql[:, 23:26]
    allmove = np.where(mkq >= 0.0, mkq, 9.0).min(1) > mkmin
    total = ql[:, 6] > nq_ - 0.7
    num["quantum_record"] = {}
    worst = 0
    for n in (1, 2, 3):
        num["quantum_record"]["n%d" % n] = {}
        for t in range(tw.size):
            hik = min(10.0, 2.0 * tw[t] * 1e-3 / KELVIN)
            base = (nq_ == n) & (tq_ == t) & (Eq_ >= 0.1 * KELVIN)
            rec = base & (Eq_ < hik * KELVIN)
            full = base & (Eq_ < 10.0 * KELVIN)
            if n == 1:
                cls = {"all_lowest_pairs": np.ones(Eq_.size, bool)}
            else:
                cls = {"all_move": allmove, "class_n": total, "block_shift": allmove & ~total}
            entry = {"window_K": [0.1, hik]}
            for name, cm in cls.items():
                entry[name] = dens(np.bincount(si[rec & cm], minlength=ns).astype(float), 0.1, hik)
                entry[name + "_full_window"] = dens(np.bincount(si[full & cm], minlength=ns).astype(float), 0.1, 10.0)
            num["quantum_record"]["n%d" % n]["tw_%g_meV" % tw[t]] = entry
            if n == 1:
                worst = max(worst, abs(entry["all_lowest_pairs_full_window"]["count"] - int(per["q_win"][:, 0, 0, t, 0].sum())))
            else:
                worst = max(worst, abs(entry["class_n_full_window"]["count"] - int(per["q_win"][:, n - 1, 1, t, 0].sum())),
                            abs(entry["all_move_full_window"]["count"] - int(per["q_win"][:, n - 1, 2, t, 0].sum())))
    num["checks"]["list_counts_against_window_counts"] = int(worst)
    cc = per["c_cnt"].sum(0)
    num["groups"]["classical"] = dict(pairs=int(cc[0]), joint2_tried=int(cc[1]), joint2_below_cap=int(cc[2]), triples=int(cc[3]),
                                      joint3_tried=int(cc[4]), joint3_below_cap=int(cc[5]), n1_moves=int(cc[6]),
                                      duplicates_n2=int(cc[8]), duplicates_n3=int(cc[9]), checked_against_d_multi=int(cc[10]))
    conv = per["c_conv"].sum(0)          # [n-1, 0 rule below cap / 1 rule window / 2 local below cap / 3 local window, ceil(range)]
    for n in (2, 3):
        cum = np.cumsum(conv[n - 1], axis=1)
        rmax = min(int(np.ceil(R2 if n == 2 else R3)), conv.shape[2] - 1)
        num["convergence"]["n%d" % n] = dict(range_a=list(range(1, rmax + 1)),
                                             pass_rule_below_cap=[int(cum[0, r]) for r in range(1, rmax + 1)],
                                             pass_rule_0p1_to_10K=[int(cum[1, r]) for r in range(1, rmax + 1)],
                                             local_below_cap=[int(cum[2, r]) for r in range(1, rmax + 1)],
                                             local_0p1_to_10K=[int(cum[3, r]) for r in range(1, rmax + 1)])
    path3 = os.path.join(out, "multi_numbers_%s_%s.json" % (a.name, stamp))
    with open(path3 + ".tmp", "w") as f:
        json.dump(num, f, indent=1)
    os.replace(path3 + ".tmp", path3)
    # ---- print
    print("set %s: %d samples, L = %d; R2 = %g, R3 = %g, dmax = %d" % (a.name, ns, L, R2, R3, dmax))
    print("checks: joint formula against sw_core.d_multi %.1e eV; n = 1 moves with eps <= 0: %d; list rows lost %s" %
          (np.max(chk), int(per["c_cnt"][:, 7].sum()), np.array(lost).sum(0).tolist()))
    print("seconds per sample: classical %.1f, quantum %.1f" % tuple(np.mean(secs, 0)))
    print("classical, 0.1 to 10 K, per eV per Cu (count):")
    for n in (1, 2, 3):
        d = num["classical"]["n%d" % n]
        print("  n = %d: pass the rule %.4f +- %.4f (%d), of them eps < 0: %d, local %.4f +- %.4f (%d); all joint moves %.4f (%d), of them eps < 0: %d" %
              (n, d["pass_rule"]["0.1-10"]["density"], d["pass_rule"]["0.1-10"]["error"], d["pass_rule"]["0.1-10"]["count"],
               d["pass_rule_eps_negative"]["0.1-10"]["count"], d["pass_rule_local"]["0.1-10"]["density"],
               d["pass_rule_local"]["0.1-10"]["error"], d["pass_rule_local"]["0.1-10"]["count"], d["all_joint_moves"]["0.1-10"]["density"],
               d["all_joint_moves"]["0.1-10"]["count"], d["all_eps_negative"]["0.1-10"]["count"]))
    for n in (2, 3):
        c = num["convergence"]["n%d" % n]
        sel = [r for r in (2, 4, 6, 8, 10, 12, 16, 24, 32, 48, 64, 99) if r <= len(c["range_a"])]
        print("  n = %d, cumulative counts between 0.1 and 10 K against the range R (a) = %s: pass the rule %s; local %s" %
              (n, sel, [c["pass_rule_0p1_to_10K"][r - 1] for r in sel], [c["local_0p1_to_10K"][r - 1] for r in sel]))
        print("  n = %d, the same below %g K: pass the rule %s; local %s" %
              (n, cut["ECAP_K"], [c["pass_rule_below_cap"][r - 1] for r in sel], [c["local_below_cap"][r - 1] for r in sel]))
    print("quantum, 0.1 to 10 K, per eV per Cu (count): all lowest pairs | total moved charge m > n - 0.7 | every hole moves (m_k > %g)" % mkmin)
    for n in (1, 2, 3):
        for t in range(tw.size):
            d = num["quantum"]["n%d" % n]["tw_%g_meV" % tw[t]]
            print("  n = %d t_w = %5.1f meV: %.4f +- %.4f (%d) | %.4f +- %.4f (%d) | %.4f +- %.4f (%d)" %
                  (n, tw[t], d["all_lowest_pairs"]["0.1-10"]["density"], d["all_lowest_pairs"]["0.1-10"]["error"],
                   d["all_lowest_pairs"]["0.1-10"]["count"], d["class_n"]["0.1-10"]["density"], d["class_n"]["0.1-10"]["error"],
                   d["class_n"]["0.1-10"]["count"], d["all_move"]["0.1-10"]["density"], d["all_move"]["0.1-10"]["error"],
                   d["all_move"]["0.1-10"]["count"]))
    print("two-level systems of record: 0.1 K <= E < min(10 K, 2 t_w), per eV per Cu (count) | the same in the full window 0.1 to 10 K (with the pile at 2 t_w)")
    for n in (1, 2, 3):
        for t in range(tw.size):
            d = num["quantum_record"]["n%d" % n]["tw_%g_meV" % tw[t]]
            if n == 1:
                a, b = d["all_lowest_pairs"], d["all_lowest_pairs_full_window"]
                print("  n = 1 t_w = %5.1f meV (to %.2f K): %.4f +- %.4f (%d) | %.4f (%d)" % (tw[t], d["window_K"][1], a["density"], a["error"], a["count"], b["density"], b["count"]))
            else:
                a, b = d["all_move"], d["all_move_full_window"]
                print("  n = %d t_w = %5.1f meV (to %.2f K): every hole moves %.4f +- %.4f (%d) | %.4f (%d); total moved charge above %.1f: %d | %d; block shifts: %d | %d" %
                      (n, tw[t], d["window_K"][1], a["density"], a["error"], a["count"], b["density"], b["count"], n - 0.7,
                       d["class_n"]["count"], d["class_n_full_window"]["count"], d["block_shift"]["count"], d["block_shift_full_window"]["count"]))
    print("check: counts from the list against the window counters of the samples, largest difference %d" % worst)
    for n in (1, 2, 3):
        print("  groups n = %d: %s; arrangements per group, log2 bins: %s" % (n, num["groups"]["quantum_n%d" % n], per["q_dimhist"].sum(0)[n - 1].tolist()))
    print("classical groups: %s" % num["groups"]["classical"])
    print("written:\n  %s\n  %s\n  %s" % (path, path2, path3))


if __name__ == "__main__":
    main()
