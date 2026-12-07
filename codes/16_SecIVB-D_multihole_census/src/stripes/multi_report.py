#!/usr/bin/env python
"""multi_report.py: one report for several stripe sets, before and after the further quench.
For every base set S it reads S/multi3 and Sq3/multi3 (numbers files of multi_merge.py that hold the
block quantum_record) and the further-quenched states Sq3/sNNNN.npz (record of the applied moves).

  python multi_report.py --results <results folder> --sets WB1 WT1 WB1m ... --labels WB1=switch ... --out <stem>

Tables: classical moves between 0.1 and 10 K (one hole; two and three holes, local class); the further quench (moves
applied per sample); two-level systems of record (0.1 K <= E < min(10 K, 2 t_w); a system of n holes: every hole of the
group has moved charge above 0.5) with the sum over n; convergence in the range; cuts and checks.
Densities per eV per Cu; counts in brackets; errors from the scatter of the per-sample counts.

Inputs    --results: the folder that holds the set folders. --sets: names of the base sets. --labels: text for each set.
Outputs   <out>_<stamp>.md and <out>_<stamp>.json. The json stores the paths of the numbers files that were read.
Needs     numpy.
In comments and output strings of this file the word "draft" means the paper.
Authors: see the paper.
"""
import argparse
import glob
import json
import os
import time

import numpy as np

KELVIN = 8.617333e-5


def numbers(folder, name):
    fs = [x for x in sorted(glob.glob(os.path.join(folder, "multi_numbers_%s_*.json" % name))) if "quantum_record" in json.load(open(x))]
    if not fs:
        return None, None
    return json.load(open(fs[-1])), fs[-1]


def g(d, err=True):
    return ("%.4f +- %.4f (%d)" if err else "%.4f (%d)") % ((d["density"], d["error"], d["count"]) if err else (d["density"], d["count"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--labels", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    lab = {s.split("=")[0]: s.split("=", 1)[1] for s in a.labels}
    stamp = time.strftime("%Y%m%d-%H%M%S")
    D = {}
    for S in a.sets:
        Nb, fb = numbers(os.path.join(a.results, S, "multi3"), S)
        Na, fa = numbers(os.path.join(a.results, S + "q3", "multi3"), S + "q3")
        if Nb is None or Na is None:
            print("set %s: numbers missing, left out" % S)
            continue
        q = dict(na=[], nby=[], moved=[], dE=[], chk=[], passes=[], allE=[])
        for f in sorted(glob.glob(os.path.join(a.results, S + "q3", "s[0-9][0-9][0-9][0-9].npz"))):
            z = np.load(f)
            ap_ = z["q3_applied"]
            q["na"].append(ap_.shape[0])
            q["nby"].append([(ap_[:, 1] == n).sum() for n in (1, 2, 3)])
            q["moved"].append(int(z["q3_moved"]))
            q["dE"].append(float(z["q3_E_after"] - z["q3_E_before"]))
            q["chk"].append(abs(float(z["q3_check"])))
            q["passes"].append(int(z["q3_passes"]))
            q["allE"].append(ap_[:, 2])
            nh = z["pos"].size
        q = {k: (np.concatenate(v) if k == "allE" else np.array(v)) for k, v in q.items()}
        D[S] = dict(before=Nb, after=Na, fb=fb, fa=fa, q=q, nh=nh)
    sets = [S for S in a.sets if S in D]
    tws = D[sets[0]]["after"]["cuts"]["tw_meV"]
    L = ["# Stripe glass: moves and two-level systems of one, two and three holes, all sets, before and after the further quench", "",
         "Written " + stamp + " by multi_report.py. 128 samples per set, L = 200. Densities per eV per Cu; counts in brackets; errors from the "
         "scatter of the per-sample counts. \"Before\": state of the draft's procedure (quenched against one-hole moves only). \"After\": the same "
         "state quenched further until no move of one, two or three holes lowers the energy (numbers of record).", "",
         "Sets: " + "; ".join("%s = %s" % (S, lab.get(S, S)) for S in sets) + ".", "",
         "## 1. Classical moves between 0.1 and 10 K (two and three holes: local class, the number of record)", "",
         "| set | one hole, before | one hole, after | two holes, before | two holes, after | three holes, before | three holes, after | negative two-, three-hole moves before (count) | wall-joined rest after, two and three holes (count) |",
         "|---|---|---|---|---|---|---|---|---|"]
    rows = []
    for S in sets:
        b, af = D[S]["before"]["classical"], D[S]["after"]["classical"]
        w = "0.1-10"
        L.append("| %s (%s) | %s | %s | %s | %s | %s | %s | %d, %d | %d, %d |" % (
            S, lab.get(S, S), g(b["n1"]["pass_rule"][w]), g(af["n1"]["pass_rule"][w]), g(b["n2"]["pass_rule_local"][w]), g(af["n2"]["pass_rule_local"][w]),
            g(b["n3"]["pass_rule_local"][w]), g(af["n3"]["pass_rule_local"][w]), b["n2"]["pass_rule_eps_negative"][w]["count"],
            b["n3"]["pass_rule_eps_negative"][w]["count"], af["n2"]["pass_rule"][w]["count"] - af["n2"]["pass_rule_local"][w]["count"],
            af["n3"]["pass_rule"][w]["count"] - af["n3"]["pass_rule_local"][w]["count"]))
        for st_, N in (("before", b), ("after", af)):
            for n, k in ((1, "pass_rule"), (2, "pass_rule_local"), (3, "pass_rule_local")):
                rows.append(dict(set=S, label=lab.get(S, S), state=st_, quantity="classical moves of %d hole(s), 0.1 to 10 K" % n, unit="per eV per Cu",
                                 value=N["n%d" % n][k][w]["density"], error=N["n%d" % n][k][w]["error"], count=N["n%d" % n][k][w]["count"],
                                 source=D[S]["fb" if st_ == "before" else "fa"]))
    L += ["", "After the further quench no set has a move of one, two or three holes with negative energy (counts of all joint moves with negative energy: " +
          ", ".join("%s %d" % (S, sum(D[S]["after"]["classical"]["n%d" % n]["all_eps_negative"]["0.1-10"]["count"] for n in (2, 3))) for S in sets) + ").", "",
          "Ratios after the further quench, two holes to one hole and three holes to one hole: " +
          "; ".join("%s %.3f, %.3f" % (S, D[S]["after"]["classical"]["n2"]["pass_rule_local"]["0.1-10"]["density"] / D[S]["after"]["classical"]["n1"]["pass_rule"]["0.1-10"]["density"],
                                       D[S]["after"]["classical"]["n3"]["pass_rule_local"]["0.1-10"]["density"] / D[S]["after"]["classical"]["n1"]["pass_rule"]["0.1-10"]["density"]) for S in sets) + ".", "",
          "## 2. The further quench (per sample, mean over the samples; range in brackets)", "",
          "| set | moves applied | of one, two, three holes | holes whose site changed | energy lowered (meV) | applied move, median (K) | complete lists (last one empty) | change of the one-hole density | energy bookkeeping, largest error (eV) |",
          "|---|---|---|---|---|---|---|---|---|"]
    for S in sets:
        q = D[S]["q"]
        b1 = D[S]["before"]["classical"]["n1"]["pass_rule"]["0.1-10"]["density"]
        a1 = D[S]["after"]["classical"]["n1"]["pass_rule"]["0.1-10"]["density"]
        L.append("| %s | %.1f (%d to %d) | %.2f, %.2f, %.2f | %.1f of %d, %.2f percent | %.1f (%.1f to %.1f) | %.1f | %.2f (largest %d) | %+.1f percent | %.1e |" % (
            S, q["na"].mean(), q["na"].min(), q["na"].max(), q["nby"][:, 0].mean(), q["nby"][:, 1].mean(), q["nby"][:, 2].mean(), q["moved"].mean(), D[S]["nh"],
            100.0 * q["moved"].mean() / D[S]["nh"], -1e3 * q["dE"].mean(), -1e3 * q["dE"].max(), -1e3 * q["dE"].min(), -np.median(q["allE"]) / KELVIN,
            q["passes"].mean(), q["passes"].max(), 100.0 * (a1 / b1 - 1.0), q["chk"].max()))
    L += ["", "## 3. Two-level systems of record AFTER the further quench: 0.1 K <= E < min(10 K, 2 t_w), hops " + ", ".join("%g" % t for t in tws) + " meV", "",
          "A system of n holes: every one of the n neighbouring holes of the group has a moved charge above 0.5 between the two well states. "
          "A group is solved with its two neighbouring holes fixed, so the rows overlap where systems share holes: the sum is an upper bound "
          "(overlap counted for WB1q3 and WT1q3: below 1 percent and 5 to 7 percent).", "",
          "| set | holes | " + " | ".join("%g meV" % t for t in tws) + " |", "|---|---|" + "---|" * len(tws)]
    for which, title in (("after", None), ("before", "## 4. The same BEFORE the further quench")):
        if title:
            L += ["", title, "", "| set | holes | " + " | ".join("%g meV" % t for t in tws) + " |", "|---|---|" + "---|" * len(tws)]
        for S in sets:
            R = D[S][which]["quantum_record"]
            one = [R["n1"]["tw_%g_meV" % t]["all_lowest_pairs"] for t in tws]
            two = [R["n2"]["tw_%g_meV" % t]["all_move"] for t in tws]
            thr = [R["n3"]["tw_%g_meV" % t]["all_move"] for t in tws]
            L.append("| %s | one | %s |" % (S, " | ".join(g(d, False) for d in one)))
            L.append("| %s | two | %s |" % (S, " | ".join(g(d, False) for d in two)))
            L.append("| %s | three | %s |" % (S, " | ".join(g(d, False) for d in thr)))
            L.append("| %s | sum | %s |" % (S, " | ".join("%.4f" % (x["density"] + y["density"] + z_["density"]) for x, y, z_ in zip(one, two, thr))))
            L.append("| %s | block shifts among two, three (count) | %s |" % (S, " | ".join("%d, %d" % (R["n2"]["tw_%g_meV" % t]["block_shift"]["count"], R["n3"]["tw_%g_meV" % t]["block_shift"]["count"]) for t in tws)))
            for n, dd in ((1, one), (2, two), (3, thr)):
                for t, d in zip(tws, dd):
                    rows.append(dict(set=S, label=lab.get(S, S), state=which, quantity="two-level systems of %d hole(s), hop %g meV, 0.1 K to min(10 K, 2 t_w)" % (n, t),
                                     unit="per eV per Cu", value=d["density"], error=d["error"], count=d["count"], source=D[S]["fb" if which == "before" else "fa"]))
    L += ["", "## 5. Convergence in the range R of the group search, after the further quench (local class, counts between 0.1 and 10 K, cumulative)", "",
          "| set | two holes, R = 4, 6, 8, 10, 12, 16, 32, 99 a | three holes, R = 4, 6, 8, 10, 12 a |", "|---|---|---|"]
    for S in sets:
        c2 = D[S]["after"]["convergence"]["n2"]["local_0p1_to_10K"]
        c3 = D[S]["after"]["convergence"]["n3"]["local_0p1_to_10K"]
        L.append("| %s | %s | %s |" % (S, ", ".join("%d" % c2[r - 1] for r in (4, 6, 8, 10, 12, 16, 32, 99) if r <= len(c2)), ", ".join("%d" % c3[r - 1] for r in (4, 6, 8, 10, 12) if r <= len(c3))))
    L += ["", "## 6. Cuts and checks", "",
          "| set | pair range, triple range (a) | three-hole quantum groups skipped (more than 1500 arrangements), before; after | joint-move formula against the core routine (eV) | list counts against sample counters | table (md5) |",
          "|---|---|---|---|---|---|"]
    for S in sets:
        b, af = D[S]["before"], D[S]["after"]
        L.append("| %s | %g, %g | %d of %d; %d of %d | %.1e | %d, %d | %s |" % (
            S, af["cuts"]["R2_a"], af["cuts"]["R3_a"], b["groups"]["quantum_n3"]["skipped"], b["groups"]["quantum_n3"]["groups"], af["groups"]["quantum_n3"]["skipped"],
            af["groups"]["quantum_n3"]["groups"], max(b["checks"]["joint_formula_against_d_multi_eV"], af["checks"]["joint_formula_against_d_multi_eV"]),
            b["checks"]["list_counts_against_window_counts"], af["checks"]["list_counts_against_window_counts"], [m for m in af["table"] if m.startswith("md5=")][0][4:12]))
    L += ["", "Files: " + "; ".join("%s: %s, %s" % (S, os.path.relpath(D[S]["fb"], a.results), os.path.relpath(D[S]["fa"], a.results)) for S in sets) + " (under the results folder).", ""]
    md = "%s_%s.md" % (a.out, stamp)
    if os.path.exists(md):
        raise SystemExit("exists: " + md)
    open(md, "w").write("\n".join(L) + "\n")
    json.dump(rows, open("%s_%s.json" % (a.out, stamp), "w"), indent=1)
    print("written", md)


if __name__ == "__main__":
    main()
