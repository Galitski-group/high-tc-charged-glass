#!/usr/bin/env python
"""multi_pool.py: pools the numbers files of several blocks of samples of one potential.

  python multi_pool.py --pools "WB1=<json> <json> ..." "WT1=<json> ..." --labels WB1=switch WT1=Thomas-Fermi --out <stem>

Each json is a numbers file of multi_merge.py (with the block quantum_record) for a block of samples of the same set
after the further quench. Pooling as for the one-hole lists: counts added, density = count / (Cu sites of all blocks x
width of the window in eV), error = sqrt(count) / the same denominator. Output: markdown and json (one row per number).
Rows: classical moves 0.1 to 10 K (one hole; two and three holes local; wall-joined rest), two-level systems of record
(0.1 K <= E < min(10 K, 2 t_w)): one hole; two and three holes with every hole moving; by total moved charge; block
shifts; the sum over one, two, three holes (upper bound: the rows overlap where systems share holes).

Inputs    --pools: for each pool a name and the numbers files of its blocks. --labels: text for each pool.
Outputs   <out>_<stamp>.md and <out>_<stamp>.json. The json stores the file names of the blocks as given on the
          command line (key files).
Needs     the Python standard library only.
Authors: see the paper.
"""
import argparse
import json
import math
import os
import time

KELVIN = 8.617333e-5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pools", nargs="+", required=True)
    ap.add_argument("--labels", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    lab = {s.split("=")[0]: s.split("=", 1)[1] for s in a.labels}
    stamp = time.strftime("%Y%m%d-%H%M%S")
    P = {}
    for p in a.pools:
        name, files = p.split("=", 1)
        Ns = [json.load(open(f)) for f in files.split()]
        seeds = sum(N["samples"] for N in Ns)
        ncu = sum(N["ncu"] for N in Ns)
        tws = Ns[0]["cuts"]["tw_meV"]
        for N in Ns:
            if N["cuts"]["tw_meV"] != tws or N["cuts"]["R2_a"] != Ns[0]["cuts"]["R2_a"] or N["cuts"]["R3_a"] != Ns[0]["cuts"]["R3_a"] or N["table"] != Ns[0]["table"]:
                raise SystemExit("blocks of %s differ in table or cuts" % name)

        def pool(get, lo, hi):
            c = sum(get(N)["count"] for N in Ns)
            w = (hi - lo) * KELVIN * ncu
            return dict(count=int(c), density=c / w, error=math.sqrt(c) / w)

        cl = {}
        for n, k in ((1, "pass_rule"), (2, "pass_rule_local"), (3, "pass_rule_local"), (2, "pass_rule"), (3, "pass_rule"), (2, "pass_rule_eps_negative"), (3, "pass_rule_eps_negative")):
            cl["n%d_%s" % (n, k)] = pool(lambda N, n=n, k=k: N["classical"]["n%d" % n][k]["0.1-10"], 0.1, 10.0)
        q = {}
        for t in tws:
            hik = min(10.0, 2.0 * t * 1e-3 / KELVIN)
            e = dict(window_K=[0.1, hik])
            e["one"] = pool(lambda N, t=t: N["quantum_record"]["n1"]["tw_%g_meV" % t]["all_lowest_pairs"], 0.1, hik)
            e["one_full_window"] = pool(lambda N, t=t: N["quantum_record"]["n1"]["tw_%g_meV" % t]["all_lowest_pairs_full_window"], 0.1, 10.0)
            for n, nm in ((2, "two"), (3, "three")):
                for k, kk in (("all_move", ""), ("class_n", "_total_rule"), ("block_shift", "_block_shifts")):
                    e[nm + kk] = pool(lambda N, t=t, n=n, k=k: N["quantum_record"]["n%d" % n]["tw_%g_meV" % t][k], 0.1, hik)
            e["sum"] = e["one"]["density"] + e["two"]["density"] + e["three"]["density"]
            e["sum_error"] = math.sqrt(e["one"]["error"] ** 2 + e["two"]["error"] ** 2 + e["three"]["error"] ** 2)
            q["tw_%g_meV" % t] = e
        skipped = sum(N["groups"]["quantum_n3"]["skipped"] for N in Ns)
        groups = sum(N["groups"]["quantum_n3"]["groups"] for N in Ns)
        P[name] = dict(label=lab.get(name, name), samples=seeds, ncu=ncu, blocks=len(Ns), files=files.split(), table=Ns[0]["table"], cuts=Ns[0]["cuts"],
                       classical=cl, quantum=q, skipped_three_hole_groups=[int(skipped), int(groups)],
                       checks=dict(formula=max(N["checks"]["joint_formula_against_d_multi_eV"] for N in Ns),
                                   lists=max(N["checks"]["list_counts_against_window_counts"] for N in Ns),
                                   negative_left=sum(N["classical"]["n%d" % n]["all_eps_negative"]["0.1-10"]["count"] for N in Ns for n in (2, 3))))
    names = list(P)
    tws = P[names[0]]["cuts"]["tw_meV"]
    g = lambda d: "%.4f +- %.4f (%d)" % (d["density"], d["error"], d["count"])
    L = ["# Stripe glass after the further quench: moves and two-level systems of one, two, three holes, pooled samples", "",
         "Written " + stamp + " by multi_pool.py. State of record: quenched further until no move of one, two or three holes lowers the energy. "
         "Pooling: counts added over the blocks; density = count / (Cu sites x width of the window in eV), per eV per Cu; error = sqrt(count) over the same denominator; counts in brackets.", "",
         "Sets: " + "; ".join("%s = %s, %d samples in %d blocks, %d Cu sites" % (k, P[k]["label"], P[k]["samples"], P[k]["blocks"], P[k]["ncu"]) for k in names) + ".", "",
         "## 1. Classical moves between 0.1 and 10 K", "", "| quantity | " + " | ".join("%s (%s)" % (k, P[k]["label"]) for k in names) + " |", "|---|" + "---|" * len(names)]
    for key, title in (("n1_pass_rule", "one hole"), ("n2_pass_rule_local", "two holes, local (number of record)"), ("n3_pass_rule_local", "three holes, local (number of record)")):
        L.append("| %s | %s |" % (title, " | ".join(g(P[k]["classical"][key]) for k in names)))
    L.append("| wall-joined rest, two and three holes (count) | %s |" % " | ".join("%d, %d" % (P[k]["classical"]["n2_pass_rule"]["count"] - P[k]["classical"]["n2_pass_rule_local"]["count"],
                                                                                                 P[k]["classical"]["n3_pass_rule"]["count"] - P[k]["classical"]["n3_pass_rule_local"]["count"]) for k in names))
    L.append("| moves of two or three holes with negative energy left (count) | %s |" % " | ".join("%d" % P[k]["checks"]["negative_left"] for k in names))
    L += ["", "## 2. Two-level systems of record: 0.1 K <= E < min(10 K, 2 t_w)", "",
          "A system of n holes: every one of the n neighbouring holes of the group has a moved charge above 0.5 between the two well states. The rows of one, two and "
          "three holes overlap where systems share holes (a group is solved with its two neighbours fixed): the sum is an upper bound.", ""]
    for k in names:
        L += ["### %s (%s), %d samples" % (k, P[k]["label"], P[k]["samples"]), "", "| holes | " + " | ".join("%g meV" % t for t in tws) + " |", "|---|" + "---|" * len(tws)]
        Q = P[k]["quantum"]
        for key, title in (("one", "one"), ("two", "two, every hole moves"), ("three", "three, every hole moves")):
            L.append("| %s | %s |" % (title, " | ".join(g(Q["tw_%g_meV" % t][key]) for t in tws)))
        L.append("| sum of one, two, three | %s |" % " | ".join("%.4f +- %.4f" % (Q["tw_%g_meV" % t]["sum"], Q["tw_%g_meV" % t]["sum_error"]) for t in tws))
        L.append("| two, by total moved charge above 1.3 (count) | %s |" % " | ".join("%d" % Q["tw_%g_meV" % t]["two_total_rule"]["count"] for t in tws))
        L.append("| three, by total moved charge above 2.3 (count) | %s |" % " | ".join("%d" % Q["tw_%g_meV" % t]["three_total_rule"]["count"] for t in tws))
        L.append("| block shifts among two, among three (count) | %s |" % " | ".join("%d, %d" % (Q["tw_%g_meV" % t]["two_block_shifts"]["count"], Q["tw_%g_meV" % t]["three_block_shifts"]["count"]) for t in tws))
        L.append("| one hole in the full window 0.1 to 10 K, with the pile at 2 t_w (count) | %s |" % " | ".join("%d" % Q["tw_%g_meV" % t]["one_full_window"]["count"] for t in tws))
        L.append("")
    if len(names) >= 2:
        A, B = names[0], names[1]
        L += ["## 3. Ratio %s to %s" % (A, B), "", "| row | " + " | ".join("%g meV" % t for t in tws) + " |", "|---|" + "---|" * len(tws)]
        for key, title in (("one", "one hole"), ("two", "two holes"), ("three", "three holes")):
            L.append("| %s | %s |" % (title, " | ".join(("%.3f" % (P[A]["quantum"]["tw_%g_meV" % t][key]["density"] / P[B]["quantum"]["tw_%g_meV" % t][key]["density"])) if P[B]["quantum"]["tw_%g_meV" % t][key]["count"] else "no count" for t in tws)))
        L.append("| sum | %s |" % " | ".join("%.3f" % (P[A]["quantum"]["tw_%g_meV" % t]["sum"] / P[B]["quantum"]["tw_%g_meV" % t]["sum"]) if P[B]["quantum"]["tw_%g_meV" % t]["sum"] > 0 else "no count" for t in tws))
        L.append("")
    L += ["## 4. Cuts and checks", "", "| set | pair range, triple range (a) | three-hole quantum groups skipped | joint-move formula against the core routine (eV) | list counts against sample counters | blocks |", "|---|---|---|---|---|---|"]
    for k in names:
        L.append("| %s | %g, %g | %d of %d | %.1e | %d | %s |" % (k, P[k]["cuts"]["R2_a"], P[k]["cuts"]["R3_a"], P[k]["skipped_three_hole_groups"][0], P[k]["skipped_three_hole_groups"][1],
                                                                P[k]["checks"]["formula"], P[k]["checks"]["lists"], ", ".join(os.path.basename(f) for f in P[k]["files"])))
    md = "%s_%s.md" % (a.out, stamp)
    if os.path.exists(md):
        raise SystemExit("exists: " + md)
    open(md, "w").write("\n".join(L) + "\n")
    json.dump(P, open("%s_%s.json" % (a.out, stamp), "w"), indent=1)
    print("written", md)


if __name__ == "__main__":
    main()
