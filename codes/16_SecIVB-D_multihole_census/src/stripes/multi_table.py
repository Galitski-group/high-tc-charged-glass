#!/usr/bin/env python
"""multi_table.py: tables of the densities of moves and two-level systems of n = 1, 2, 3 holes of single sets.
Reads the files multi_numbers_<SET>_<stamp>.json of multi_merge.py and writes one markdown file and one json file
(rows: quantity, value, error, count, unit, set, source file).

  python multi_table.py --sets WB1=<json> WT1=<json> [WB1m=<json> ...] --labels WB1=switch WT1=Thomas-Fermi --out <stem>

The first set is the main one; every row shows the other sets beside it. Densities: counted between 0.1 and 10 K,
per eV per Cu; error = from the scatter of the per-sample counts.

Inputs    --sets: name and numbers file of each set. --labels: text for each set. --window: one of the windows of the
          numbers files (default 0.1-10).
Outputs   <out>_<stamp>.md and <out>_<stamp>.json. The json stores the file names as given on the command line.
Needs     the Python standard library only.
Authors: see the paper.
"""
import argparse
import json
import os
import time


def cell(d):
    return "%.4f +- %.4f (%d)" % (d["density"], d["error"], d["count"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--labels", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    ap.add_argument("--window", default="0.1-10")
    a = ap.parse_args()
    names = [s.split("=")[0] for s in a.sets]
    files = {s.split("=")[0]: s.split("=", 1)[1] for s in a.sets}
    lab = {s.split("=")[0]: s.split("=", 1)[1] for s in a.labels}
    N = {k: json.load(open(f)) for k, f in files.items()}
    w = a.window
    stamp = time.strftime("%Y%m%d-%H%M%S")
    head = "| quantity | " + " | ".join("%s (%s)" % (k, lab.get(k, k)) for k in names) + " |"
    sep = "|---|" + "---|" * len(names)
    L = []
    rows = []

    def add(q, getter, unit="per eV per Cu"):
        vals = []
        for k in names:
            try:
                d = getter(N[k])
            except KeyError:
                d = None
            if isinstance(d, dict):
                vals.append(cell(d))
                rows.append(dict(quantity=q, value=d["density"], error=d["error"], count=d["count"], unit=unit, set=k,
                                 label=lab.get(k, k), source=files[k]))
            elif d is None:
                vals.append("no record")
            else:
                vals.append(str(d))
                rows.append(dict(quantity=q, value=d, unit=unit, set=k, label=lab.get(k, k), source=files[k]))
        L.append("| %s | %s |" % (q, " | ".join(vals)))

    L.append("# Moves and two-level systems of n = 1, 2, 3 holes in the stripe glass: densities between %s K" % w.replace("-", " and "))
    L.append("")
    L.append("Written " + stamp + " by multi_table.py. Density = count between the two energies / (samples x L^2 x width of the interval in eV), per eV per Cu; "
             "error from the scatter of the per-sample counts; count in brackets. Sets: " +
             "; ".join("%s = %s, %d samples, L = %d, table %s" % (k, lab.get(k, k), N[k]["samples"], N[k]["L"], " ".join(N[k]["table"])) for k in names) + ".")
    L.append("")
    L.append("## 1. Classical moves")
    L.append("")
    L.append(head)
    L.append(sep)
    for n in (1, 2, 3):
        if n == 1:
            add("n = 1, every allowed move", lambda x, n=n: x["classical"]["n1"]["pass_rule"][w])
        else:
            add("n = %d, not a sum of cheaper smaller moves, local (rule holds also without the mutual part of the wall term), NUMBER OF RECORD" % n,
                lambda x, n=n: x["classical"]["n%d" % n]["pass_rule_local"][w])
            add("n = %d, not a sum of cheaper smaller moves, all found within the search range (local plus wall-joined; grows with the range)" % n,
                lambda x, n=n: x["classical"]["n%d" % n]["pass_rule"][w])
        if n > 1:
            add("n = %d, of these with negative energy (count)" % n, lambda x, n=n: x["classical"]["n%d" % n]["pass_rule_eps_negative"][w]["count"], "count")
            add("n = %d, all joint moves (no rule)" % n, lambda x, n=n: x["classical"]["n%d" % n]["all_joint_moves"][w])
    for n in (2, 3):
        add("ratio n = %d to n = 1 (local class)" % n,
            lambda x, n=n: "%.4f" % (x["classical"]["n%d" % n]["pass_rule_local"][w]["density"] / max(x["classical"]["n1"]["pass_rule"][w]["density"], 1e-300)), "ratio")
    L.append("")
    L.append("## 2. Quantum two-level systems (two lowest levels of n neighbouring holes of one wall), by hop")
    L.append("")
    L.append(head)
    L.append(sep)
    tws = N[names[0]]["cuts"]["tw_meV"]
    for n in (1, 2, 3):
        for tw in tws:
            hik = min(10.0, 2.0 * tw * 1e-3 / 8.617333e-5)
            wtxt = "0.1 K to %.2f K" % hik if hik < 10.0 else "0.1 to 10 K"
            R = lambda x, n=n, tw=tw: x["quantum_record"]["n%d" % n]["tw_%g_meV" % tw]
            if n == 1:
                add("n = 1, hop %g meV, lowest pair of every hole, NUMBER OF RECORD (%s)" % (tw, wtxt), lambda x, R=R: R(x)["all_lowest_pairs"])
                if hik < 10.0:
                    add("n = 1, hop %g meV, full window 0.1 to 10 K (with the pile at 2 t_w)" % tw, lambda x, R=R: R(x)["all_lowest_pairs_full_window"])
            else:
                add("n = %d, hop %g meV, every one of the %d holes moves, NUMBER OF RECORD (%s)" % (n, tw, n, wtxt), lambda x, R=R: R(x)["all_move"])
                if hik < 10.0:
                    add("n = %d, hop %g meV, every hole moves, full window 0.1 to 10 K" % (n, tw), lambda x, R=R: R(x)["all_move_full_window"])
                add("n = %d, hop %g meV, total moved charge above %g (earlier column; %s)" % (n, tw, n - 0.7, wtxt), lambda x, R=R: R(x)["class_n"])
                add("n = %d, hop %g meV, block shifts: every hole moves, total moved charge below %g (count; %s)" % (n, tw, n - 0.7, wtxt),
                    lambda x, R=R: R(x)["block_shift"]["count"], "count")
                add("n = %d, hop %g meV, all lowest pairs of the groups of %d holes (count, 0.1 to 10 K; mostly systems of fewer holes seen again)" % (n, tw, n),
                    lambda x, n=n, tw=tw: x["quantum"]["n%d" % n]["tw_%g_meV" % tw]["all_lowest_pairs"][w]["count"], "count")
    L.append("")
    L.append("## 3. Convergence in the range R of the group search (moves that pass the rule, cumulative counts)")
    L.append("")
    for k in names:
        for n in (2, 3):
            c = N[k]["convergence"]["n%d" % n]
            sel = [r for r in (2, 4, 6, 8, 10, 12, 16, 24, 32, 48, 64, 99) if r <= len(c["range_a"])]
            L.append("- %s, n = %d, R (a) = %s: local, between 0.1 and 10 K %s; all passing the rule, between 0.1 and 10 K %s; local below %g K %s; all below %g K %s" %
                     (k, n, sel, [c["local_0p1_to_10K"][r - 1] for r in sel], [c["pass_rule_0p1_to_10K"][r - 1] for r in sel],
                      N[k]["cuts"]["joint_moves_below_K"], [c["local_below_cap"][r - 1] for r in sel],
                      N[k]["cuts"]["joint_moves_below_K"], [c["pass_rule_below_cap"][r - 1] for r in sel]))
            rows.append(dict(quantity="convergence n = %d" % n, set=k, range_a=c["range_a"], local_0p1_10K=c["local_0p1_to_10K"],
                             rule_0p1_10K=c["pass_rule_0p1_to_10K"], local_below_cap=c["local_below_cap"],
                             rule_below_cap=c["pass_rule_below_cap"], source=files[k]))
    L.append("")
    L.append("## 4. Cuts of the program (search limits, not definitions) and checks")
    L.append("")
    L.append("| set | pair range R_2 (a) | triple range R_3 (a) | joint moves tested below (K) | largest quantum group (arrangements) | quantum groups skipped n = 1, 2, 3 | groups with one arrangement n = 1, 2, 3 | joint-move formula against the core routine (eV) | one-hole moves with energy <= 0 |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for k in names:
        x = N[k]
        g = x["groups"]
        L.append("| %s | %g | %g | %g | %d | %s | %s | %.1e | %d |" %
                 (k, x["cuts"]["R2_a"], x["cuts"]["R3_a"], x["cuts"]["joint_moves_below_K"], x["cuts"]["dmax"],
                  ", ".join("%d of %d" % (g["quantum_n%d" % n]["skipped"], g["quantum_n%d" % n]["groups"]) for n in (1, 2, 3)),
                  ", ".join("%d" % g["quantum_n%d" % n]["one_arrangement"] for n in (1, 2, 3)),
                  x["checks"]["joint_formula_against_d_multi_eV"], x["checks"]["n1_moves_with_eps_le_0"]))
    L.append("")
    L.append("Groups: n = 2 every two holes within R_2; n = 3 one hole plus two holes within R_3 of it; quantum: n consecutive holes of one wall "
             "between the two fixed holes that bound them; an n-hole two-level system (number of record): each of the n holes has a moved charge "
             "above 0.5 between the two most localized combinations of the two levels; earlier column: total moved charge m > n - 0.7.")
    md = "%s_%s.md" % (a.out, stamp)
    js = "%s_%s.json" % (a.out, stamp)
    if os.path.exists(md) or os.path.exists(js):
        raise SystemExit("exists: " + md)
    open(md, "w").write("\n".join(L) + "\n")
    json.dump(rows, open(js, "w"), indent=1)
    print("written", md)
    print("written", js)


if __name__ == "__main__":
    main()
