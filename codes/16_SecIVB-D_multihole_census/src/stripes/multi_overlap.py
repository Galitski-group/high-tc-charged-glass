#!/usr/bin/env python
"""multi_overlap.py: sums over n and the overlap of the rows of two-level systems of one, two, three holes.
Reads the list files tls_multi_list_<SET>_<stamp>.npz and the numbers files of multi_merge.py.

  python multi_overlap.py --sets WB1q3=<folder> WT1q3=<folder> ... --labels WB1q3="switch, after" ... --out <stem>

A group of n neighbouring holes of one wall is solved with its two neighbouring holes fixed, so a system of two holes
and a system of three holes that share holes are counted in both rows. This script counts, per set and hop, in the
window of record (0.1 K <= E < min(10 K, 2 t_w)), with "system of n holes" = every hole of the group has moved charge
above 0.5:
  three-hole systems that contain a listed two-hole system (both holes of the two-hole system are holes of the three-
  hole group, same sample, wall and hop);  two-hole systems that lie inside a listed three-hole system;
  two-hole systems that contain a listed one-hole system (the hole of a one-hole pair in the window is one of the two);
  three-hole systems that contain a listed one-hole system.
The sum over n of the three rows is an upper bound; (sum) - (systems of two and three holes that contain a smaller
listed system) counts every overlapping cluster of systems at most once and is printed as "sum without the contained ones".

Inputs    --sets: name of each set or block and the folder with its list file and numbers file (the newest of each).
Outputs   <out>_<stamp>.md and <out>_<stamp>.json. The json stores the paths of the files that were read.
Needs     numpy.
Authors: see the paper.
"""
import argparse
import glob
import json
import os
import time

import numpy as np

KELVIN = 8.617333e-5


def newest(folder, pattern):
    f = sorted(glob.glob(os.path.join(folder, pattern)))
    if not f:
        raise SystemExit("no file %s in %s" % (pattern, folder))
    return f[-1]


def holes_of(z, rows):
    """Wall-site keys (seed, wall, y) of the holes of the listed groups, as an integer array [len(rows), 3] (-1 unused)."""
    L = int(z["L"])
    n = z["q_n"][rows].astype(np.int64)
    sA = z["q_sA"][rows].astype(np.int64)
    y = (z["q_yL"][rows].astype(np.int64)[:, None] + 1 + sA) % L
    key = (z["q_seed"][rows].astype(np.int64)[:, None] * 1000 + z["q_wall"][rows].astype(np.int64)[:, None]) * 1000 + y
    key[np.arange(3)[None, :] >= n[:, None]] = -1
    return key


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--labels", nargs="*", default=[])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    names = [s.split("=")[0] for s in a.sets]
    folders = {s.split("=")[0]: s.split("=", 1)[1] for s in a.sets}
    lab = {s.split("=")[0]: s.split("=", 1)[1] for s in a.labels}
    stamp = time.strftime("%Y%m%d-%H%M%S")
    out = {}
    L = ["# Two-level systems of one, two, three holes: sums over n and overlap of the rows", "",
         "Written " + stamp + " by multi_overlap.py. Window of record 0.1 K <= E < min(10 K, 2 t_w); system of n holes = every hole of the "
         "group has moved charge above 0.5; densities per eV per Cu, counts in brackets. A group is solved with its two neighbouring holes "
         "fixed, so systems that share holes appear in more than one row: the sum over n is an upper bound.", ""]
    for k in names:
        fl = newest(folders[k], "tls_multi_list_%s_*.npz" % k)
        fn = [x for x in sorted(glob.glob(os.path.join(folders[k], "multi_numbers_%s_*.json" % k))) if "quantum_record" in json.load(open(x))][-1]
        N = json.load(open(fn))
        z = np.load(fl)
        tws = N["cuts"]["tw_meV"]
        E = z["q_E_eV"]
        qn = z["q_n"]
        am = z["q_all_move"] == 1
        tw = z["q_tw_meV"]
        ncu = int(z["ncu"])
        res = {}
        L += ["## %s (%s), %d samples; list %s; numbers %s" % (k, lab.get(k, k), int(z["nsamples"]), os.path.basename(fl), os.path.basename(fn)), "",
              "| hop (meV) | window to (K) | one hole | two holes | three holes | sum (upper bound) | three-hole systems containing a listed two-hole system | two-hole systems inside a listed three-hole system | two-hole systems containing a listed one-hole system | three-hole systems containing a listed one-hole system | sum without the contained ones |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
        for t in tws:
            hik = min(10.0, 2.0 * t * 1e-3 / KELVIN)
            w = (tw == t) & (E >= 0.1 * KELVIN) & (E < hik * KELVIN)
            r1 = np.flatnonzero(w & (qn == 1))
            r2 = np.flatnonzero(w & (qn == 2) & am)
            r3 = np.flatnonzero(w & (qn == 3) & am)
            h1 = set(holes_of(z, r1)[:, 0].tolist())
            k2 = holes_of(z, r2)
            k3 = holes_of(z, r3)
            pair2 = set(map(tuple, k2[:, :2].tolist()))
            in3 = set()
            for row in k3.tolist():
                in3.add((row[0], row[1]))
                in3.add((row[1], row[2]))
            n3c2 = sum(((row[0], row[1]) in pair2) or ((row[1], row[2]) in pair2) for row in k3.tolist())
            n2in3 = sum(tuple(row[:2]) in in3 for row in k2.tolist())
            n2c1 = sum((row[0] in h1) or (row[1] in h1) for row in k2.tolist())
            n3c1 = sum((row[0] in h1) or (row[1] in h1) or (row[2] in h1) for row in k3.tolist())
            n3c = sum(((row[0], row[1]) in pair2) or ((row[1], row[2]) in pair2) or (row[0] in h1) or (row[1] in h1) or (row[2] in h1) for row in k3.tolist())
            width = (hik - 0.1) * KELVIN * ncu
            R = N["quantum_record"]
            d1 = R["n1"]["tw_%g_meV" % t]["all_lowest_pairs"]
            d2 = R["n2"]["tw_%g_meV" % t]["all_move"]
            d3 = R["n3"]["tw_%g_meV" % t]["all_move"]
            assert d1["count"] == r1.size and d2["count"] == r2.size and d3["count"] == r3.size, "list and numbers file disagree"
            s = d1["density"] + d2["density"] + d3["density"]
            net = (r1.size + r2.size + r3.size - n2c1 - n3c) / width
            res["tw_%g_meV" % t] = dict(window_K=[0.1, hik], one=d1, two=d2, three=d3, sum=s, three_containing_two=int(n3c2),
                                        two_inside_three=int(n2in3), two_containing_one=int(n2c1), three_containing_one=int(n3c1),
                                        three_containing_any_smaller=int(n3c), sum_without_contained=net)
            L.append("| %g | %.2f | %.4f (%d) | %.4f (%d) | %.4f (%d) | %.4f | %d | %d | %d | %d | %.4f |" %
                     (t, hik, d1["density"], d1["count"], d2["density"], d2["count"], d3["density"], d3["count"], s, n3c2, n2in3, n2c1, n3c1, net))
        L.append("")
        out[k] = dict(label=lab.get(k, k), list=fl, numbers=fn, hops=res)
    L += ["## Sums side by side (per eV per Cu; hops " + ", ".join("%g" % t for t in tws) + " meV)", "",
          "| set | sum of one, two, three holes (upper bound) | sum without the systems that contain a smaller listed one | one hole alone |", "|---|---|---|---|"]
    for k in names:
        h = out[k]["hops"]
        L.append("| %s (%s) | %s | %s | %s |" % (k, lab.get(k, k), ", ".join("%.4f" % h["tw_%g_meV" % t]["sum"] for t in tws),
                                               ", ".join("%.4f" % h["tw_%g_meV" % t]["sum_without_contained"] for t in tws),
                                               ", ".join("%.4f" % h["tw_%g_meV" % t]["one"]["density"] for t in tws)))
    L.append("")
    md = "%s_%s.md" % (a.out, stamp)
    if os.path.exists(md):
        raise SystemExit("exists: " + md)
    open(md, "w").write("\n".join(L) + "\n")
    json.dump(out, open("%s_%s.json" % (a.out, stamp), "w"), indent=1)
    print("\n".join(L[-(len(names) + 4):]))
    print("written", md)


if __name__ == "__main__":
    main()
