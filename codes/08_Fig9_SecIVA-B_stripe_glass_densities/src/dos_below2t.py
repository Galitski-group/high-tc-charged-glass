#!/usr/bin/env python3
"""dos_below2t.py: two-level systems of Eq. (Hw) counted below the dimer splitting 2 t_w, and by the number of hops.

Purpose
    A hole with two neighbouring free sites of nearly equal classical energy has the splitting
    E = sqrt(eps^2 + (2 t_w)^2) >= 2 t_w, so the count in a fixed window 0.1 to 10 K jumps when 2 t_w enters the
    window (2 t_w = 6.96 K at 0.3 meV, 23.2 K at 1 meV). This script counts, from the lists tls_list_*.npz, for
    every hop t_w:
        n_win      rows with 0.1 K <= E < 10 K                          (the count of dos_hw.py, as a check)
        n_below    rows with 0.1 K <= E < min(10 K, 2 t_w)              and the density over that interval
        by hops    the rows of n_win with hops = 1 (the two states one site apart), hops = 2, hops >= 3
        two_site   the rows of n_win with the flag two_site
    Density = count / (interval in eV x Cu sites of all samples); error sqrt(N).
Inputs    the list files tls_list_*.npz of dos_hw.py. A set made of several blocks of samples (for example WB1 and
          WB1x): give its list files separated by commas; the counts and the Cu sites are summed.
Outputs   dos_below2t_<stamp>.md and .json in the folder --out (and --report when given); refuses to overwrite.
Usage     python3 src/dos_below2t.py <stamp> --out <folder> [--report <folder>] --set <label> <tls_list npz> [--set ...]
          A few seconds per set.
Needs     numpy.
Authors: see the paper.
"""
import argparse
import json
import os
import sys

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stamp")
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", default="")
    ap.add_argument("--set", action="append", nargs=2, metavar=("LABEL", "TLSLIST"), required=True)
    a = ap.parse_args()
    res = {}
    CNT = ["n_win", "n_below", "hops1", "hops2", "hops3plus", "two_site", "below_hops1", "below_hops2", "below_hops3plus"]
    for label, paths in a.set:
        out, ncu, nsamp, tws0, kev0 = {}, 0.0, 0, None, None
        for path in paths.split(","):
            Z = np.load(path)
            li, lf = Z["li"], Z["lf"]
            kev = float(Z["kev"])
            tws = Z["tw_meV"].tolist()
            if tws0 is None:
                tws0, kev0 = tws, kev
            elif tws != tws0 or kev != kev0:
                sys.exit("blocks of %s differ in the hops or in the kelvin conversion" % label)
            ncu += float(Z["ncu"])
            nsamp += int(Z["nsamp"])
            E = lf[:, 0] / kev
            for t, tw in enumerate(tws):
                m = li[:, 3] == t
                e, hops, two = E[m], li[m, 7], li[m, 8]
                w = (e >= 0.1) & (e < 10.0)
                top = min(10.0, 2.0 * tw * 1e-3 / kev) if tw > 0 else 10.0
                b = (e >= 0.1) & (e < top)
                c = dict(n_win=int(w.sum()), n_below=int(b.sum()), hops1=int((w & (hops == 1)).sum()), hops2=int((w & (hops == 2)).sum()),
                         hops3plus=int((w & (hops >= 3)).sum()), two_site=int((w & (two == 1)).sum()),
                         below_hops1=int((b & (hops == 1)).sum()), below_hops2=int((b & (hops == 2)).sum()),
                         below_hops3plus=int((b & (hops >= 3)).sum()))
                o = out.setdefault("%g" % tw, dict(top_K=top, **{q: 0 for q in CNT}))
                for q in CNT:
                    o[q] += c[q]
        for tw_, o in out.items():
            wd = (o["top_K"] - 0.1) * kev0 * ncu
            wd10 = 9.9 * kev0 * ncu
            o["density_below"] = o["n_below"] / wd
            o["error_below"] = np.sqrt(max(o["n_below"], 1)) / wd
            o["density_win"] = o["n_win"] / wd10
            o["error_win"] = np.sqrt(max(o["n_win"], 1)) / wd10
        res[label] = dict(file=paths, samples=nsamp, ncu=ncu, hops=out)
        print("read", label, nsamp, "samples")
    L = ["# Stripe glass: two-level systems of Eq. (Hw) below the dimer splitting 2 t_w, and by number of hops (%s)" % a.stamp, "",
         "Per eV per Cu; counts in brackets; errors sqrt(N). Interval: 0.1 K <= E < min(10 K, 2 t_w); 2 t_w = 6.96 K at 0.3 meV and above "
         "10 K for every larger hop (there the interval is the usual 0.1 to 10 K). Hops = distance in sites between the sites of largest "
         "weight of the two rotated states. Computed from the lists tls_list_*.npz.", ""]
    tw_show = ["0.3", "1", "3", "10", "30", "61"]
    L.append("## Density below 2 t_w")
    L.append("")
    L.append("| set | " + " | ".join("t_w = %s meV" % t for t in tw_show) + " |")
    L.append("|---|" + "---|" * len(tw_show))
    for label, r in res.items():
        L.append("| %s (%d samples) | " % (label, r["samples"]) +
                 " | ".join("%.4f +- %.4f (%d)" % (r["hops"][t]["density_below"], r["hops"][t]["error_below"], r["hops"][t]["n_below"])
                            if t in r["hops"] else "not run" for t in tw_show) + " |")
    L.append("")
    L.append("## The same in the full window 0.1 to 10 K (with the pile at 2 t_w)")
    L.append("")
    L.append("| set | " + " | ".join("t_w = %s meV" % t for t in tw_show) + " |")
    L.append("|---|" + "---|" * len(tw_show))
    for label, r in res.items():
        L.append("| %s (%d samples) | " % (label, r["samples"]) +
                 " | ".join("%.4f +- %.4f (%d)" % (r["hops"][t]["density_win"], r["hops"][t]["error_win"], r["hops"][t]["n_win"])
                            if t in r["hops"] else "not run" for t in tw_show) + " |")
    L.append("")
    L.append("## Count between 0.1 and 10 K by number of hops: one site / two sites / three or more (in brackets: below 2 t_w)")
    L.append("")
    L.append("| set | " + " | ".join("t_w = %s meV" % t for t in ["0"] + tw_show) + " |")
    L.append("|---|" + "---|" * (len(tw_show) + 1))
    for label, r in res.items():
        L.append("| %s | " % label + " | ".join(
            "%d / %d / %d (%d / %d / %d)" % (r["hops"][t]["hops1"], r["hops"][t]["hops2"], r["hops"][t]["hops3plus"], r["hops"][t]["below_hops1"],
                                             r["hops"][t]["below_hops2"], r["hops"][t]["below_hops3plus"]) if t in r["hops"] else "not run"
            for t in ["0"] + tw_show) + " |")
    L.append("")
    L.append("Files: " + "; ".join("%s: %s" % (k, ", ".join(os.path.basename(x) for x in v["file"].split(","))) for k, v in res.items()))
    txt = "\n".join(L) + "\n"
    for folder in [a.out] + ([a.report] if a.report else []):
        os.makedirs(folder, exist_ok=True)
        for ext, body in ((".md", txt), (".json", json.dumps(res, indent=1))):
            p = os.path.join(folder, "dos_below2t_%s%s" % (a.stamp, ext))
            if os.path.exists(p):
                sys.exit("refusing to overwrite " + p)
            with open(p, "w") as f:
                f.write(body)
            print("wrote", p)
    print(txt)


if __name__ == "__main__":
    main()
