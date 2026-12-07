#!/usr/bin/env python3
"""dos_pool.py: pool the results of dos_moves.py or of dos_hw.py from several blocks of samples of the same model
(for example WB1, seeds 1 to 128, and WB1x, seeds 129 to 1024) into one file of the same format, so that
dos_summary.py and dos_plot.py read it like a single set.

Purpose   Summed: every histogram and window count. Joined along the samples: lowest, counts, cmp_table, sample_ids
          (moves); gap_min_eV, gap_min_loc, scalars, sample_ids (hw). Checked equal in all blocks: L, energy bins,
          windows, hops, table md5, lam. The lists of moves and of two-level systems are NOT joined (size): they stay
          in the files of the blocks, whose names are kept in the key `blocks` (absolute paths of the computer on
          which the program runs).
Inputs    two or more result files of dos_moves.py, or of dos_hw.py.
Outputs   <out npz>. Refuses to overwrite and refuses a seed that occurs twice.
Usage     python3 src/dos_pool.py moves <out npz> <dos_moves npz> <dos_moves npz> ...
          python3 src/dos_pool.py hw    <out npz> <dos_hw npz> <dos_hw npz> ...
Needs     numpy.
Authors: see the paper.
"""
import os
import sys

import numpy as np

SUM_M = ["hist", "win", "ext"]
CAT_M = ["lowest", "counts", "cmp_table", "sample_ids"]
SAME_M = ["edges_K", "win_lo_eV", "win_hi_eV", "L", "nw", "kev", "mdw", "mdy", "mtype", "type_names", "table_md5", "lam_eV", "nu0",
          "Uh_123_across_eV", "Us_nearest_eV", "rext", "elist_eV"]
SUM_H = ["cnt_low", "cnt_two", "cnt_all", "F_low", "win_low", "win_two", "win_all", "size_hist", "gs_off"]
CAT_H = ["gap_min_eV", "gap_min_loc", "scalars", "sample_ids"]
SAME_H = ["edges_K", "win_lo_eV", "win_hi_eV", "L", "nw", "kev", "tw_meV", "table_md5", "lam_eV", "nu0", "elist_eV", "eprod_eV"]


def main():
    kind, out, files = sys.argv[1], sys.argv[2], sys.argv[3:]
    if kind not in ("moves", "hw") or len(files) < 2:
        sys.exit(__doc__)
    if os.path.exists(out):
        sys.exit("refusing to overwrite " + out)
    SUM, CAT, SAME = (SUM_M, CAT_M, SAME_M) if kind == "moves" else (SUM_H, CAT_H, SAME_H)
    Z = [np.load(f) for f in files]
    for key in SAME:
        for z, f in zip(Z[1:], files[1:]):
            a, b = Z[0][key], z[key]
            same = (a.shape == b.shape) and (np.array_equal(a, b) if a.dtype.kind in "USiub" else np.allclose(a, b, rtol=1e-12, atol=0))
            if not same:
                sys.exit("blocks differ in %s: %s" % (key, f))
    res = {key: sum(z[key] for z in Z) for key in SUM}
    for key in CAT:
        res[key] = np.concatenate([z[key] for z in Z], axis=0)
    ids = res["sample_ids"]
    if np.unique(ids).size != ids.size:
        sys.exit("a seed occurs in two blocks")
    for key in SAME:
        res[key] = Z[0][key]
    ns = int(sum(int(z["nsamp"]) for z in Z))
    L = int(Z[0]["L"])
    res.update(nsamp=ns, ncu=ns * L * L, blocks=np.array([os.path.abspath(f) for f in files]),
               block_nsamp=np.array([int(z["nsamp"]) for z in Z]), source="pooled by dos_pool.py",
               table_name=Z[0]["table_name"], prog_md5=np.array([str(z["prog_md5"]) for z in Z]))
    if kind == "moves":
        res.update(check_direct=max(float(z["check_direct"]) for z in Z), check_core=max(float(z["check_core"]) for z in Z),
                   check_core_moves=sum(int(z["check_core_moves"]) for z in Z))
    tmp = out + ".tmp"
    with open(tmp, "wb") as f:
        np.savez_compressed(f, **res)
    os.replace(tmp, out)
    kev = float(res["kev"])
    if kind == "moves":
        w = res["win"][:, 0].sum()
        wd = (float(res["win_hi_eV"][0]) - float(res["win_lo_eV"][0])) * res["ncu"]
        print("pooled %d samples (%s): 20 draft moves between 0.1 and 10 K: %d = %.4f +- %.4f per eV per Cu; lowest move: median %.3g K, "
              "smallest %.3g K" % (ns, "+".join(str(int(z["nsamp"])) for z in Z), w, w / wd, np.sqrt(max(w, 1)) / wd,
                                   np.median(res["lowest"][:, 0]) / kev, res["lowest"][:, 0].min() / kev))
        for z, f in zip(Z, files):
            ww = z["win"][:, 0].sum()
            wdz = (float(z["win_hi_eV"][0]) - float(z["win_lo_eV"][0])) * float(z["ncu"])
            print("   block %s: %d samples, %d = %.4f +- %.4f" % (os.path.basename(f), int(z["nsamp"]), ww, ww / wdz, np.sqrt(max(ww, 1)) / wdz))
    else:
        wd = (float(res["win_hi_eV"][0]) - float(res["win_lo_eV"][0])) * res["ncu"]
        print("pooled %d samples: two-level systems between 0.1 and 10 K per eV per Cu (count): " % ns +
              "; ".join("%g meV: %.4f +- %.4f (%d)" % (tw, n / wd, np.sqrt(max(n, 1)) / wd, n)
                        for tw, n in zip(res["tw_meV"], res["win_low"][:, 0])))
    print("saved", out)


if __name__ == "__main__":
    main()
