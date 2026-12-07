#!/usr/bin/env python3
"""Spread of the tunnel splittings d_0 of the two-level systems of one, two and three holes
in the stripe glass and in the loop glass.

Reads the stored lists of the census of two-level systems (no glass is annealed, no system is solved here).

Definitions used (k_B = 1, energies in kelvin; 1 eV = 1/KB K):
  system of n holes   the two lowest levels of a group of n holes that hop with amplitude t_w in the
                      frozen potential of all other charges, in which every one of the n holes moves more
                      than 0.5 of a charge between the two well states.  Stripe glass, n = 1: every listed
                      pair (the census of record counts every row; the count with the 0.5 rule is printed
                      beside it).
  E                   splitting of the two levels
  d_0                 tunnel splitting, d_0 = 2 E sqrt(p_a p_b), p_a, p_b the weights of the lower level on
                      the two well states (column d0 of the lists)
  listed system       a system present in the stored list.  Stripe lists hold E < 100 K.  The loop lists
                      hold every solved group.
  p(T)                share of the listed systems of a class per unit of natural ln d_0 at d_0 = T:
                      (number with T/sqrt(10) <= d_0 < T sqrt(10)) / (number listed) / ln 10
  alpha(T)            pi^2 times p(T) of all classes together (classes weighted by their number of systems)
  L_d                 1 / p(T)

Usage:
  tunnel_splitting_spread.py <stripes results folder> <loops multi folder> <output folder> [--only SET]

  <stripes results folder> holds WB1q3/multi3, WB1xq3/multi3, WT1q3/multi3, WT1xq3/multi3 with the files
      tls_multi_list_<set>_<stamp>.npz
  <loops multi folder> holds LB2, LB2q1, LB2q2, LB2q3, LT2 with the files s<seed>.p<strip>.mm.q1, .q2, .q3
The output folder must not hold files of the same stamp.  Nothing else is written.
"""
import sys, os, glob, math, time, csv
import numpy as np

KB = 8.617333e-5                     # eV per K
PI2 = math.pi ** 2
L = 200                              # lattice side in Cu sites
HOPS_MEV = (0.3, 1.0, 3.0)           # hops reported (3.5, 11.6, 34.8 K)
TEMPS_K = (0.1, 0.3, 1.0, 3.0, 10.0)
WLO_K, WHI_K = 0.1, 10.0             # window of the census counts
MK_MIN = 0.5                         # every hole moves more than this
LOG_LO, LOG_HI, PER_DEC = -20.0, 3.0, 4      # histogram of log10(d_0 / K)
EDGES = np.linspace(LOG_LO, LOG_HI, int(round((LOG_HI - LOG_LO) * PER_DEC)) + 1)
HALF_DEC = 0.5                       # half width of the window of p(T) in decades
ECUTS_K = (10.0, 30.0, 100.0)        # populations for the dependence on the list cut

# stripe list files of record (128 realizations each)
STRIPE_FILES = {
    "WB1": [("WB1q3", "tls_multi_list_WB1q3_20261126-024702.npz")] +
           [("WB1xq3", "tls_multi_list_WB1xq3_b%d_*.npz" % b) for b in (129, 257, 385, 513, 641, 769, 897)],
    "WT1": [("WT1q3", "tls_multi_list_WT1q3_20261126-024407.npz")] +
           [("WT1xq3", "tls_multi_list_WT1xq3_b%d_*.npz" % b) for b in (129, 257, 385, 513, 641, 769, 897)],
}
LOOP_PASSES = {"LB2": ["LB2", "LB2q1", "LB2q2", "LB2q3"], "LT2": ["LT2"]}
NPARTS = 16                          # strips per realization in the loop lists


def read_stripes(root, name):
    """arrays n, hop (meV), E (K), d0 (K), rule (every hole above MK_MIN) of the listed pairs; number of realizations"""
    cols = {k: [] for k in ("n", "tw", "E", "d0", "rule")}
    nsamp = 0
    for sub, pat in STRIPE_FILES[name]:
        hits = sorted(glob.glob(os.path.join(root, sub, "multi3", pat)))
        if len(hits) != 1:
            sys.exit("expected one file for %s/%s, found %d" % (sub, pat, len(hits)))
        z = np.load(hits[0], allow_pickle=False)
        nsamp += int(z["nsamples"])
        n = z["q_n"].astype(np.int64)
        mk = z["q_mk"].astype(np.float64)
        mkmin = np.where(mk >= 0.0, mk, 9.0).min(axis=1)
        cols["n"].append(n)
        cols["tw"].append(z["q_tw_meV"].astype(np.float64))
        cols["E"].append(z["q_E_eV"].astype(np.float64) / KB)
        cols["d0"].append(z["q_d0_eV"].astype(np.float64) / KB)
        cols["rule"].append(mkmin > MK_MIN)
    return {k: np.concatenate(v) for k, v in cols.items()}, nsamp


def read_loops(root, name):
    """the same for the loop glass: for each realization the lists of its last pass with all strips finished"""
    folders = [os.path.join(root, p) for p in LOOP_PASSES[name]]
    done = []
    for f in folders:
        cnt = {}
        for x in os.listdir(f):
            if x.endswith(".done") and x[0] == "s":
                s = int(x[1:5])
                cnt[s] = cnt.get(s, 0) + 1
        done.append({s for s, c in cnt.items() if c == NPARTS})
    last = {}
    for s in sorted(done[0]):
        for k in range(len(folders) - 1, -1, -1):
            if s in done[k]:
                last[s] = k
                break
    cols = {k: [] for k in ("n", "tw", "E", "d0", "rule")}
    for s, k in last.items():
        for p in range(NPARTS):
            for n in (1, 2, 3):
                fq = os.path.join(folders[k], "s%04d.p%d.mm.q%d" % (s, p, n))
                if not os.path.exists(fq):
                    continue
                nbase = n + 13 + 4 * n + 2
                with open(fq) as fh:
                    for line in fh:
                        t = line.split()
                        if len(t) < nbase + n:
                            sys.exit("line without the moved charge of each hole in %s" % fq)
                        cols["n"].append(n)
                        cols["tw"].append(float(t[n]) * 1e3)
                        cols["E"].append(float(t[n + 3]) / KB)
                        cols["d0"].append(float(t[n + 8]) / KB)
                        cols["rule"].append(all(float(x) > MK_MIN for x in t[nbase:nbase + n]))
    out = {k: np.asarray(v, dtype=(bool if k == "rule" else np.int64 if k == "n" else np.float64)) for k, v in cols.items()}
    passes = {}
    for k in last.values():
        passes[LOOP_PASSES[name][k]] = passes.get(LOOP_PASSES[name][k], 0) + 1
    return out, len(last), passes


def analyse(name, glass, D, nsamp, rows_sum, rows_hist, rows_p, rows_alpha, rows_cut):
    ncu = nsamp * L * L
    for tw in HOPS_MEV:
        at = np.isclose(D["tw"], tw)
        tot_win = {T: 0 for T in TEMPS_K}
        tot_n = 0
        for n in (1, 2, 3):
            cls = at & (D["n"] == n)
            if glass == "stripe" and n == 1:
                sel = cls                              # census of record: every listed pair
            else:
                sel = cls & D["rule"]
            E, d0 = D["E"][sel], D["d0"][sel]
            nl = int(sel.sum())
            pos = d0 > 0.0
            lg = np.log10(d0[pos])
            h, _ = np.histogram(lg, bins=EDGES)
            below = int((~pos).sum()) + int((lg < LOG_LO).sum())
            above = int((lg >= LOG_HI).sum())
            assert int(h.sum()) + below + above == nl
            dln = math.log(10.0) / PER_DEC
            for i in range(h.size):
                if h[i]:
                    rows_hist.append([name, n, "%.2f" % (tw * 1e-3 / KB), "%.6g" % 10 ** EDGES[i], "%.6g" % 10 ** EDGES[i + 1],
                                      int(h[i]), "%.6g" % (h[i] / ncu / dln), "%.6g" % (h[i] / nl / dln)])
            rows_sum.append([name, glass, nsamp, ncu, n, "%.2f" % (tw * 1e-3 / KB), nl,
                             int(((E >= WLO_K) & (E < WHI_K)).sum()),
                             int((cls & D["rule"] & (D["E"] >= WLO_K) & (D["E"] < WHI_K)).sum()),
                             below, above,
                             "%.4g" % (d0[pos].min() if pos.any() else float("nan")),
                             "%.4g" % (np.median(d0) if nl else float("nan")),
                             "%.4g" % (d0.max() if nl else float("nan")),
                             "%.4g" % (E.max() if nl else float("nan")),
                             "%.4f" % (float(((d0 >= tw * 1e-3 / KB * 0.632) & (d0 < tw * 1e-3 / KB * 6.32)).sum()) / nl if nl else float("nan"))])
            for T in TEMPS_K:
                w = int((pos & (d0 >= T * 10 ** (-HALF_DEC)) & (d0 < T * 10 ** HALF_DEC)).sum())
                p = w / nl / (2 * HALF_DEC * math.log(10.0)) if nl else float("nan")
                rows_p.append([name, n, "%.2f" % (tw * 1e-3 / KB), T, nl, w, "%.5g" % p,
                               "%.5g" % (math.sqrt(w) / nl / (2 * HALF_DEC * math.log(10.0)) if nl else float("nan")),
                               "%.5g" % (PI2 * p), "%.5g" % (1.0 / p if p > 0 else float("inf"))])
                tot_win[T] += w
                for ec in ECUTS_K:
                    c = E < ec
                    nc = int(c.sum())
                    wc = int((c & pos & (d0 >= T * 10 ** (-HALF_DEC)) & (d0 < T * 10 ** HALF_DEC)).sum())
                    rows_cut.append([name, n, "%.2f" % (tw * 1e-3 / KB), T, ec, nc, wc,
                                     "%.5g" % (wc / nc / (2 * HALF_DEC * math.log(10.0)) if nc else float("nan"))])
            tot_n += nl
        for T in TEMPS_K:
            p = tot_win[T] / tot_n / (2 * HALF_DEC * math.log(10.0))
            rows_alpha.append([name, "%.2f" % (tw * 1e-3 / KB), T, tot_n, tot_win[T], "%.5g" % p,
                               "%.5g" % (math.sqrt(tot_win[T]) / tot_n / (2 * HALF_DEC * math.log(10.0))),
                               "%.5g" % (PI2 * p), "%.5g" % (1.0 / p if p > 0 else float("inf"))])


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    only = None
    if "--only" in sys.argv:
        only = sys.argv[sys.argv.index("--only") + 1]
        args = [a for a in args if a != only]
    if len(args) != 3:
        sys.exit(__doc__)
    sroot, lroot, out = args
    stamp = time.strftime("%Y%m%d-%H%M%S")
    os.makedirs(out, exist_ok=True)
    rows_sum, rows_hist, rows_p, rows_alpha, rows_cut = [], [], [], [], []
    notes = []
    for name, glass in (("WB1", "stripe"), ("WT1", "stripe"), ("LB2", "loop"), ("LT2", "loop")):
        if only and name != only:
            continue
        t0 = time.time()
        if glass == "stripe":
            D, nsamp = read_stripes(sroot, name)
            notes.append("%s: %d realizations, %d listed pairs" % (name, nsamp, D["n"].size))
        else:
            D, nsamp, passes = read_loops(lroot, name)
            notes.append("%s: %d realizations, %d listed groups, last pass of the realizations: %s" % (name, nsamp, D["n"].size, passes))
        analyse(name, glass, D, nsamp, rows_sum, rows_hist, rows_p, rows_alpha, rows_cut)
        print("%s read and analysed in %.1f s; %s" % (name, time.time() - t0, notes[-1]), flush=True)
    tag = ("_" + only) if only else ""
    files = {
        "summary": (["set", "glass", "realizations", "cu_sites", "holes", "hop_K", "listed_systems", "with_0.1K<=E<10K",
                     "with_0.1K<=E<10K_and_every_hole_above_0.5", "d0_zero_or_below_1e-20K", "d0_above_1e3K", "d0_min_positive_K",
                     "d0_median_K", "d0_max_K", "E_max_K", "share_with_d0_in_decade_of_2tw"], rows_sum),
        "histogram": (["set", "holes", "hop_K", "d0_lo_K", "d0_hi_K", "count", "per_Cu_per_unit_ln_d0", "share_per_unit_ln_d0"], rows_hist),
        "share_by_class": (["set", "holes", "hop_K", "T_K", "listed_systems", "in_decade_at_T", "p_per_unit_ln_d0", "p_error",
                            "pi2_p", "L_d_equivalent"], rows_p),
        "alpha_all_classes": (["set", "hop_K", "T_K", "listed_systems_n1_to_3", "in_decade_at_T", "p_per_unit_ln_d0", "p_error",
                               "alpha_pi2_p", "L_d_equivalent"], rows_alpha),
        "share_by_list_cut": (["set", "holes", "hop_K", "T_K", "E_below_K", "systems", "in_decade_at_T", "p_per_unit_ln_d0"], rows_cut),
    }
    for key, (head, rows) in files.items():
        fn = os.path.join(out, "d0_%s%s_%s.csv" % (key, tag, stamp))
        if os.path.exists(fn):
            sys.exit("the output %s exists" % fn)
        with open(fn, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(head)
            w.writerows(rows)
        print("wrote", fn)
    with open(os.path.join(out, "d0_run%s_%s.txt" % (tag, stamp)), "w") as fh:
        fh.write("\n".join(notes) + "\n")


if __name__ == "__main__":
    main()
