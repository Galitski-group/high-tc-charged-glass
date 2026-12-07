#!/usr/bin/env python
"""multi_test.py: tests of multi_moves.py against cases done by hand and against a recount by brute force.

  python multi_test.py <table file of any size L >= 16>

A. Quantum, cases done by hand (routines seg_build, seg_pair of multi_moves.py):
   A1  one hole, two sites, energies 0 and e:            E = sqrt(e^2 + 4 t^2)
   A2  n = 2, 3 holes on M = 7 free sites (no potential, no repulsion): hard-core holes on an open chain are free
       fermions, levels -2 t cos(pi k/(M+1)); E = level(n+1) - level(n)
   A3  n = 2 on M = 3 sites with arbitrary energies: the 3 x 3 tridiagonal matrix written out
   A4  one hole in a symmetric double well (sites 0 and 2 at 0, site 1 at B):  m = 1 within 1e-3, d_0 = E
   A5  two holes on 4 sites, repulsion R at distances 1 and 3 and 0 at distance 2: the arrangements (0,2) and (1,3)
       are degenerate, joined in second order through (0,3) and (1,2): E = 4 t^2/R to leading order, m = 2, m_1 = m_2 = 1
   A6  two holes on 4 sites that move in opposite directions, (1,2) and (0,3) degenerate, all other arrangements at R:
       E = 4 t^2/R, m = 2, m_1 = m_2 = 1, shifts of opposite sign (the sum of the two positions does not change)
B. Classical, recount by brute force on a 16 x 16 lattice (4 walls, table folded from the given one):
   state = random start quenched with the 20 moves; every B of 2 holes (holes within R2 = 5) and of 3 holes
   (one hole plus two within R3 = 5) is built as a set of sites in Python, its energy and the energies of all its
   sub-moves are taken as differences of sw_core.energy_direct (the double sum over the full tables), and the rule is
   applied (a second time, per assignment, without the mutual part of the parabola term: the class "local").
   Compared with multi_moves.classical: number of joint moves below ECAPALL counted by assignment (kind 0),
   of these with eps < 0 (kind 3), arrangements passing the rule below ECAP (kind 1), and the listed moves one by one
   (sites and energy). Further table files on the command line repeat part B with those tables.
C. n = 1: the list of multi_moves against sw_core.local_moves on the same state.

Inputs    one or more table files of 07_Fig8_SecIVA_coulomb_pseudopotential (any size L >= 16; the table is folded to 16 x 16).
Outputs   printed lines; the last line is "RESULT quantum PASS  classical PASS" when every comparison agrees.
Usage     python3 src/stripes/multi_test.py <table file> [<table file> ...]
Needs     numpy, numba. sw_core.py is imported from ../../../06_Fig7_SecIVA_stripe_glass_annealing/src (path line below).
Authors: see the paper.
"""
import itertools
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# sw_core.py (core of the cooling program) is published once, in the folder 06_Fig7_SecIVA_stripe_glass_annealing of the folder codes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "06_Fig7_SecIVA_stripe_glass_annealing", "src"))
import sw_core as sw
import multi_moves as mm


def fold_table(tab, Ls):
    L = tab["L"]
    d = np.arange(Ls)
    m = np.where(d <= Ls // 2, d, d - Ls) % L
    ms = np.where(d < Ls // 2 + 1, d, d - Ls) % L
    return dict(L=Ls, Uh=np.ascontiguousarray(tab["Uh"][np.ix_(m, m)]), Us=np.ascontiguousarray(tab["Us"][np.ix_(ms, ms)]))


def quenched_state(tab, geo, seed):
    L, nw = geo.L, geo.nw
    sr, pos, occ, Nw = sw.make_sample(seed, L, sw.NU0, sw.XDOP)
    Vsr = sw.sr_potential(geo, sr)
    V = sw.potential(geo, Vsr, pos)
    changed = True
    nq = 0
    while changed:
        changed = False
        for h in range(pos.size):
            for m in range(20):
                j = sw.target(pos[h], m, L, nw, sw.MDW, sw.MDY)
                if occ[j] == 1:
                    continue
                if sw.d_move(pos[h], j, V, geo.K, L, nw, Nw, geo.c2, geo.n0) < -1e-12:
                    sw.apply_move(h, pos[h], j, V, geo.K, L, nw, Nw, occ, pos)
                    changed = True
                    nq += 1
                    break
    return dict(sr=sr, pos=pos.copy(), occ=occ.copy(), Nw=Nw.copy(), V=V.copy(), seed=seed), nq


def test_quantum():
    ok = True
    t = 0.003
    # A1
    e = 0.004
    conf, en, hi, hj = mm.seg_build(np.array([0.0, e]), np.zeros(2), 2, 1)
    res, r01, dr = mm.seg_pair(conf, en, hi, hj, 2, 1, 0, t)
    ref = math.sqrt(e * e + 4 * t * t)
    print("A1 two sites: E = %.12f, by hand %.12f, difference %.1e" % (res[0], ref, abs(res[0] - ref)))
    ok &= abs(res[0] - ref) < 1e-13
    # A2
    M = 7
    lev = np.sort(-2 * t * np.cos(np.pi * np.arange(1, M + 1) / (M + 1)))
    for n in (1, 2, 3):
        conf, en, hi, hj = mm.seg_build(np.zeros(M), np.zeros(M), M, n)
        res, r01, dr = mm.seg_pair(conf, en, hi, hj, M, n, 0, t)
        ref = lev[n] - lev[n - 1]
        e0 = lev[:n].sum()
        print("A2 free holes n = %d, M = 7: E = %.12f, by hand %.12f; E_0 = %.12f, by hand %.12f" % (n, res[0], ref, res[9], e0))
        ok &= abs(res[0] - ref) < 1e-13 and abs(res[9] - e0) < 1e-13
    # A3
    u = np.array([0.0011, -0.0007, 0.0023])
    rep = np.array([0.0, 0.0031, 0.0012])
    conf, en, hi, hj = mm.seg_build(u, rep, 3, 2)
    res, r01, dr = mm.seg_pair(conf, en, hi, hj, 3, 2, 0, t)
    e1 = u[0] + u[1] + rep[1]
    e2 = u[0] + u[2] + rep[2]
    e3 = u[1] + u[2] + rep[1]
    ev = np.linalg.eigvalsh(np.array([[e1, -t, 0.0], [-t, e2, -t], [0.0, -t, e3]]))
    print("A3 two holes on three sites: E = %.12f, 3 x 3 matrix %.12f" % (res[0], ev[1] - ev[0]))
    ok &= abs(res[0] - (ev[1] - ev[0])) < 1e-13 and abs(en[0] - e1) < 1e-15 and abs(en[1] - e2) < 1e-15 and abs(en[2] - e3) < 1e-15
    # A4
    B = 0.05
    tt = 0.001
    conf, en, hi, hj = mm.seg_build(np.array([0.0, B, 0.0]), np.zeros(3), 3, 1)
    res, r01, dr = mm.seg_pair(conf, en, hi, hj, 3, 1, 0, tt)
    ref = 2 * tt * tt / B
    print("A4 double well: E = %.6e (2 t^2/B = %.6e), d_0/E = %.6f, m = %.6f, shift = %.4f sites, <1|Y|0> = %.4f" %
          (res[0], ref, res[1] / res[0], res[3], res[5], res[4]))
    ok &= abs(res[0] / ref - 1) < 2e-3 and abs(res[1] / res[0] - 1) < 1e-9 and abs(res[3] - 1) < 2e-3 and abs(abs(res[5]) - 2) < 5e-3
    # A5
    R = 0.1
    conf, en, hi, hj = mm.seg_build(np.zeros(4), np.array([0.0, R, 0.0, R]), 4, 2)
    kA = [k for k in range(conf.shape[0]) if conf[k, 0] == 0 and conf[k, 1] == 2][0]
    res, r01, dr = mm.seg_pair(conf, en, hi, hj, 4, 2, kA, tt)
    ref = 4 * tt * tt / R
    print("A5 two holes, two arrangements: E = %.6e (4 t^2/R = %.6e), m = %.6f, shifts %.4f %.4f, class 2: %s" %
          (res[0], ref, res[3], res[5], res[6], res[3] > 1.3))
    ok &= abs(res[0] / ref - 1) < 2e-3 and abs(res[3] - 2) < 2e-3 and abs(res[14] - 1) < 2e-3 and abs(res[15] - 1) < 2e-3
    # A6: the two holes move in opposite directions, (1,2) <-> (0,3): the sum of the positions does not change
    a = 0.05
    conf, en, hi, hj = mm.seg_build(np.array([a, -a, -a, a]), np.array([0.0, 2 * a, 2 * a, -2 * a]), 4, 2)
    kA = [k for k in range(conf.shape[0]) if conf[k, 0] == 1 and conf[k, 1] == 2][0]
    res, r01, dr = mm.seg_pair(conf, en, hi, hj, 4, 2, kA, tt)
    ref = 4 * tt * tt / (2 * a)
    print("A6 two holes in opposite directions: E = %.6e (4 t^2/R = %.6e), m = %.6f, per hole %.6f %.6f, shifts %.4f %.4f" %
          (res[0], ref, res[3], res[14], res[15], res[5], res[6]))
    ok &= abs(res[0] / ref - 1) < 5e-3 and abs(res[3] - 2) < 5e-3 and abs(res[14] - 1) < 5e-3 and abs(res[15] - 1) < 5e-3 and res[5] * res[6] < 0
    return ok


def brute(tab, geo, st, R2, R3):
    """Recount with sets of sites and energy_direct."""
    L, nw = geo.L, geo.nw
    pos = st["pos"]
    occ = st["occ"]
    sr = st["sr"]
    ecap = mm.ECAP_K * mm.KELVIN
    ecapall = mm.ECAPALL_K * mm.KELVIN
    nh = pos.size
    # double sums over the full tables, written here independently of K, V and of sw_core.d_move, d_multi
    sites = np.arange(nw * L)
    xs = 4 * (sites // L)
    ys = sites % L
    Uss = tab["Uh"][(ys[None, :] - ys[:, None]) % L, (xs[None, :] - xs[:, None]) % L]
    Vs = np.zeros(nw * L)
    for l in range(sr.shape[0]):
        Vs -= tab["Us"][(ys - sr[l, 1]) % L, (xs - sr[l, 0]) % L]
    c2 = sw.LAM / (2.0 * L)
    n0 = sw.NU0 * L

    def etot(p):
        return 0.5 * Uss[np.ix_(p, p)].sum() + Vs[p].sum() + c2 * ((np.bincount(p // L, minlength=nw) - n0) ** 2).sum()

    E0 = etot(pos)
    Eref = sw.energy_direct(tab, sr, pos, st["Nw"])[0]
    if abs(E0 - Eref) > 1e-10:
        raise ValueError("brute-force energy differs from sw_core.energy_direct: %g" % (E0 - Eref))
    cache = {}
    posl = [int(s) for s in pos]

    def energy(rem, add):
        """Energy of A with the holes at sites rem moved to sites add (sets)."""
        key = (tuple(sorted(rem)), tuple(sorted(add)))
        if key not in cache:
            p = np.array([s for s in posl if s not in rem] + list(add), dtype=np.int64)
            cache[key] = etot(p) - E0
        return cache[key]

    def quad(rem, add):
        """Quadratic part of the change of the parabola term: c2 sum_w (change of N_w)^2."""
        dn = np.zeros(nw)
        for x in rem:
            dn[x // L] -= 1
        for x in add:
            dn[x // L] += 1
        return c2 * (dn ** 2).sum()

    free = [[sw.target(pos[h], m, L, nw, sw.MDW, sw.MDY) for m in range(20)] for h in range(nh)]
    free = [[j for j in f if occ[j] == 0] for f in free]
    d = np.array([[math.sqrt(mm.dist2(pos[a], pos[b], L, nw)) for b in range(nh)] for a in range(nh)])
    out = {}
    for n, groups in ((2, [(a, b) for a in range(nh) for b in range(a + 1, nh) if d[a, b] <= R2 + 1e-9]),
                      (3, [g for g in itertools.combinations(range(nh), 3)
                           if any(all(d[c, o] <= R3 + 1e-9 for o in g if o != c) for c in g)])):
        Bs = {}
        for g in groups:
            for tg in itertools.product(*[free[h] for h in g]):
                if len(set(tg)) < n:
                    continue
                key = (tuple(sorted(pos[h] for h in g)), tuple(sorted(tg)))
                Bs.setdefault(key, []).append(tuple(zip([pos[h] for h in g], tg)))
        res = {}
        nall = nneg = nirr = nloc = 0
        for key, assigns in Bs.items():
            e = energy(set(key[0]), set(key[1]))
            if abs(e) < ecapall:               # all joint moves: counted by assignment
                nall += len(assigns)
                nneg += len(assigns) * (e < 0)
            if abs(e) >= ecap:
                continue
            smin = 1e30
            qb = quad(key[0], key[1])
            loc = False
            for asg in assigns:
                q1 = {x: quad({x[0]}, {x[1]}) for x in asg}         # quadratic part of each one-hole move
                wp = qb - sum(q1.values())                          # mutual part of the parabola term in this assignment
                sC = 1e30
                for r in range(1, n):
                    for sub in itertools.combinations(asg, r):
                        rem, add = {x[0] for x in sub}, {x[1] for x in sub}
                        es = energy(rem, add)
                        smin = min(smin, es)
                        sC = min(sC, es - (quad(rem, add) - sum(q1[x] for x in sub)))
                if e - wp < sC:
                    loc = True
            if e < smin:
                nirr += 1
                nloc += loc
                res[key] = (e, smin, len(assigns), qb, loc)
        out[n] = (nall, nneg, nirr, res, len(groups), nloc)
    return out


def test_classical(tab_big, seed):
    Ls = 16
    print("B  table %s" % tab_big["name"])
    tab = fold_table(tab_big, Ls)
    geo = sw.Geometry(tab)
    st, nq = quenched_state(tab, geo, seed)
    R2 = R3 = 5.0
    t0 = time.time()
    out = mm.analyse(tab, geo, st, R2, R3, 300)
    t1 = time.time()
    ref = brute(tab, geo, st, R2, R3)
    ok = True
    print("B  lattice %d x %d, %d holes, quench moves %d; program %.2f s, brute force %.2f s; check against d_multi %.1e eV" %
          (Ls, Ls, st["pos"].size, nq, t1 - t0, time.time() - t1, out["c_check"]))
    ok &= out["c_check"] < 1e-12
    lst = out["c_list"]
    for n in (2, 3):
        nall, nneg, nirr, res, ngr, nloc = ref[n]
        h = out["c_hist"][n - 1]
        prog = (int(h[0].sum()), int(h[3].sum()), int(h[1].sum()))
        print("B  n = %d: pass the rule also without the mutual part of the parabola term in one assignment (local): %d (brute %d)" % (n, int(h[4].sum()), nloc))
        ok &= int(h[4].sum()) == nloc
        cg = int(out["c_cnt"][0 if n == 2 else 3])
        print("B  n = %d: groups %d (brute %d); joint moves below %.0f K: %d (brute %d); with eps < 0: %d (brute %d); pass the rule below %.0f K: %d (brute %d)" %
              (n, cg, ngr, mm.ECAPALL_K, prog[0], nall, prog[1], nneg, mm.ECAP_K, prog[2], nirr))
        ok &= prog == (nall, nneg, nirr) and cg == ngr
        rows = lst[lst[:, 0] == n]
        worst = 0.0
        nm = 0
        for r in rows:
            src = tuple(sorted(int(r[5 + 2 * k]) for k in range(n)))
            dst = tuple(sorted(int(r[6 + 2 * k]) for k in range(n)))
            if (src, dst) not in res:
                ok = False
                print("   listed move not in the brute-force set:", src, dst, r[1])
                continue
            e, smin, na, qb, loc = res[(src, dst)]
            worst = max(worst, abs(e - r[1]), abs(smin - r[2]), abs(qb - r[13]))
            ok &= na == int(r[4]) and int(loc) == int(r[14])
            nm += 1
        nref = sum(1 for v in res.values() if abs(v[0]) < mm.ELIST_K * mm.KELVIN)
        print("B  n = %d: listed %d, brute force below %.0f K %d, largest difference of eps or of the cheapest sub-move %.1e eV" %
              (n, nm, mm.ELIST_K, nref, worst))
        ok &= nm == nref and worst < 1e-10
        if n == 2 and nirr:
            ex = sorted(res.items(), key=lambda kv: abs(kv[1][0]))[0]
            print("   example: holes at sites %s to %s, eps = %.4f meV, cheapest sub-move %.4f meV" %
                  (ex[0][0], ex[0][1], 1e3 * ex[1][0], 1e3 * ex[1][1]))
    # C: n = 1 against sw_core.local_moves
    pos, occ, Nw = st["pos"], st["occ"], st["Nw"]
    Vsr = sw.sr_potential(geo, st["sr"])
    V = sw.potential(geo, Vsr, pos)
    lm = sw.local_moves(pos, occ, V, geo.K, geo.L, geo.nw, Nw, geo.c2, geo.n0, sw.MDW, sw.MDY)
    e1 = np.sort(lm[np.isfinite(lm) & (np.abs(lm) < mm.ELIST1_K * mm.KELVIN)])
    mine = np.sort(lst[lst[:, 0] == 1, 1])
    same = e1.size == mine.size and (np.abs(e1 - mine).max() < 1e-14 if e1.size else True)
    print("C  n = 1: moves below %.0f K: %d (sw_core.local_moves %d), all free moves %d (%d), equal: %s" %
          (mm.ELIST1_K, mine.size, e1.size, int(out["c_cnt"][6]), int(np.isfinite(lm).sum()), same))
    ok &= same and int(out["c_cnt"][6]) == int(np.isfinite(lm).sum())
    q = out["q_cnt"]
    print("   quantum on the same state: groups %s, one arrangement %s, skipped %s, solved %s; list rows %d; rows of q_all %d" %
          (q[:, 0], q[:, 1], q[:, 2], q[:, 3], out["q_list"].shape[0], out["q_all"].shape[0]))
    ok &= out["q_all"].shape[0] == int(q[:, 3].sum())
    return ok


if __name__ == "__main__":
    t0 = time.time()
    tab_big = sw.load_tables(sys.argv[1])
    okq = test_quantum()
    okc = True
    for seed in (3, 11):
        okc &= test_classical(tab_big, seed)
    for extra in sys.argv[2:]:                 # further tables (for example Thomas-Fermi: many joint moves in range)
        okc &= test_classical(sw.load_tables(extra), 5)
    print("RESULT quantum %s  classical %s  (%.1f s)" % ("PASS" if okq else "FAIL", "PASS" if okc else "FAIL", time.time() - t0))
