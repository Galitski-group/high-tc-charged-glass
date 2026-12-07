#!/usr/bin/env python3
"""check_pseudopotential_tables.py: independent check of the pseudopotential tables. No table enters the reference
values.

Purpose
    Lengths in units of a = 3.80 Angstrom, energies in eV; P = e^2/(kappa a); q = q_s a.
    Infinite plane, Thomas-Fermi:
      two holes at distance r:              u_h(r)      = 1/r - (pi q/2) [H_0(q r) - Y_0(q r)]
      hole and Sr ion (in-plane rho, z):    u_s(rho, z) = Int_0^inf ds exp(-q s) (z + s) / (rho^2 + (z + s)^2)^(3/2)
    H_0: Struve function, Y_0: Bessel function of the second kind.
    Periodic Thomas-Fermi table: sum of u over the 7 x 7 images of the separation folded to the nearest image (the
    rule of the table program of the loop-glass programs).
    Pseudopotential: U = P {[1 - w(x)] u_periodic + w(x)/x}, w(x) = exp(-(x/r_c)^p), x = r (two holes) or
    d = sqrt(rho^2 + z^2) (Sr ion), both from the nearest image.  Uh[dy, dx]: two holes displaced by (dx, dy).
    Us[dy, dx]: hole at site (px + dx, py + dy), ion over the plaquette centre (px + 1/2, py + 1/2).
Inputs    a table file .bin (format PWTB), r_c in units of a (or the word xf for a/sqrt(0.075), xall for a/sqrt(0.15)),
          the power p, optionally the npz of the same table.
Outputs   printed: largest |table - reference|, symmetry, sign and fall with distance, values, a verdict line.
          Exit code 0 when the table agrees with the definition.
Usage     python3 src/check_pseudopotential_tables.py <table.bin> <r_c in a, or xf, or xall> <p> [<table.npz>]
          for example: python3 src/check_pseudopotential_tables.py data/tables_L200_switch.bin xf 2 data/tables_L200_switch.npz
Needs     numpy, scipy. Seconds on one core.
Authors: see the paper.
"""
import sys, math, struct, hashlib
import numpy as np
from scipy import special, integrate

A, KAPPA, E2, ZSR, NF = 3.80, 30.0, 14.3996, 1.84, 4.5
P = E2 / (KAPPA * A)
Q = 2 * math.pi * E2 * NF / (KAPPA * A)          # q_s a
ZA = ZSR / A
NIM = 3                                           # images -3..3 each way


def u_h(r):
    x = Q * r
    return 1.0 / r - 0.5 * math.pi * Q * (special.struve(0, x) - special.y0(x))


def u_s_quad(rho):
    f = lambda s: math.exp(-Q * s) * (ZA + s) / (rho * rho + (ZA + s) ** 2) ** 1.5
    return integrate.quad(f, 0.0, 45.0 / Q, epsabs=1e-14, epsrel=1e-13, limit=500)[0]


def u_s_far(rho):
    """Expansion in 1/rho of the s-integral: sum_k c_k M_(2k+1) / rho^(2k+3), M_n = Int ds exp(-q s) (z + s)^n."""
    def M(n):
        return sum(math.comb(n, j) * ZA ** (n - j) * math.factorial(j) / Q ** (j + 1) for j in range(n + 1))
    c = [1.0, -1.5, 15.0 / 8, -35.0 / 16, 315.0 / 128]
    return sum(c[k] * M(2 * k + 1) / rho ** (2 * k + 3) for k in range(5))


def main():
    path = sys.argv[1]; rc = sys.argv[2]; p = float(sys.argv[3])
    rc = {"xf": 1.0 / math.sqrt(0.075), "xall": 1.0 / math.sqrt(0.15)}.get(rc) or float(rc)
    raw = open(path, "rb").read(); md5 = hashlib.md5(raw).hexdigest()
    L = struct.unpack("<i", raw[4:8])[0]; hdr = struct.unpack("<5d", raw[8:48])
    uh = np.frombuffer(raw, dtype="<f8", count=L * L, offset=48).reshape(L, L)
    us = np.frombuffer(raw, dtype="<f8", count=L * L, offset=48 + 8 * L * L).reshape(L, L)
    ok = raw[:4] == b"PWTB" and len(raw) == 48 + 16 * L * L
    print("%s  L = %d  md5 %s  r_c = %.6f a  p = %g" % (path.split("/")[-1], L, md5, rc, p))
    hexp = (A, KAPPA, NF, ZSR, Q / A)
    hok = max(abs(x - y) for x, y in zip(hdr, hexp)) < 1e-12
    print("  header a, kappa, N_F, z, q_s = %s  %s;  q_s a = %.6f, e^2/(kappa a) = %.4f meV; Uh[0,0] = %g" % (hdr, "as expected" if hok else "NOT AS EXPECTED", Q, 1e3 * P, uh[0, 0]))
    ok &= hok and uh[0, 0] == 0.0
    if len(sys.argv) > 4:
        z = np.load(sys.argv[4]); same = np.array_equal(z["Uh"], uh) and np.array_equal(z["Us"], us)
        print("  npz arrays equal the bin arrays bit for bit: %s; npz r_c = %.10f, p = %g" % (same, float(z["rc"]), float(z["p"]))); ok &= same
        rc = float(z["rc"]) if abs(float(z["rc"]) - rc) < 1e-5 else rc
    w = lambda x: np.exp(-(x / rc) ** p)
    # displacements folded to the nearest image
    ax = np.arange(L); ax = np.where(ax > L // 2, ax - L, ax).astype(float)        # L/2 stays +L/2
    X, Y = np.meshgrid(ax, ax, indexing="xy"); R = np.hypot(X, Y)
    fx = np.arange(L) - 0.5; fx = np.where(fx > L / 2, fx - L, fx)
    FX, FY = np.meshgrid(fx, fx, indexing="xy"); RHO = np.hypot(FX, FY); D = np.sqrt(RHO ** 2 + ZA ** 2)
    # periodic Thomas-Fermi, own evaluation
    tfh = np.zeros((L, L)); tfs = np.zeros((L, L))
    uniq, inv = np.unique(np.round(RHO ** 2 * 4).astype(np.int64), return_inverse=True)
    central = np.array([u_s_quad(math.sqrt(v / 4.0)) for v in uniq])
    tfs += central[inv.reshape(L, L)]
    for n in range(-NIM, NIM + 1):
        for m in range(-NIM, NIM + 1):
            rr = np.hypot(X + n * L, Y + m * L)
            with np.errstate(divide="ignore", invalid="ignore"):
                t = u_h(rr)
            if n == 0 and m == 0: t[0, 0] = 0.0
            tfh += t
            if n or m: tfs += u_s_far(np.hypot(FX + n * L, FY + m * L))
    far_test = max(abs(u_s_far(x) / u_s_quad(x) - 1) for x in (60.0, 100.0, 141.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        refh = P * ((1 - w(R)) * tfh + w(R) / R)
    refh[0, 0] = 0.0
    refs = P * ((1 - w(D)) * tfs + w(D) / D)
    dh = np.abs(uh - refh); ds = np.abs(us - refs)
    near = R <= 12; nears = RHO <= 12
    print("  own reference (closed form, 7 x 7 images, switch): largest |table - reference|: U_h %.2e eV (at r <= 12 a: %.2e), U_s %.2e eV (at rho <= 12 a: %.2e); expansion used for the far images of the ion tested against the integral: relative %.1e" % (dh.max(), dh[near].max(), ds.max(), ds[nears].max(), far_test))
    ok &= dh.max() < 2e-9 and ds.max() < 2e-9
    # symmetry of the square (eight operations), about the origin for U_h and about the plaquette centre for U_s
    fl = lambda a_: np.roll(a_[:, ::-1], 1, axis=1)          # dx -> -dx
    fs = lambda a_: np.roll(a_[:, ::-1], 2, axis=1)          # dx -> 1 - dx
    sh = max(np.abs(uh - uh.T).max(), np.abs(uh - fl(uh)).max(), np.abs(uh - fl(uh.T).T).max())
    ss = max(np.abs(us - us.T).max(), np.abs(us - fs(us)).max(), np.abs(us - fs(us.T).T).max())
    print("  symmetry of the square: largest violation U_h %.1e eV, U_s %.1e eV" % (sh, ss)); ok &= sh < 1e-12 and ss < 1e-12
    # sign and fall with distance
    o = np.argsort(R.ravel(), kind="stable")[1:]; rs = R.ravel()[o]; vs = uh.ravel()[o]
    step = np.diff(rs) > 1e-9; rise = np.diff(vs)[step]; rr_ = rs[1:][step]
    o2 = np.argsort(RHO.ravel(), kind="stable"); r2 = RHO.ravel()[o2]; v2 = us.ravel()[o2]
    step2 = np.diff(r2) > 1e-9; rise2 = np.diff(v2)[step2]; rr2 = r2[1:][step2]
    first = rr_[rise > 0].min() if (rise > 0).any() else float("nan"); first2 = rr2[rise2 > 0].min() if (rise2 > 0).any() else float("nan")
    print("  lowest value: U_h %.3e eV (r > 0), U_s %.3e eV; rises with distance: U_h largest %.1e eV, first at r = %.1f a; U_s largest %.1e eV, first at rho = %.1f a" % (vs.min(), us.min(), max(rise.max(), 0), first, max(rise2.max(), 0), first2))
    ok &= vs.min() > 0 and us.min() > 0 and rise.max() < 5e-8 and rise2.max() < 5e-8
    # values
    pts = [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (4, 0), (5, 0), (6, 0), (8, 0), (10, 0)]
    print("  two holes, meV: (dx,dy)  table  reference  Thomas-Fermi (own, periodic)  bare e^2/(kappa r)")
    for a_, b_ in pts:
        print("    (%d,%d)  %.4f  %.4f  %.4f  %.3f" % (a_, b_, 1e3 * uh[b_, a_], 1e3 * refh[b_, a_], 1e3 * P * tfh[b_, a_], 1e3 * P / math.hypot(a_, b_)))
    print("  hole and Sr ion, meV: shell  rho/a  d/a  sites  table  reference  Thomas-Fermi (own, periodic)  bare e^2/(kappa d)")
    for name, (a_, b_) in (("first", (0, 0)), ("second", (2, 0)), ("third", (2, 2)), ("fourth", (3, 0)), ("fifth", (3, 2))):
        nsite = int(np.sum(np.abs(RHO - RHO[b_, a_]) < 1e-9))
        print("    %s  %.4f  %.4f  %d  %.4f  %.4f  %.4f  %.3f" % (name, RHO[b_, a_], D[b_, a_], nsite, 1e3 * us[b_, a_], 1e3 * refs[b_, a_], 1e3 * P * tfs[b_, a_], 1e3 * P / D[b_, a_]))
    print("  sums over the table: U_h %.5f eV, U_s %.5f eV (own Thomas-Fermi: %.5f, %.5f); largest entries: U_h %.3f meV, U_s %.3f meV" % (uh.sum(), us.sum(), P * tfh.sum(), P * tfs.sum(), 1e3 * uh.max(), 1e3 * us.max()))
    print("  VERDICT: %s" % ("table agrees with the definition" if ok else "DISAGREEMENT, see the lines above"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
