#!/usr/bin/env python3
"""nltf_table.py: periodic table of the pair energies from nonlinear Thomas-Fermi screening, in the format of the
other tables (binary format PWTB and npz).

Purpose
    Uh[dy, dx] = g_h(r)   * Uh_TF[dy, dx],     r   = distance of two holes (nearest image)
    Us[dy, dx] = g_s(rho) * Us_TF[dy, dx],     rho = in-plane distance of hole and Sr ion (nearest image)
    g_h(r) = U_nonlinear(r) / U_TF(r) and g_s(rho) likewise, both from the output of nltf_pair.py (pair energies of
    isolated pairs in the infinite plane) and the closed forms of linear Thomas-Fermi; computed at every lattice
    displacement and every shell up to r_max; beyond r_max the constant g_inf = mean of g over the last `--tail`
    lattice constants below r_max (the nonlinear result has the tail of Thomas-Fermi, 1/r^3, with a larger amplitude).
    Uh_TF, Us_TF: the Thomas-Fermi table given (periodic, with its image sums). Uh[0, 0] = 0.
    The table is a PAIR approximation: the nonlinear screening energy of many charges is not a sum over pairs.
Inputs    the json file of nltf_pair.py (data/nltf_table_L128_N1024.json for the table of the paper) and the
          Thomas-Fermi table (data/tables_L200_tf_D1.bin).
Outputs   <out prefix>.bin and <out prefix>.npz; prints the md5 of the .bin and a few values. Refuses to overwrite.
Usage     python3 src/nltf_table.py <nltf json> <Thomas-Fermi table .bin> <out prefix> [--tail 2.0]      (seconds)
Needs     numpy.
Authors: see the paper.
"""
import sys, os, json, math, struct, hashlib, argparse
import numpy as np

ap = argparse.ArgumentParser(); ap.add_argument("js"); ap.add_argument("tf"); ap.add_argument("out"); ap.add_argument("--tail", type=float, default=2.0); a = ap.parse_args()
assert not os.path.exists(a.out + ".bin") and not os.path.exists(a.out + ".npz"), "output exists"
S = json.load(open(a.js)); g = S["grids"][-1]
raw = open(a.tf, "rb").read(); assert raw[:4] == b"PWTB"; L = struct.unpack("<i", raw[4:8])[0]; hdr = raw[8:48]
uht = np.frombuffer(raw, dtype="<f8", count=L * L, offset=48).reshape(L, L); ust = np.frombuffer(raw, dtype="<f8", count=L * L, offset=48 + 8 * L * L).reshape(L, L)
pn = {tuple(x["d"]): x for x in g["pairs"] if not x["linear"]}; sn = {round(4 * x["rho"] ** 2): x for x in g["ions"] if not x["linear"]}
rmax_h = max(x["r"] for x in pn.values()); rmax_s = max(x["rho"] for x in sn.values())
gh = {d: x["U_meV"] / x["U_TF_closed_meV"] for d, x in pn.items()}; gs = {k: x["U_meV"] / x["U_TF_closed_meV"] for k, x in sn.items()}
tail_h = [gh[d] for d, x in pn.items() if x["r"] >= rmax_h - a.tail]; tail_s = [gs[k] for k, x in sn.items() if x["rho"] >= rmax_s - a.tail]
ginf_h = float(np.mean(tail_h)); ginf_s = float(np.mean(tail_s))
# isotropy: displacements of one length computed separately
byr = {}
for d, x in pn.items(): byr.setdefault(d[0] ** 2 + d[1] ** 2, []).append(x["U_meV"])
iso = max((max(v) - min(v)) / np.mean(v) for v in byr.values() if len(v) > 1) if any(len(v) > 1 for v in byr.values()) else 0.0
ax = np.arange(L); ax = np.where(ax > L // 2, ax - L, ax); X, Y = np.meshgrid(ax, ax, indexing="xy")
G = np.full((L, L), ginf_h)
for (i, j), val in gh.items():
    for (p, q) in ((i, j), (j, i)):
        for sx in (1, -1):
            for sy in (1, -1):
                G[(sy * q) % L, (sx * p) % L] = val
uh = G * uht; uh[0, 0] = 0.0
fx = np.arange(L) - 0.5; fx = np.where(fx > L / 2, fx - L, fx); FX, FY = np.meshgrid(fx, fx, indexing="xy"); K = np.round(4 * (FX ** 2 + FY ** 2)).astype(np.int64)
GS = np.full((L, L), ginf_s)
for k, val in gs.items(): GS[K == k] = val
us = GS * ust
miss_h = int(((X ** 2 + Y ** 2 <= rmax_h ** 2 * (1 - 1e-12)) & (G == ginf_h) & ((X != 0) | (Y != 0))).sum()); miss_s = int(((K <= 4 * rmax_s ** 2 * (1 - 1e-12)) & (GS == ginf_s)).sum())
tmp = a.out + ".bin.tmp"
with open(tmp, "wb") as f:
    f.write(b"PWTB"); f.write(struct.pack("<i", L)); f.write(hdr); f.write(uh.astype("<f8").tobytes()); f.write(us.astype("<f8").tobytes())
os.replace(tmp, a.out + ".bin")
np.savez_compressed(a.out + ".tmp.npz", Uh=uh, Us=us, Uh_tf=uht, Us_tf=ust, g_h=G, g_s=GS, g_inf_h=ginf_h, g_inf_s=ginf_s, rmax_h=rmax_h, rmax_s=rmax_s, L=L,
                    source=np.array(os.path.basename(a.js)), note=np.array(__doc__)); os.replace(a.out + ".tmp.npz", a.out + ".npz")
md5 = hashlib.md5(open(a.out + ".bin", "rb").read()).hexdigest()
R = np.hypot(X, Y); o = np.argsort(R.ravel(), kind="stable")[1:]; rs = R.ravel()[o]; vs = uh.ravel()[o]; step = np.diff(rs) > 1e-9; rise = np.diff(vs)[step]
RHO = np.hypot(FX, FY); o2 = np.argsort(RHO.ravel(), kind="stable"); r2 = RHO.ravel()[o2]; v2 = us.ravel()[o2]; step2 = np.diff(r2) > 1e-9; rise2 = np.diff(v2)[step2]
print("%s.bin  L = %d  md5 %s" % (os.path.basename(a.out), L, md5))
print("  from %s, grid L = %g a, N = %d; displacements computed: %d up to %.3f a (two holes), %d shells up to %.3f a (hole and Sr ion); entries inside r_max without a computed value: %d, %d" % (
    os.path.basename(a.js), g["Lbox"], g["N"], len(gh), rmax_h, len(gs), rmax_s, miss_h, miss_s))
print("  factor beyond r_max: two holes %.4f (values over the last %.1f a: %.4f to %.4f); hole and Sr ion %.4f (%.4f to %.4f); square root of the first %.4f" % (
    ginf_h, a.tail, min(tail_h), max(tail_h), ginf_s, min(tail_s), max(tail_s), math.sqrt(ginf_h)))
print("  isotropy: largest relative difference between displacements of equal length computed separately %.1e" % iso)
print("  symmetry: Uh x<->y %.1e eV, x -> -x %.1e; Us x<->y %.1e" % (np.abs(uh - uh.T).max(), np.abs(uh - np.roll(uh[:, ::-1], 1, axis=1)).max(), np.abs(us - us.T).max()))
print("  lowest Uh (r > 0) %.3e eV, lowest Us %.3e eV; largest rise with distance: Uh %.2e eV (first at r = %.2f a), Us %.2e eV (first at rho = %.2f a)" % (
    vs.min(), us.min(), max(rise.max(), 0), rs[1:][step][rise > 0].min() if (rise > 0).any() else float("nan"), max(rise2.max(), 0), r2[1:][step2][rise2 > 0].min() if (rise2 > 0).any() else float("nan")))
pts = [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (4, 0), (5, 0), (6, 0), (8, 0), (10, 0), (12, 0), (15, 0), (20, 0)]
print("  Uh (meV): " + "  ".join("(%d,%d) %.4f" % (p, q, 1e3 * uh[q, p]) for p, q in pts))
print("  TF (meV): " + "  ".join("(%d,%d) %.4f" % (p, q, 1e3 * uht[q, p]) for p, q in pts))
print("  g_h     : " + "  ".join("(%d,%d) %.3f" % (p, q, G[q, p]) for p, q in pts))
print("  Us (meV): first five shells %s; Thomas-Fermi %s; g_s %s" % (", ".join("%.4f" % (1e3 * us[i, j]) for i, j in ((0, 0), (0, 2), (2, 2), (0, 3), (2, 3))), ", ".join("%.4f" % (1e3 * ust[i, j]) for i, j in ((0, 0), (0, 2), (2, 2), (0, 3), (2, 3))),
                                                                                  ", ".join("%.3f" % GS[i, j] for i, j in ((0, 0), (0, 2), (2, 2), (0, 3), (2, 3)))))
print("  sums over the table: Uh %.5f eV, Us %.5f eV (Thomas-Fermi %.5f, %.5f)" % (uh.sum(), us.sum(), uht.sum(), ust.sum()))
