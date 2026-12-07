#!/usr/bin/env python3
"""make_pseudopotential_tables.py: tables of the Coulomb pseudopotential, Eq. (phipp) of the paper: bare Coulomb below
r_c, Thomas-Fermi above, joined smoothly.

Purpose
    U_h(R) = [1 - w(r)] U_h^TF(R) + w(r) e^2/(kappa r),      w(r) = exp(-(r/r_c)^p)
    U_s(R) = [1 - w(d)] U_s^TF(R) + w(d) e^2/(kappa d),      d = sqrt(rho^2 + z^2)
    U^TF: the periodic Thomas-Fermi tables (file given as input, binary format PWTB, written by the table program of the loop-glass programs).
    r, rho: in-plane distance to the nearest periodic image (two holes; hole and Sr ion over a plaquette centre,
    z = 1.84 Angstrom). r_c: crossover distance, default a / sqrt(0.075) = 3.6515 a. p: power of the weight, default 2.
Inputs    <TF table .bin>: Thomas-Fermi table (data/tables_L200_tf_D1.bin for the tables of the paper).
Outputs   <out prefix>.bin (same format and header as the input) and <out prefix>.npz (Uh, Us in eV, index [dy, dx],
          U_h(0) = 0; also Uh_tf, Us_tf, rc, p, L). Prints the md5 of the .bin and a few values.
Usage     python3 src/make_pseudopotential_tables.py <TF table .bin> <out prefix> [--rc <in units of a>] [--p <power>]
          The four tables of the paper: no option (file names with "switch"), --p 4 ("switch_p4"),
          --rc 2.581989 ("switch_rc258"), --rc 4.714045 ("switch_rc471"). Write them into output/.
Needs     numpy.
Authors: see the paper.
"""
import sys, os, math, struct, hashlib, argparse
import numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("tf"); ap.add_argument("out")
ap.add_argument("--rc", type=float, default=1.0 / math.sqrt(0.075)); ap.add_argument("--p", type=float, default=2.0)
a = ap.parse_args()
E2 = 14.3996
with open(a.tf, "rb") as f:
    assert f.read(4) == b"PWTB"; L = struct.unpack("<i", f.read(4))[0]; hdr = struct.unpack("<5d", f.read(40))
    uh = np.frombuffer(f.read(8 * L * L), dtype="<f8").reshape(L, L).copy(); us = np.frombuffer(f.read(8 * L * L), dtype="<f8").reshape(L, L).copy()
A, KAPPA, NF, Z, QS = hdr
ax = np.arange(L); ax = np.where(ax <= L // 2, ax, ax - L).astype(float); X, Y = np.meshgrid(ax, ax, indexing="xy")
r = np.hypot(X, Y)                                              # in units of a
fx = np.arange(L) - 0.5; fx = np.where(fx > 0.5 * L, fx - L, fx); FX, FY = np.meshgrid(fx, fx, indexing="xy")
d = np.sqrt(FX ** 2 + FY ** 2 + (Z / A) ** 2)                  # in units of a
w = lambda x: np.exp(-(x / a.rc) ** a.p)
pref = E2 / (KAPPA * A)
with np.errstate(divide="ignore", invalid="ignore"):
    nh = (1 - w(r)) * uh + w(r) * pref / r
nh[0, 0] = 0.0
ns = (1 - w(d)) * us + w(d) * pref / d
assert np.abs(nh - nh.T).max() < 1e-15 and np.abs(ns - ns.T).max() < 1e-15 and nh.min() >= 0 and ns.min() > 0
tmp = a.out + ".bin.tmp"
with open(tmp, "wb") as f:
    f.write(b"PWTB"); f.write(struct.pack("<i", L)); f.write(struct.pack("<5d", *hdr)); f.write(nh.astype("<f8").tobytes()); f.write(ns.astype("<f8").tobytes())
os.replace(tmp, a.out + ".bin")
np.savez_compressed(a.out + ".tmp.npz", Uh=nh, Us=ns, Uh_tf=uh, Us_tf=us, rc=a.rc, p=a.p, L=L); os.replace(a.out + ".tmp.npz", a.out + ".npz")
md5 = hashlib.md5(open(a.out + ".bin", "rb").read()).hexdigest()
print("L = %d  r_c = %.4f a  p = %g  e^2/(kappa a) = %.3f meV   %s.bin  md5 %s" % (L, a.rc, a.p, 1e3 * pref, os.path.basename(a.out), md5))
pairs = [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (4, 0), (5, 0), (6, 0), (8, 0), (10, 0), (15, 0)]
print("  U_h (meV)  " + "  ".join("(%d,%d) %.3f" % (p[0], p[1], 1e3 * nh[p[1], p[0]]) for p in pairs))
print("  TF  (meV)  " + "  ".join("(%d,%d) %.3f" % (p[0], p[1], 1e3 * uh[p[1], p[0]]) for p in pairs))
print("  U_s (meV)  nearest %.3f (TF %.3f); second shell %.3f (TF %.3f); third %.3f (TF %.3f)" % (1e3 * ns[0, 0], 1e3 * us[0, 0], 1e3 * ns[0, 2], 1e3 * us[0, 2], 1e3 * ns[2, 2], 1e3 * us[2, 2]))
print("  sums over the lattice: U_h %.4f eV (TF %.4f), U_s %.4f eV (TF %.4f); largest entries U_h %.3f, U_s %.3f meV" % (nh.sum(), uh.sum(), ns.sum(), us.sum(), 1e3 * nh.max(), 1e3 * ns.max()))
nhole = round(0.075 * L * L); nsr = round(0.15 * L * L)
print("  uniform estimate of the Coulomb energy at 0.075 localized holes per Cu: holes %.0f eV, holes-Sr %.0f eV, sum %.0f eV" % (0.5 * nhole * nhole * nh.sum() / L ** 2, -nhole * nsr * ns.sum() / L ** 2, 0.5 * nhole * nhole * nh.sum() / L ** 2 - nhole * nsr * ns.sum() / L ** 2))
