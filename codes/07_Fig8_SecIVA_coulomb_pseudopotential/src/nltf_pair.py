#!/usr/bin/env python3
"""nltf_pair.py: pair energies of fixed unit charges screened by itinerant carriers that cannot be depleted below zero
density (nonlinear Thomas-Fermi screening). Input of the table tables_L200_nltf (one of the six forms of the Coulomb
interaction of Fig. fig:dosstraight (a) of the paper). No table is read.

Purpose
  Model (lengths in a = 3.80 Angstrom, energies in eV, P = e^2/(kappa a) = 0.12631 eV):
  carriers of density n(r) = n0 + x(r) >= 0 in the plane, n0 = 0.075 per a^2, with a neutralizing uniform background;
  grand potential relative to the uniform state, for fixed external charges Z_e at R_e (height z_e):

      F[x] = Int d^2r x^2/(2 N_F) + (1/2) Int Int x(r) v(r - r') x(r') + Int x(r) V(r),
      v(r) = P/r,   V(r) = sum_e Z_e P / sqrt((r - R_e)^2 + z_e^2),   N_F = 4.5 per eV per a^2,
      minimized over x >= -n0 with Int x = -sum_e Z_e (the screening charge is complete).

  localized hole: Z = +1, z = 0;  Sr ion: Z = -1, z = 1.84 Angstrom.
  Without the bound x >= -n0 the minimum is linear Thomas-Fermi screening, q_s = 2 pi P N_F = 3.5714/a.

  Numerics: periodic box Lbox x Lbox, N x N nodes, h = Lbox/N; Coulomb sums in Fourier space, v(q) = 2 pi P/|q| for
  the wave vectors of the grid, v(0) = 0; external charges on nodes. Minimization: accelerated projected gradient
  steps (projection = shift and clip, which keeps x >= -n0 and the total charge), stopped when the conditions of the
  minimum hold to `tol`: g = x/N_F + v*x + V equal to one constant lam on the nodes with n > 0, g >= lam on the nodes
  with n = 0.

  Pair energies (periodic images included, negligible at these box sizes):
      two holes at d:      U(d)   = v_per(d) + F[two holes] - 2 F[one hole]
      hole and Sr ion:     U_s(rho) = v_per,z(rho) - (F[hole and ion] - F[hole] - F[ion])      (positive = attraction)
  v_per = periodic sum of P/r with its q = 0 term left out (Ewald sum); v_per,z the same for charges at heights 0, z.
  Test: the same formulas with the bound removed (the minimum is then explicit in Fourier space) against the closed
  form of linear Thomas-Fermi in the infinite plane.

  --rmax R takes every lattice displacement (i, j), 0 <= j <= i, up to distance R (two holes) and every shell
  (i + 1/2, j + 1/2) up to R (hole and Sr ion), for a table; --extra adds three configurations of three charges
  (test of how far the energy is a sum over pairs); every finished solve is written to <out>_parts/ and is skipped
  when the job is started again.

Inputs    none (options on the command line).
Outputs   <out prefix>.json (pair energies, linear and nonlinear, per grid) and the folder <out prefix>_parts/.
Usage     python3 src/nltf_pair.py <out prefix> --grids Lbox:N[,Lbox:N...] [--procs P] [--quick] [--tol 1e-7] [--rmax R] [--extra]
          The run of the paper's table: output/nltf_table_L128_N1024 --grids 128:1024 --rmax 14 --extra --procs 128 --tol 1e-8
Needs     numpy, scipy.
Authors: see the paper.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, argparse
import numpy as np
from scipy import special, integrate
import multiprocessing as mp

A_ANG, KAPPA, E2, ZSR, NF, N0 = 3.80, 30.0, 14.3996, 1.84, 4.5, 0.075
P = E2 / (KAPPA * A_ANG); QS = 2 * math.pi * P * NF; ZA = ZSR / A_ANG
PAIRS = [(1, 0), (1, 1), (2, 0), (2, 1), (2, 2), (3, 0), (4, 0), (5, 0), (6, 0), (8, 0)]
IONS = [(0.5, 0.5), (1.5, 0.5), (1.5, 1.5)]


def ops(Lbox, N):
    h = Lbox / N
    ky = 2 * math.pi * np.fft.fftfreq(N, d=h); kx = 2 * math.pi * np.fft.rfftfreq(N, d=h)
    KX, KY = np.meshgrid(kx, ky, indexing="xy"); q = np.hypot(KX, KY)
    vq = np.zeros_like(q); nz = q > 0; vq[nz] = 2 * math.pi * P / q[nz]
    return h, KX, KY, q, vq


def ext_hat(charges, h, KX, KY, q):
    """rfft2 of the external charge density on the nodes (charge/h^2 on one node; the ion carries exp(-q z))."""
    rho = np.zeros(q.shape, dtype=complex); ztot = 0
    for kind, x, y in charges:
        assert abs(x / h - round(x / h)) < 1e-9 and abs(y / h - round(y / h)) < 1e-9, "charge off the nodes"
        ph = np.exp(-1j * (KX * x + KY * y))
        if kind == "h": rho += ph; ztot += 1
        else: rho -= np.exp(-q * ZA) * ph; ztot -= 1
    return rho / h ** 2, ztot


def project(z, c, n0, s):
    """max(z - s, -n0) with the shift s that makes the mean equal to c."""
    for _ in range(60):
        y = z - s; free = y > -n0
        r = np.where(free, y, -n0).mean() - c
        if abs(r) < 1e-15: break
        s += r / max(free.mean(), 1e-12)
    return np.maximum(z - s, -n0), s


def energy(x, cx, V, h):
    return h * h * float((x * x).sum() / (2 * NF) + 0.5 * (x * cx).sum() + (x * V).sum())


def solve(Lbox, N, charges, n0=N0, tol=1e-7, maxit=40000, linear=False):
    t0 = time.time(); h, KX, KY, q, vq = ops(Lbox, N)
    rho, ztot = ext_hat(charges, h, KX, KY, q)
    V = np.fft.irfft2(vq * rho, s=(N, N)); c = -ztot / Lbox ** 2
    conv = lambda x: np.fft.irfft2(vq * np.fft.rfft2(x), s=(N, N))
    xh = -NF * vq * rho / (1 + NF * vq); xh[0, 0] = -ztot / h ** 2
    xlin = np.fft.irfft2(xh, s=(N, N))
    if linear:
        return {"F": energy(xlin, conv(xlin), V, h), "min_n_over_n0": float(1 + xlin.min() / n0), "seconds": time.time() - t0}
    lip = 1 / NF + float(vq.max())
    x, s = project(xlin, c, n0, 0.0); y = x.copy(); t = 1.0; it = 0; rf = rd = float("nan"); lam = 0.0
    while it < maxit:
        it += 1
        g = y / NF + conv(y) + V
        xn, s = project(y - g / lip, c, n0, s)
        dx = xn - x
        if float(((y - xn) * dx).sum()) > 0:
            t = 1.0; y = xn.copy()
        else:
            tn = 0.5 * (1 + math.sqrt(1 + 4 * t * t)); y = xn + ((t - 1) / tn) * dx; t = tn
        x = xn
        if it % 25 == 0:
            cx = conv(x); g = x / NF + cx + V; free = x > -n0 * (1 - 1e-12)
            lam = float(g[free].mean()); rf = float(np.abs(g[free] - lam).max())
            rd = float(max(0.0, (lam - g[~free]).max())) if (~free).any() else 0.0
            if rf < tol and rd < tol: break
    cx = conv(x); free = x > -n0 * (1 - 1e-12)
    out = {"F": energy(x, cx, V, h), "lam": lam, "iterations": it, "res_free": rf, "res_depleted": rd,
           "depleted_area": float((~free).sum() * h * h), "charge": float(x.sum() * h * h), "min_n_over_n0": float(1 + x.min() / n0),
           "max_n_over_n0": float(1 + x.max() / n0), "seconds": time.time() - t0}
    if len(charges) == 1 and charges[0][0] == "h":
        m = N // 2; out["profile_r"] = (np.arange(m) * h).tolist(); out["profile_axis"] = (1 + x[0, :m] / n0).tolist()
        out["profile_diag_r"] = (np.arange(m) * h * math.sqrt(2)).tolist(); out["profile_diag"] = (1 + x[np.arange(m), np.arange(m)] / n0).tolist()
        # screening charge inside radius R (fraction of the full charge), from the grid
        ax = np.arange(N) * h; ax = np.where(ax > Lbox / 2, ax - Lbox, ax); X, Y = np.meshgrid(ax, ax, indexing="xy"); R = np.hypot(X, Y)
        out["Q_inside"] = {("%.2f" % rr): float(-(x[R <= rr]).sum() * h * h) for rr in (0.5, 1.0, 1.5, 2.0, 2.06, 2.5, 3.0, 3.65, 4.0, 5.0, 6.0, 8.0, 10.0)}
    return out


def ewald(dx, dy, Lbox, eta_L=6.0):
    """Periodic sum of P/|d + R| over the images R of the box, q = 0 term left out."""
    eta = eta_L / Lbox; m = np.arange(-3, 4) * Lbox; RX, RY = np.meshgrid(m, m); r = np.hypot(dx + RX, dy + RY)
    real = float((special.erfc(eta * r) / r).sum())
    n = np.arange(-40, 41); GX, GY = np.meshgrid(2 * math.pi * n / Lbox, 2 * math.pi * n / Lbox); G = np.hypot(GX, GY); ok = G > 0
    rec = float((special.erfc(G[ok] / (2 * eta)) / G[ok] * np.cos(GX[ok] * dx + GY[ok] * dy)).sum()) * 2 * math.pi / Lbox ** 2
    return P * (real + rec - 2 * math.sqrt(math.pi) / (eta * Lbox ** 2))


def vper_z(dx, dy, Lbox, z=ZA):
    """Periodic sum of P/sqrt(|rho + R|^2 + z^2), q = 0 term left out: (1/A) sum_{G != 0} (2 pi P/G) exp(-G z) cos(G.rho)."""
    nmax = int(math.ceil(32.0 / z * Lbox / (2 * math.pi))); n = np.arange(-nmax, nmax + 1); g = 2 * math.pi * n / Lbox; tot = 0.0
    for gy in g:                                              # row by row: little memory
        G = np.hypot(g, gy); ok = G > 0
        tot += float((np.exp(-G[ok] * z) / G[ok] * np.cos(g[ok] * dx + gy * dy)).sum())
    return 2 * math.pi * P * tot / Lbox ** 2


def utf_hole(r):
    return P * (1.0 / r - 0.5 * math.pi * QS * (special.struve(0, QS * r) - special.y0(QS * r)))


def utf_ion(rho):
    return P * integrate.quad(lambda s: math.exp(-QS * s) * (ZA + s) / (rho * rho + (ZA + s) ** 2) ** 1.5, 0, 45 / QS, epsabs=1e-14, epsrel=1e-12, limit=400)[0]


def job(a):
    Lbox, N, name, charges, linear, tol, partdir = a
    part = os.path.join(partdir, "%s_L%g_N%d_%s.json" % (name, Lbox, N, "lin" if linear else "nl"))
    if os.path.exists(part):
        with open(part) as f:
            return json.load(f)
    r = solve(Lbox, N, charges, linear=linear, tol=tol, maxit=12000); r["name"] = name; r["Lbox"] = Lbox; r["N"] = N; r["linear"] = linear
    with open(part + ".tmp", "w") as f:
        json.dump(r, f)
    os.replace(part + ".tmp", part)
    return r


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("out"); ap.add_argument("--grids", default="32:256"); ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--quick", action="store_true"); ap.add_argument("--tol", type=float, default=1e-7)
    ap.add_argument("--rmax", type=float, default=0.0); ap.add_argument("--extra", action="store_true"); a = ap.parse_args()
    grids = [(float(g.split(":")[0]), int(g.split(":")[1])) for g in a.grids.split(",")]
    pairs = PAIRS[:3] if a.quick else PAIRS; ions = IONS[:1] if a.quick else IONS
    if a.rmax > 0:
        m = int(a.rmax) + 1
        pairs = sorted([(i, j) for i in range(m + 1) for j in range(i + 1) if 0 < i * i + j * j <= a.rmax ** 2], key=lambda d: (d[0] ** 2 + d[1] ** 2, d))
        ions = sorted([(i + 0.5, j + 0.5) for i in range(m + 1) for j in range(i + 1) if (i + 0.5) ** 2 + (j + 0.5) ** 2 <= a.rmax ** 2], key=lambda d: (d[0] ** 2 + d[1] ** 2, d))
    extras = [("tri_row1", [("h", 0.0, 0.0), ("h", 1.0, 0.0), ("h", 2.0, 0.0)]), ("tri_row2", [("h", 0.0, 0.0), ("h", 2.0, 0.0), ("h", 4.0, 0.0)]),
              ("hole_ion_hole", [("h", 0.0, 0.0), ("s", 0.5, 0.5), ("h", 2.0, 0.0)])] if a.extra else []
    partdir = a.out + "_parts"; os.makedirs(partdir, exist_ok=True)
    assert not os.path.exists(a.out + ".json"), "output exists"
    tasks = []
    for Lbox, N in grids:
        cfg = [("hole", [("h", 0.0, 0.0)]), ("ion", [("s", 0.5, 0.5)])]
        cfg += [("pair_%d_%d" % d, [("h", 0.0, 0.0), ("h", float(d[0]), float(d[1]))]) for d in pairs]
        cfg += [("holeion_%g_%g" % p, [("h", 0.0, 0.0), ("s", p[0], p[1])]) for p in ions]
        cfg += extras
        for name, ch in cfg:
            tasks.append((Lbox, N, name, ch, True, a.tol, partdir)); tasks.append((Lbox, N, name, ch, False, a.tol, partdir))
    tasks.sort(key=lambda t: -t[1])
    t0 = time.time(); res = []
    if a.procs > 1:
        with mp.get_context("fork").Pool(a.procs) as pool:
            for k, r in enumerate(pool.imap_unordered(job, tasks, chunksize=1)):
                res.append(r); print("[%d/%d] wall %.0fs  %s L=%g N=%d linear=%s it=%s" % (k + 1, len(tasks), time.time() - t0, r["name"], r["Lbox"], r["N"], r["linear"], r.get("iterations")), flush=True)
    else:
        for k, t in enumerate(tasks):
            r = job(t); res.append(r); print("[%d/%d] wall %.0fs  %s L=%g N=%d linear=%s it=%s" % (k + 1, len(tasks), time.time() - t0, r["name"], r["Lbox"], r["N"], r["linear"], r.get("iterations")), flush=True)
    get = lambda Lbox, N, name, lin: [r for r in res if r["Lbox"] == Lbox and r["N"] == N and r["name"] == name and r["linear"] == lin][0]
    summary = {"constants": {"P_eV": P, "qs_a": QS, "z_over_a": ZA, "N_F": NF, "n0": N0, "E_F_model_meV": 1e3 * N0 / NF, "tol_eV": a.tol}, "grids": []}
    for Lbox, N in grids:
        h = Lbox / N; g = {"Lbox": Lbox, "N": N, "h": h, "pairs": [], "ions": []}
        for lin in (True, False):
            F1 = get(Lbox, N, "hole", lin)["F"]; Fs = get(Lbox, N, "ion", lin)["F"]
            for d in pairs:
                U = ewald(float(d[0]), float(d[1]), Lbox) + get(Lbox, N, "pair_%d_%d" % d, lin)["F"] - 2 * F1
                g["pairs"].append({"d": list(d), "r": math.hypot(*d), "linear": lin, "U_meV": 1e3 * U, "U_TF_closed_meV": 1e3 * utf_hole(math.hypot(*d)), "bare_meV": 1e3 * P / math.hypot(*d),
                                   "depleted_area": get(Lbox, N, "pair_%d_%d" % d, lin).get("depleted_area")})
            for p in ions:
                rho = math.hypot(*p); U = vper_z(p[0], p[1], Lbox) - (get(Lbox, N, "holeion_%g_%g" % p, lin)["F"] - F1 - Fs)
                g["ions"].append({"rho": rho, "linear": lin, "U_meV": 1e3 * U, "U_TF_closed_meV": 1e3 * utf_ion(rho), "bare_meV": 1e3 * P / math.sqrt(rho * rho + ZA * ZA),
                                  "depleted_area": get(Lbox, N, "holeion_%g_%g" % p, lin).get("depleted_area")})
        one = get(Lbox, N, "hole", False)
        g["one_hole"] = {k: one[k] for k in one if not k.startswith("profile")}; g["one_hole"]["F_linear"] = get(Lbox, N, "hole", True)["F"]
        g["one_hole"]["depleted_radius"] = math.sqrt(one["depleted_area"] / math.pi)
        g["one_ion"] = {"F": get(Lbox, N, "ion", False)["F"], "F_linear": get(Lbox, N, "ion", True)["F"], "min_n_over_n0": get(Lbox, N, "ion", False)["min_n_over_n0"], "max_n_over_n0": get(Lbox, N, "ion", False)["max_n_over_n0"]}
        g["profile"] = {k: one[k] for k in one if k.startswith("profile")}
        g["ewald_test"] = abs(ewald(1.0, 0.0, Lbox, 6.0) - ewald(1.0, 0.0, Lbox, 9.0))
        if extras:
            g["extras"] = []
            for lin in (True, False):
                F1 = get(Lbox, N, "hole", lin)["F"]; Fs = get(Lbox, N, "ion", lin)["F"]
                U = lambda d: [x for x in g["pairs"] if x["d"] == list(d) and x["linear"] == lin][0]["U_meV"]
                Us = lambda rho: [x for x in g["ions"] if abs(x["rho"] - rho) < 1e-9 and x["linear"] == lin][0]["U_meV"]
                e1 = 1e3 * (2 * ewald(1.0, 0.0, Lbox) + ewald(2.0, 0.0, Lbox) + get(Lbox, N, "tri_row1", lin)["F"] - 3 * F1)
                e2 = 1e3 * (2 * ewald(2.0, 0.0, Lbox) + ewald(4.0, 0.0, Lbox) + get(Lbox, N, "tri_row2", lin)["F"] - 3 * F1)
                e3 = 1e3 * (ewald(2.0, 0.0, Lbox) - vper_z(0.5, 0.5, Lbox) - vper_z(1.5, 0.5, Lbox) + get(Lbox, N, "hole_ion_hole", lin)["F"] - 2 * F1 - Fs)
                s1 = 2 * U((1, 0)) + U((2, 0)); s2 = 2 * U((2, 0)) + U((4, 0)); s3 = U((2, 0)) - Us(math.hypot(0.5, 0.5)) - Us(math.hypot(1.5, 0.5))
                g["extras"].append({"linear": lin, "holes_at_0_1_2": [e1, s1], "holes_at_0_2_4": [e2, s2], "hole_ion_hole": [e3, s3]})
                print("  three charges (%s), meV: energy of the configuration | sum of its pair energies:  holes at 0, 1, 2: %.4f | %.4f;  holes at 0, 2, 4: %.4f | %.4f;  hole, ion at its first shell, hole two sites away: %.4f | %.4f" % (
                    "linear" if lin else "nonlinear", e1, s1, e2, s2, e3, s3), flush=True)
        summary["grids"].append(g)
        print("grid L = %g a, N = %d, h = a/%g: one hole F = %.4f meV (linear %.4f), depleted radius %.3f a, charge %.6f, iterations %d, residuals %.1e %.1e" % (
            Lbox, N, 1 / h, 1e3 * one["F"], 1e3 * g["one_hole"]["F_linear"], g["one_hole"]["depleted_radius"], one["charge"], one["iterations"], one["res_free"], one["res_depleted"]))
        print("  two holes: d, r/a | linear on the grid, closed form of Thomas-Fermi | nonlinear | bare   (meV)")
        for d in pairs:
            l = [x for x in g["pairs"] if x["d"] == list(d) and x["linear"]][0]; n = [x for x in g["pairs"] if x["d"] == list(d) and not x["linear"]][0]
            print("    (%d,%d) %.3f | %.4f  %.4f | %.4f | %.3f" % (d[0], d[1], l["r"], l["U_meV"], l["U_TF_closed_meV"], n["U_meV"], l["bare_meV"]))
        print("  hole and Sr ion: rho/a | linear on the grid, closed form | nonlinear | bare   (meV)")
        for p in ions:
            rho = math.hypot(*p); l = [x for x in g["ions"] if abs(x["rho"] - rho) < 1e-9 and x["linear"]][0]; n = [x for x in g["ions"] if abs(x["rho"] - rho) < 1e-9 and not x["linear"]][0]
            print("    %.4f | %.4f  %.4f | %.4f | %.3f" % (rho, l["U_meV"], l["U_TF_closed_meV"], n["U_meV"], l["bare_meV"]))
    summary["runs"] = [{k: r[k] for k in r if not k.startswith("profile") and k != "Q_inside"} for r in res]
    summary["seconds"] = time.time() - t0
    with open(a.out + ".json.tmp", "w") as f:
        json.dump(summary, f, indent=1)
    os.replace(a.out + ".json.tmp", a.out + ".json"); print("wrote", a.out + ".json", "wall %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
