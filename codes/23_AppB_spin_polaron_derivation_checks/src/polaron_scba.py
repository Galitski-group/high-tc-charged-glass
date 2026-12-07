"""Self-consistent Born approximation (SCBA) for one hole in the t-J model with hoppings t1, t2, t3 at T = 0:
band of the spin polaron, quasiparticle weight, and a test of one-magnon emission (Appendix B of the paper).

Units t1 = 1, a = 1, hbar = 1.
  H = - sum t_ij P c+_is c_js P + J sum_<ij> (S_i.S_j - n_i n_j/4); slave fermion P c_is P = h+_i b_is, hole hop +t_ij.
  B sublattice rotated by pi about x; linear Holstein-Primakoff a_i; Bogoliubov a_q = u_q alpha_q + v_q alpha+_{-q}:
  H_eff = sum_k eps0(k) h+_k h_k + sum_q omega_q alpha+_q alpha_q + N^-1/2 sum_{k,q} [M(k,q) h+_{k-q} h_k alpha+_q + h.c.]
  eps0(k) = 4 t2 cos kx cos ky + 2 t3 (cos 2kx + cos 2ky)
  omega_q = 2 J nu_q, nu_q = sqrt(1 - gamma_q^2), gamma_q = (cos qx + cos qy)/2
  u_q = sqrt((1+nu_q)/(2 nu_q)), v_q = -sgn(gamma_q) sqrt((1-nu_q)/(2 nu_q))
  M(k,q) = 4 t1 (u_q gamma_{k-q} + v_q gamma_k)      (q = 0 and q = (pi,pi) dropped: M -> 0 there)
SCBA: G(k,w) = 1/(w + i eta - eps0(k) - Sigma(k,w)),  Sigma(k,w) = (1/N) sum_q M(k,q)^2 G(k-q, w - omega_q).
T = 0, one hole: Sigma(w) needs G only at w - omega_q < w, so the equations are solved exactly on the frequency
grid by marching upward from wmin (no iteration). G between grid points: linear interpolation. G below wmin:
bare propagator (default) or zero (--pad zero), used to test sensitivity.
Ising check (--ising): u = 1, v = 0, omega = 2J gives Sigma(w) = 4 t1^2 G(w - 2J), a chain with hops 2 t1 and levels 2 J l.

 - k-grid shifted by (sx, sy) grid units, q-grid unshifted: k - q stays on the shifted grid, so each shift is an independent
   self-consistent SCBA at the same q-discretization; several shifts give E(k) on a finer mesh.
 - quasiparticle energy from the lowest peak of A(k,w) = -Im G/pi (primary) and from the lowest upward zero of
   D(w) = w - eps0 - Re Sigma (check); half width at half maximum Gam_k of that peak; Z_root = 1/D'(E_k);
   Z_lor = pi Gam_k A_max (equal to Z for an isolated Lorentzian peak).
 - one-magnon emission test on the grid: Dem_k = min over q of (E_{k-q} + omega_q) - E_k; Dem_k < 0 means the
   quasiparticle at k can emit one magnon (energy and momentum conserved within the grid).
 - A(k,w) saved (float32) on the window [E_min - 0.3, E_min + 1.3] for all k.
Options:
 --wscale X : magnon energies omega_q -> X omega_q (X = c_QMC/c_LSW = 1.6586/sqrt(2) = 1.1728 for the spin-wave
              velocity of Jiang and Wiese, Phys. Rev. B 83, 155120 (2011)); vertex M(k,q) unchanged.
 --qcut L   : magnons with min(|q|, |q - Q|) < L dropped from Sigma (|.| = periodic distance on the zone), to size the part
              of the dressing carried by soft magnons.

Inputs:  none (parameters on the command line).
Outputs: ../output/numerics_scba_20261015-016500_<tag>.json and .npz
Usage:   python3 src/polaron_scba.py L J t2 t3 eta dw wmin wmax sx sy tag [--ising] [--pad zero] [--wscale X] [--qcut L]
         (from the folder that holds src/; see README.md for the parameters of the stored runs)
Authors: see the paper.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, time
import numpy as np

STAMP = "20261015-016500"
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "output"); os.makedirs(OUT, exist_ok=True)


def setup(L, J, t2, t3, sx, sy, ising, wscale=1.0, qcut=0.0):
    n = np.arange(L)
    ix, iy = np.repeat(n, L), np.tile(n, L)              # flat index = ix*L + iy
    kx, ky = 2 * np.pi * (ix + sx) / L, 2 * np.pi * (iy + sy) / L
    qx, qy = 2 * np.pi * ix / L, 2 * np.pi * iy / L
    N = L * L
    gk = 0.5 * (np.cos(kx) + np.cos(ky))
    gq = 0.5 * (np.cos(qx) + np.cos(qy))
    eps0 = 4 * t2 * np.cos(kx) * np.cos(ky) + 2 * t3 * (np.cos(2 * kx) + np.cos(2 * ky))
    if ising:
        u, v, w = np.ones(N), np.zeros(N), np.full(N, 2 * J)
        valid = np.ones(N, bool)
    else:
        nu = np.sqrt(np.clip(1 - gq ** 2, 0, None))
        valid = nu > 1e-9
        u, v = np.zeros(N), np.zeros(N)
        u[valid] = np.sqrt((1 + nu[valid]) / (2 * nu[valid]))
        v[valid] = -np.sign(gq[valid]) * np.sqrt((1 - nu[valid]) / (2 * nu[valid]))
        w = 2 * J * nu * wscale
        if qcut > 0:
            def pdist(a, b):
                return np.hypot(np.angle(np.exp(1j * (qx - a))), np.angle(np.exp(1j * (qy - b))))
            valid = valid & (np.minimum(pdist(0.0, 0.0), pdist(np.pi, np.pi)) >= qcut)
    p = ((ix[:, None] - ix[None, :]) % L) * L + (iy[:, None] - iy[None, :]) % L     # index of k - q, shape (k, q)
    M = 4.0 * (u[None, :] * gk[p] + v[None, :] * gk[:, None])
    W = M ** 2 / N
    W[:, ~valid] = 0.0
    return dict(L=L, N=N, kx=kx, ky=ky, eps0=eps0, w=w, p=p, W=W, valid=valid)


def scba(S, wg, eta, pad):
    N, Nw, dw = S["N"], len(wg), wg[1] - wg[0]
    s = S["w"] / dw
    nq = np.floor(s).astype(int)
    f = s - nq
    if np.any(nq[S["valid"]] < 1):
        raise ValueError("dw too coarse: some omega_q < dw")
    Np = int(nq.max()) + 2
    G = np.zeros((N, Np + Nw), complex)
    if pad == "bare":
        wp = wg[0] - dw * np.arange(Np, 0, -1)
        G[:, :Np] = 1.0 / (wp[None, :] + 1j * eta - S["eps0"][:, None])
    Gf = G.reshape(-1)
    base = S["p"] * (Np + Nw) + Np - nq[None, :]
    W1, W2 = S["W"] * (1 - f)[None, :], S["W"] * f[None, :]
    Sig = np.zeros((N, Nw), complex)
    e0 = S["eps0"]
    for j in range(Nw):
        idx = base + j
        sg = (W1 * Gf[idx] + W2 * Gf[idx - 1]).sum(1)
        Sig[:, j] = sg
        G[:, Np + j] = 1.0 / (wg[j] + 1j * eta - e0 - sg)
    return G[:, Np:].copy(), Sig


def quasiparticle(S, wg, G, Sig):
    dw = wg[1] - wg[0]
    D = wg[None, :] - S["eps0"][:, None] - Sig.real
    A = -G.imag / np.pi
    N = S["N"]
    Er, Zr, Ep, Gam, Zl, Amax = (np.full(N, np.nan) for _ in range(6))
    for k in range(N):
        c = np.where((D[k, :-1] < 0) & (D[k, 1:] >= 0))[0]
        if len(c):
            j = c[0]
            Er[k] = wg[j] - D[k, j] * dw / (D[k, j + 1] - D[k, j])
            lo, hi = max(j - 3, 0), min(j + 4, len(wg))
            Zr[k] = 1.0 / np.polyfit(wg[lo:hi], D[k, lo:hi], 1)[0]
        a = A[k]
        m = np.where((a[1:-1] > a[:-2]) & (a[1:-1] >= a[2:]) & (a[1:-1] > 0.02 * a.max()))[0]
        if not len(m):
            continue
        j = m[0] + 1
        den = a[j - 1] - 2 * a[j] + a[j + 1]
        Ep[k] = wg[j] + (0.5 * dw * (a[j - 1] - a[j + 1]) / den if den != 0 else 0.0)
        am = a[j] - 0.125 * (a[j - 1] - a[j + 1]) ** 2 / den if den != 0 else a[j]
        Amax[k] = am
        h = 0.5 * am
        jl = j
        while jl > 0 and a[jl] > h:
            jl -= 1
        jr = j
        while jr < len(a) - 1 and a[jr] > h:
            if a[jr + 1] > a[jr] and jr > j:          # rises again before reaching half maximum
                jr = -1
                break
            jr += 1
        if jl > 0 and jr > 0:
            wl = wg[jl] + dw * (h - a[jl]) / (a[jl + 1] - a[jl])
            wr = wg[jr - 1] + dw * (a[jr - 1] - h) / (a[jr - 1] - a[jr])
            Gam[k] = 0.5 * (wr - wl)
            Zl[k] = np.pi * Gam[k] * am
    return dict(E_root=Er, Z_root=Zr, E_peak=Ep, Gam=Gam, Z_lor=Zl, A_max=Amax)


def emission_test(S, E):
    """Dem_k = min_q (E_{k-q} + omega_q) - E_k over q with nonzero vertex."""
    Ekq = np.where(np.isfinite(E), E, np.inf)[S["p"]] + S["w"][None, :]
    Ekq[:, ~S["valid"]] = np.inf
    Ekq[S["W"] < 1e-12] = np.inf
    jq = np.argmin(Ekq, axis=1)
    return Ekq[np.arange(S["N"]), jq] - E, jq


def main():
    a = sys.argv[1:]
    L, J, t2, t3, eta, dw, wmin, wmax, sx, sy = (int(a[0]), *(float(x) for x in a[1:10]))
    tag = a[10]
    ising = "--ising" in a
    pad = "zero" if ("--pad" in a and a[a.index("--pad") + 1] == "zero") else "bare"
    wscale = float(a[a.index("--wscale") + 1]) if "--wscale" in a else 1.0
    qcut = float(a[a.index("--qcut") + 1]) if "--qcut" in a else 0.0
    t0 = time.time()
    S = setup(L, J, t2, t3, sx, sy, ising, wscale, qcut)
    wg = np.arange(wmin, wmax + 0.5 * dw, dw)
    G, Sig = scba(S, wg, eta, pad)
    tm = time.time() - t0
    qp = quasiparticle(S, wg, G, Sig)
    E = qp["E_peak"]
    dem, jq = emission_test(S, E)
    imin = int(np.nanargmin(E))
    Emin = float(E[imin])
    win = (wg >= Emin - 0.3) & (wg <= Emin + 1.3)
    res = dict(stamp=STAMP, tag=tag, L=L, J=J, t1=1.0, t2=t2, t3=t3, eta=eta, dw=dw, wmin=wmin, wmax=wmax, shift=(sx, sy),
               ising=ising, pad=pad, wscale=wscale, qcut=qcut, n_q_dropped=int(np.sum(~S["valid"])), n_w=len(wg), seconds_march=tm,
               E_min_grid=Emin, k_min_grid=(float(S["kx"][imin]), float(S["ky"][imin])),
               Z_root_at_min=float(qp["Z_root"][imin]), Z_lor_at_min=float(qp["Z_lor"][imin]),
               Gam_at_min=float(qp["Gam"][imin]), E_max_peak=float(np.nanmax(E)),
               n_k_without_peak=int(np.sum(~np.isfinite(E))), n_k_emission_allowed=int(np.sum(dem < 0)),
               E_lowest_emitting=float(np.min(E[dem < 0])) if np.any(dem < 0) else None)
    res["seconds_total"] = time.time() - t0
    fn = os.path.join(OUT, f"numerics_scba_{STAMP}_{tag}")
    with open(fn + ".json.tmp", "w") as fh:
        json.dump(res, fh, indent=1)
    os.replace(fn + ".json.tmp", fn + ".json")
    np.savez(fn + ".tmp.npz", kx=S["kx"], ky=S["ky"], eps0=S["eps0"], omega_q=S["w"], dem=dem, jq_emit=jq,
             w_win=wg[win], A_win=(-G[:, win].imag / np.pi).astype(np.float32), **qp)
    os.replace(fn + ".tmp.npz", fn + ".npz")
    print(json.dumps(res))


if __name__ == "__main__":
    main()
