"""Resistivity rho(T) of the breathing square lattice: Section I, Appendix A and the data of Fig. fig:rho_lowT.

Purpose
    Nearest-neighbour hopping t, nearest-neighbour central springs K.
    Exact kernel in bond-stretch variables (no 0/0 on the floppy lines):
      <|V_k'k|^2> = (t^2/(N xi^2)) (T/K) sum_{delta = x,y} |F_delta|^2 s(z_delta),  |F_delta|^2 = 2 + 2 cos((k+k').delta a),
      omega_delta(q) = 2 sqrt(K/M) |sin(q.delta a/2)|,  z = hbar omega/2T,  s = z^2/sinh^2 z (one-phonon), s = 1 (classical).
    Exact linearized Boltzmann equation on the Fermi surface (electron-like around Gamma for n_e = 0.85, nearest-neighbour band).
    Units: eV, Angstrom, K (k_B = 1); sheet resistance in h/e^2 per plane; bulk resistivity with planes 6.6 Angstrom apart.
Inputs
    none. Environment variable NPHI: number of points on the Fermi surface (default 1440, the value of the paper).
Outputs
    ../output/phonon_resistivity_nn_p<p>_xi<xi>_K<K>_<date-time>.npz   arrays Ts (K), rho_cl, rho_q (h/e^2 per plane),
                                                                       inv_tau_tr_q (eV), kx, ky (1/Angstrom), params (json text)
    ../output/phonon_resistivity_nn_..._<date-time>.json               the numbers quoted in the paper (see README.md)
    ../output/phonon_resistivity_nn_..._<date-time>.png and .pdf       a diagnostic plot, not a figure of the paper
    The stored result of the paper's run is ../data/phonon_resistivity_nn_p0.15_xi0.543_K4.56_20261006-170556.npz and .json.
Usage
    python3 src/phonon_resistivity_nn.py        (from the folder of this package item)
Authors: see the paper.
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "4")
import numpy as np
STAMP = time.strftime("%Y%m%d-%H%M%S")
HERE = os.path.dirname(os.path.abspath(__file__)); RES = os.path.join(HERE, "..", "output"); os.makedirs(RES, exist_ok=True)
kB = 8.617333e-5; hbar = 6.582119e-16; amu = 1.66054e-27/1.602177e-19*1e-20
a = 3.80; xi = a/7; t = 0.43; p = 0.15; ne = 1 - p
K = 7.3e4/1.602177e4; M = 63.546*amu; d_c = 6.6
NPHI = int(os.environ.get("NPHI", "1440"))
eps = lambda kx, ky: -2*t*(np.cos(kx*a) + np.cos(ky*a))
def vel(kx, ky): return 2*t*a*np.sin(kx*a), 2*t*a*np.sin(ky*a)
def fermi_energy(ne, ng=1600):
    k = (np.arange(ng)+0.5)/ng*2*np.pi/a - np.pi/a; KX, KY = np.meshgrid(k, k, indexing="ij")
    E = np.sort(eps(KX, KY).ravel()); i = int(round(ne/2*E.size)) - 1; return 0.5*(E[i]+E[i+1])
EF = fermi_energy(ne)
def fermi_surface(nphi):   # radial from Gamma (electron-like surface, EF < 0)
    ph = (np.arange(nphi)+0.5)*2*np.pi/nphi; kx = np.empty(nphi); ky = np.empty(nphi); c = np.pi/a
    for i, f_ in enumerate(ph):
        ux, uy = np.cos(f_), np.sin(f_)
        rmax = min(c/abs(ux) if abs(ux) > 1e-12 else 1e9, c/abs(uy) if abs(uy) > 1e-12 else 1e9)
        f = lambda r: eps(r*ux, r*uy) - EF; lo, hi = 0.0, rmax; flo = f(lo)
        assert flo*f(hi) < 0, "surface not closed around Gamma"
        for _ in range(60):
            mid = 0.5*(lo+hi)
            if f(mid)*flo > 0: lo, flo = mid, f(mid)
            else: hi = mid
        kx[i], ky[i] = 0.5*(lo+hi)*ux, 0.5*(lo+hi)*uy
    return kx, ky
kx, ky = fermi_surface(NPHI)
dl = 0.5*np.hypot(np.roll(kx,-1)-np.roll(kx,1), np.roll(ky,-1)-np.roll(ky,1))
vx, vy = vel(kx, ky); vabs = np.hypot(vx, vy)
KX, KXP = np.meshgrid(kx, kx, indexing="ij"); KY, KYP = np.meshgrid(ky, ky, indexing="ij")
F2x = 2 + 2*np.cos((KX+KXP)*a); F2y = 2 + 2*np.cos((KY+KYP)*a)
omx = 2*np.sqrt(K/M)*np.abs(np.sin((KXP-KX)*a/2)); omy = 2*np.sqrt(K/M)*np.abs(np.sin((KYP-KY)*a/2))
def sfun(om, T):
    z = hbar*om/(2*kB*T); out = np.ones_like(z); m = z > 1e-8; out[m] = (z[m]/np.sinh(z[m]))**2; return out
def solve(T, quantum):
    sx = sfun(omx, T) if quantum else 1.0; sy = sfun(omy, T) if quantum else 1.0
    kern = (t**2/xi**2)*(kB*T/K)*(F2x*sx + F2y*sy)          # N <|V|^2>, eV^2
    W = (a**2/(2*np.pi))*kern*(dl/vabs)[None, :]; np.fill_diagonal(W, 0.0)
    Mm = np.diag(W.sum(1)) - W; Lam = np.linalg.lstsq(Mm, vx, rcond=None)[0]
    sigma = (1/np.pi)*np.sum(dl*vx*Lam/vabs)                 # e^2/h
    inv_tau_tr = np.sum(dl*vx**2/vabs)/np.sum(dl*vx*Lam/vabs)  # eV
    return 1/sigma, inv_tau_tr
Ts = np.logspace(np.log10(3.0), 3.0, 100)
rho_cl = np.array([solve(T, False)[0] for T in Ts]); rq = np.array([solve(T, True) for T in Ts]); rho_q, itr_q = rq[:,0], rq[:,1]
C = rho_cl[-1]/Ts[-1]
# closed form check
from scipy.special import ellipk, ellipe
kap2 = 1 - EF**2/(16*t**2); Kk, Ek = ellipk(kap2), ellipe(kap2)
Fcf = (Ek - (1-kap2)*Kk)/(Kk + Ek); rho_cf = kB*1.0/(4*K*xi**2*Fcf)   # per K
muohm = 25812.807*d_c*1e-8*1e6
ls = np.gradient(np.log(rho_q), np.log(Ts))
def crossing(y, tgt, x):
    for i in range(len(y)-1):
        if (y[i]-tgt)*(y[i+1]-tgt) <= 0 and y[i] != y[i+1]: return float(x[i] + (tgt-y[i])*(x[i+1]-x[i])/(y[i+1]-y[i]))
    return float("nan")
out = dict(t=t, xi=xi, K_eV_A2=K, K_dyn_cm=K*1.602177e4, M_amu=63.546, a=a, p=p, ne=ne, EF_eV=EF, NPHI=NPHI,
           kappa2=kap2, F=Fcf, slope_cl_numeric_h_e2_per_K=C, slope_cl_closed_form=rho_cf, ratio=C/rho_cf,
           slope_cl_muohm_cm_per_K=C*muohm, rho_cl_300K_muohm_cm=300*C*muohm,
           hbar_over_tau_tr_300K_over_T=float(solve(300.0, False)[1]/(kB*300)),
           hbar_omega_max_meV=1e3*hbar*2*np.sqrt(K/M), T_logslope_1p5_K=crossing(ls, 1.5, Ts),
           T_ratio_0p9_K=crossing(rho_q/rho_cl, 0.9, Ts), T_ratio_0p5_K=crossing(rho_q/rho_cl, 0.5, Ts),
           ratio_q_cl_at=[(float(T), float(np.interp(T, Ts, rho_q/rho_cl))) for T in (10, 30, 50, 100, 150, 200, 300, 500, 1000)],
           logslope_at=[(float(T), float(np.interp(T, Ts, ls))) for T in (5, 10, 20, 50, 100, 200, 300, 1000)],
           wt_over_t_300K=np.sqrt(kB*300/K)/xi)
for k_, v_ in out.items(): print(f"{k_:30s} {v_}")
stem = os.path.join(RES, f"phonon_resistivity_nn_p{p:g}_xi{xi:.3f}_K{K:.2f}_{STAMP}")
with open(stem+".npz.tmp", "wb") as f: np.savez(f, Ts=Ts, rho_cl=rho_cl, rho_q=rho_q, inv_tau_tr_q=itr_q, kx=kx, ky=ky, params=json.dumps(out))
os.replace(stem+".npz.tmp", stem+".npz"); json.dump(out, open(stem+".json", "w"), indent=1)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 13})
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
for A_ in ax:
    A_.plot(Ts, rho_cl*muohm, color="C0", lw=2, label="equipartition (frozen lattice)")
    A_.plot(Ts, rho_q*muohm, color="C3", lw=2, ls="--", label="one-phonon weight")
    A_.set_xlabel("T (K)"); A_.set_ylabel(r"$\rho$ ($\mu\Omega\,$cm)"); A_.grid(alpha=.3)
ax[0].set_xlim(0, 1000); ax[0].set_ylim(0, 1.05*rho_cl[-1]*muohm); ax[0].legend(frameon=False)
ax[1].set_xscale("log"); ax[1].set_yscale("log"); ax[1].set_xlim(3, 1000); ax[1].set_ylim(rho_q[0]*muohm*0.5, rho_cl[-1]*muohm*2)
ax[1].text(0.05, 0.9, r"$\rho\propto T^2$ below, $\propto T$ above", transform=ax[1].transAxes)
fig.suptitle(rf"$t={t}$ eV, $\xi=a/7$, $K={K*1.602177e4:.1e}$ dyn/cm, Cu mass, $n_e={ne}$", fontsize=11)
fig.tight_layout(); fig.savefig(stem+".png", dpi=160); fig.savefig(stem+".pdf")
print("saved", stem+".png")
