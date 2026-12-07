"""
Classical spring-mass model of the CuO2 plane (La2CuO4 / LSCO), normal modes, and the
distribution of nearest-neighbour bond lengths.

Cell: Cu at (0,0), O_x at (a/2,0), O_y at (0,a/2), and a rigid La2O2 block B (mass 2 M_La + 2 M_O)
riding at the Cu site (it represents the out-of-plane layers in the in-plane acoustic and
Cu-La optic motion).  In-plane displacements only: the flat plane has mirror symmetry z -> -z,
so z-motion decouples from in-plane motion at harmonic order.

Springs (energy per cell, u = displacement):
  K_s  : Cu-O bond stretch, (K_s/2) [(u_O - u_Cu).d^]^2, d^ = bond unit vector, 4 bonds/cell
  K_oo : O-O central spring between O_x and its 4 O_y neighbours (distance a/sqrt2), 4 per cell
  K_b  : Cu-O-Cu bending, (K_b/2)[u_O,perp - (u_Cu1,perp + u_Cu2,perp)/2]^2, 2 per cell
  K_B  : Cu-block relative spring, (K_B/2)|u_B - u_Cu|^2
  K_BB : block-block nearest-neighbour central spring, 2 per cell

Parameters are fixed by five mode energies (see the note):
  half-breathing at X = 70 meV (LSCO, x >= 0.15), breathing at M = 75 meV,
  O in-plane bending E_u at Gamma = 41.2 meV (332 cm^-1), Cu-La optic E_u at Gamma = 19.7 meV (159 cm^-1),
  zone-boundary acoustic E_u at X = 11.4 meV (92 cm^-1)   [DFT values: Jabusch, Dayal, Kemper, arXiv:2010.10553]


Purpose in the paper: the effective nearest-neighbour spring constant between Cu sites, k1_eff (key k1_eff of the
json output, 4.544 eV/A^2 = 7.28e4 dyn/cm), is the value K = 7.3e4 dyn/cm of Section I and of the caption of
Fig. fig:rho_lowT. It is obtained by eliminating the O atoms and the block statically.
Inputs:  none (the five mode energies are constants of the script)
Outputs: ../output/cuo2_springs_<stamp>.json and .npz, and three diagnostic plots cuo2_springs_*_<stamp>.png
         The stored result of the run of 2026-09-10: ../data/cuo2_springs_20260910-201512.json
Usage:   python3 src/cuo2_springs.py        (from the folder of this package item)
Authors: see the paper.
Units inside: K in eV/A^2, M in amu, lengths in A, energies in meV.  1 eV/A^2 = 1.602e4 dyn/cm.
"""
import os, time, json
import numpy as np
from scipy.optimize import fsolve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

STAMP = time.strftime("%Y%m%d-%H%M%S")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "output"); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 14, "axes.titlesize": 15, "axes.labelsize": 15,
                     "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12})

# ---------------- constants --------------------------------------------------------------
HBARC = 1973.269804      # eV A
AMU_EV = 931.494e6       # amu c^2 in eV
KBOLTZ = 0.08617333      # meV / K
C_MEV = 1e3 * 6.582119569e-16 * np.sqrt(1.602176634e-19 / 1e-20 / 1.66053907e-27)  # hbar*omega[meV] = C sqrt(K[eV/A^2]/M[amu])
EV_A2_TO_DYN_CM = 1.602176634e4
A_LAT = 3.807            # Cu-Cu distance in A (Cu-O1 = 1.9037 A, Hafliger et al. 2014)
D0 = A_LAT / 2
M_CU, M_O, M_LA = 63.546, 15.999, 138.905
M_B = 2 * M_LA + 2 * M_O
ATOMS = ["Cu", "Ox", "Oy", "B"]
POS = np.array([[0, 0], [0.5, 0], [0, 0.5], [0, 0]])          # fractional, units of a
MASS = np.array([M_CU, M_O, M_O, M_B])
NA = len(ATOMS)

def u2_prefactor(hw_meV, M_amu):
    """hbar/(2 M omega) in A^2 for hbar*omega in meV, M in amu"""
    return HBARC**2 / (2 * M_amu * AMU_EV * hw_meV * 1e-3)

def coth(x):
    return 1.0 / np.tanh(x)

# ---------------- generalized-spring terms -----------------------------------------------
def build_terms(Ks, Koo, Kb, KB, KBB):
    """each term: (K, [(atom, cell offset (ints), coefficient vector), ...]); E = K/2 (sum c.u)^2"""
    T = []
    ex, ey = np.array([1.0, 0]), np.array([0, 1.0])
    # Cu-O stretch: Cu(R)-Ox(R), Cu(R)-Ox(R-x), Cu(R)-Oy(R), Cu(R)-Oy(R-y)
    T += [(Ks, [(1, (0, 0), ex), (0, (0, 0), -ex)]),
          (Ks, [(0, (0, 0), ex), (1, (-1, 0), -ex)]),
          (Ks, [(2, (0, 0), ey), (0, (0, 0), -ey)]),
          (Ks, [(0, (0, 0), ey), (2, (0, -1), -ey)])]
    # O-O central: Ox(R) at (1/2,0) with Oy at (0,1/2)+R', R' in {(0,0),(1,0),(0,-1),(1,-1)}
    for off in [(0, 0), (1, 0), (0, -1), (1, -1)]:
        rOy = POS[2] + np.array(off); d = rOy - POS[1]; dh = d / np.linalg.norm(d)
        T.append((Koo, [(2, off, dh), (1, (0, 0), -dh)]))
    # bending: Ox transverse (y) vs mean of Cu(R), Cu(R+x); Oy transverse (x) vs Cu(R), Cu(R+y)
    T += [(Kb, [(1, (0, 0), ey), (0, (0, 0), -0.5 * ey), (0, (1, 0), -0.5 * ey)]),
          (Kb, [(2, (0, 0), ex), (0, (0, 0), -0.5 * ex), (0, (0, 1), -0.5 * ex)])]
    # Cu-block relative spring (x and y)
    T += [(KB, [(3, (0, 0), ex), (0, (0, 0), -ex)]), (KB, [(3, (0, 0), ey), (0, (0, 0), -ey)])]
    # block-block NN central
    T += [(KBB, [(3, (1, 0), ex), (3, (0, 0), -ex)]), (KBB, [(3, (0, 1), ey), (3, (0, 0), -ey)])]
    return T

def dyn(q, terms):
    """dynamical matrix (2NA x 2NA), q in units 1/a (so phases use fractional positions * 2pi... no: q is in radians per a)"""
    D = np.zeros((2 * NA, 2 * NA), dtype=complex)
    for K, lst in terms:
        for (j, Rj, cj) in lst:
            rj = POS[j] + np.array(Rj)
            for (l, Rl, cl) in lst:
                rl = POS[l] + np.array(Rl)
                ph = np.exp(1j * (q[0] * (rl[0] - rj[0]) + q[1] * (rl[1] - rj[1])))
                blk = K * np.outer(cj, cl) * ph / np.sqrt(MASS[j] * MASS[l])
                D[2*j:2*j+2, 2*l:2*l+2] += blk
    return D

def modes(q, terms):
    D = dyn(q, terms); w2, e = np.linalg.eigh(0.5 * (D + D.conj().T))
    hw = np.sign(w2) * C_MEV * np.sqrt(np.abs(w2))
    return hw, e

def weight(e, atom, comp):
    """squared weight of eigenvector column(s) on atom/component"""
    return np.abs(e[2 * atom + comp, :])**2

GAMMA = np.array([0.0, 0.0]); X = np.array([np.pi, 0.0]); Mpt = np.array([np.pi, np.pi])

def targets(p):
    Ks, Koo, Kb, KB, KBB = p
    T = build_terms(Ks, Koo, Kb, KB, KBB)
    hwX, eX = modes(X, T); hwM, eM = modes(Mpt, T); hwG, eG = modes(GAMMA, T)
    # half-breathing at X: max weight on Ox,x
    hb = hwX[np.argmax(weight(eX, 1, 0))]
    # breathing at M: max weight on Ox,x + Oy,y among modes with those in phase (take max of sum)
    br = hwM[np.argmax(weight(eM, 1, 0) + weight(eM, 2, 1))]
    # Gamma, x-polarized: O bending = max weight on Oy,x ; Cu-B optic = max weight on B,x among nonzero
    bend = hwG[np.argmax(weight(eG, 2, 0))]
    wB = weight(eG, 3, 0).copy(); wB[np.abs(hwG) < 0.5] = 0; cub = hwG[np.argmax(wB)]
    # zone-boundary acoustic at X, x-polarized: lowest mode with weight on B,x
    wBX = weight(eX, 3, 0); idx = np.argsort(hwX); za = None
    for i in idx:
        if wBX[i] > 0.3 and hwX[i] > 0.1: za = hwX[i]; break
    if za is None: za = np.sort(hwX)[2]
    out = np.array([hb, br, bend, cub, za], dtype=float)
    return np.where(np.isfinite(out) & (out > 0), out, 1e-3)

TGT = np.array([70.0, 75.0, 41.2, 19.7, 11.4])
from scipy.optimize import brentq
# exact for this model: M_O w_X^2 = 2Ks + 2Koo (half-breathing), M_O w_M^2 = 2Ks + 4Koo (breathing); verified below
wX2 = (TGT[0] / C_MEV)**2 * M_O; wM2 = (TGT[1] / C_MEV)**2 * M_O
Koo = (wM2 - wX2) / 2; Ks = wX2 / 2 - Koo
Kb, KB, KBB = 0.3 * Ks, 5.0, 2.0
for it in range(6):    # sequential one-dimensional solves; each target is controlled mainly by one spring
    KB = brentq(lambda k: targets([Ks, Koo, Kb, k, KBB])[3] - TGT[3], 0.05, 60.0, xtol=1e-10)
    Kb = brentq(lambda k: targets([Ks, Koo, k, KB, KBB])[2] - TGT[2], 0.02, 60.0, xtol=1e-10)
    KBB = brentq(lambda k: targets([Ks, Koo, Kb, KB, k])[4] - TGT[4], 0.02, 60.0, xtol=1e-10)
P = np.array([Ks, Koo, Kb, KB, KBB])
TERMS = build_terms(*P)
got = targets(P)
print("fitted K (eV/A^2):", dict(zip(["Ks", "Koo", "Kb", "KB", "KBB"], np.round(P, 4))))
print("fitted K (1e4 dyn/cm):", np.round(P * EV_A2_TO_DYN_CM / 1e4, 3))
print("targets", TGT, "got", np.round(got, 3))

# analytic check of X and M formulas
hwX, eX = modes(X, TERMS); hwM, eM = modes(Mpt, TERMS)
print("check X half-breathing analytic", C_MEV * np.sqrt((2 * Ks + 2 * Koo) / M_O), "numeric", got[0])
print("check M breathing analytic", C_MEV * np.sqrt((2 * Ks + 4 * Koo) / M_O), "numeric", got[1])

# ---------------- dispersion along Gamma-X-M-Gamma ---------------------------------------
def path(n=120):
    segs = [(GAMMA, X), (X, Mpt), (Mpt, GAMMA)]; qs = []; s = [0.0]; lab = [0.0]
    for (a, b) in segs:
        for t in np.linspace(0, 1, n, endpoint=False):
            qs.append(a + t * (b - a))
        lab.append(lab[-1] + np.linalg.norm(b - a))
    qs.append(GAMMA); qs = np.array(qs)
    dist = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(qs, axis=0), axis=1))])
    return qs, dist, lab
qs, dist, lab = path()
W = np.array([modes(q, TERMS)[0] for q in qs])
print("min hw on path (meV):", W.min(), " (should be >= 0 up to 1e-6; two zeros at Gamma)")

# ---------------- mesh sums: Debye-Waller, bond-length variances, correlations -----------
L = 120
qgrid = 2 * np.pi * (np.arange(L) - L // 2) / L
QX, QY = np.meshgrid(qgrid, qgrid, indexing="ij")
Q = np.stack([QX.ravel(), QY.ravel()], axis=1)
HW = np.zeros((len(Q), 2 * NA)); E = np.zeros((len(Q), 2 * NA, 2 * NA), dtype=complex)
for i, q in enumerate(Q):
    HW[i], E[i] = modes(q, TERMS)
HW = np.maximum(HW, 1e-9)       # acoustic zeros at Gamma get no weight below (excluded)
acoustic0 = HW < 1e-3

def mode_var(T):
    """<|Q|^2> factor: hbar/(2 omega) coth(hbar omega/2kT), returned as A^2 * amu (multiply by |e|^2/M)"""
    s = HBARC**2 / (2 * AMU_EV * HW * 1e-3)      # A^2 amu
    if T > 0:
        s = s * coth(HW / (2 * KBOLTZ * T))
    s[acoustic0] = 0.0
    return s

def mode_var_classical(T):
    s = (KBOLTZ * T * 1e-3) * HBARC**2 / (AMU_EV * (HW * 1e-3)**2)   # kT/(M w^2) = kT hbar^2/(M (hbar w)^2), A^2 amu
    s[acoustic0] = 0.0
    return s

def amp(term_list):
    """complex amplitude f(q,nu) = sum_j c_j . e_j(q,nu) e^{i q r_j} / sqrt(M_j) for a linear combination"""
    f = np.zeros((len(Q), 2 * NA), dtype=complex)
    for (j, Rj, cj) in term_list:
        rj = POS[j] + np.array(Rj)
        ph = np.exp(1j * (Q[:, 0] * rj[0] + Q[:, 1] * rj[1]))
        f += (cj[0] * E[:, 2 * j, :] + cj[1] * E[:, 2 * j + 1, :]) * ph[:, None] / np.sqrt(MASS[j])
    return f

def cov(fA, fB, s):
    return np.sum(np.real(fA * np.conj(fB)) * s) / len(Q)

ex, ey = np.array([1.0, 0]), np.array([0, 1.0])
f_Cux = amp([(0, (0, 0), ex)]); f_Cuy = amp([(0, (0, 0), ey)])
f_Oxx = amp([(1, (0, 0), ex)]); f_Oxy = amp([(1, (0, 0), ey)])
f_Bx = amp([(3, (0, 0), ex)])
f_d1 = amp([(1, (0, 0), ex), (0, (0, 0), -ex)])            # Cu(R)-Ox(R) bond length change
f_d2 = amp([(0, (1, 0), ex), (1, (0, 0), -ex)])            # Ox(R)-Cu(R+x)
f_lx = amp([(0, (1, 0), ex), (0, (0, 0), -ex)])            # Cu-Cu along x
f_lx_next = amp([(0, (2, 0), ex), (0, (1, 0), -ex)])       # next collinear Cu-Cu bond
f_ly = amp([(0, (0, 1), ey), (0, (0, 0), -ey)])            # Cu-Cu along y at the same Cu
f_ly_far = amp([(0, (1, 1), ey), (0, (1, 0), -ey)])        # y bond at Cu(R+x)
f_lx_par = amp([(0, (1, 1), ex), (0, (0, 1), -ex)])        # parallel x bond one row up
f_dperp = amp([(1, (0, 0), ey), (0, (0, 0), -ey)])         # transverse relative displacement of Ox vs Cu

def stats(T, classical=False):
    s = mode_var_classical(T) if classical else mode_var(T)
    r = dict(T=T, classical=classical)
    r["U_Cu_x"] = cov(f_Cux, f_Cux, s); r["U_Ox_par"] = cov(f_Oxx, f_Oxx, s); r["U_Ox_perp"] = cov(f_Oxy, f_Oxy, s)
    r["U_B_x"] = cov(f_Bx, f_Bx, s)
    r["var_d"] = cov(f_d1, f_d1, s); r["cov_d1d2"] = cov(f_d1, f_d2, s)
    r["var_l"] = cov(f_lx, f_lx, s); r["cov_l_collinear"] = cov(f_lx, f_lx_next, s)
    r["cov_l_perp_sameCu"] = cov(f_lx, f_ly, s); r["cov_l_perp_farCu"] = cov(f_lx, f_ly_far, s)
    r["cov_l_parallel"] = cov(f_lx, f_lx_par, s); r["var_dperp"] = cov(f_dperp, f_dperp, s)
    r["sigma_d"] = np.sqrt(r["var_d"]); r["sigma_l"] = np.sqrt(r["var_l"])
    r["corr_d1d2"] = r["cov_d1d2"] / r["var_d"]; r["corr_l_collinear"] = r["cov_l_collinear"] / r["var_l"]
    r["corr_l_perp_sameCu"] = r["cov_l_perp_sameCu"] / r["var_l"]; r["corr_l_parallel"] = r["cov_l_parallel"] / r["var_l"]
    # hopping fluctuation: delta ln t = -alpha (delta d1 + delta d2)/d0 = -2 alpha delta l / a, alpha = 3.5
    alpha = 3.5
    r["dt_over_t_rms"] = 2 * alpha * r["sigma_l"] / A_LAT
    # second-order term in ln t: -(alpha/2)(x1^2 + x2^2), x_i = 2 delta d_i / a; its mean, magnitude
    r["second_order_shift"] = 4 * alpha * r["var_d"] / A_LAT**2
    return r

TEMPS = [15, 50, 100, 150, 200, 250, 290, 400]
S_q = [stats(T) for T in TEMPS]; S_c = [stats(T, classical=True) for T in TEMPS]
S0 = stats(0)

# effective Cu-only lattice: static elimination of O and B, D_eff(q) = D_CC - D_CO D_OO^{-1} D_OC, then
# read off the NN and NNN force constants by Fourier back-transform of the mass-weighted matrix
def d_eff(q):
    D = dyn(q, TERMS); D = 0.5 * (D + D.conj().T)
    iC = [0, 1]; iO = [2, 3, 4, 5, 6, 7]
    Dcc = D[np.ix_(iC, iC)]; Dco = D[np.ix_(iC, iO)]; Doo = D[np.ix_(iO, iO)]
    return (Dcc - Dco @ np.linalg.solve(Doo, Dco.conj().T)) * M_CU   # force-constant units eV/A^2

def ncell_fc(Rvec, L2=48):
    """real-space effective force constant block Phi(R) between Cu(0) and Cu(R)"""
    acc = np.zeros((2, 2), dtype=complex); n = 0
    for i in range(L2):
        for j in range(L2):
            q = 2 * np.pi * np.array([i, j]) / L2
            if np.allclose(q, 0): continue
            acc += d_eff(q) * np.exp(-1j * (q[0] * Rvec[0] + q[1] * Rvec[1])); n += 1
    return (acc / L2**2).real
Phi10 = ncell_fc((1, 0)); Phi11 = ncell_fc((1, 1)); Phi20 = ncell_fc((2, 0))
k1_eff = -Phi10[0, 0]; k1_perp = -Phi10[1, 1]; k2_eff = -(Phi11[0, 0] + Phi11[0, 1])  # central NNN: -Phi_xx - Phi_xy along (1,1)
print("effective Cu-only force constants (eV/A^2): NN longitudinal k1 =", k1_eff, " NN transverse =", k1_perp,
      " NNN (1,1) central k2 =", k2_eff, " (2,0) longitudinal =", -Phi20[0, 0])
print("adiabatic guess k1 = Ks/2 =", Ks / 2)

# ---------------- DOS and projected DOS ----------------------------------------------
edges = np.linspace(0, 95, 191); Ec = 0.5 * (edges[1:] + edges[:-1])
wCu = (weight_all := np.abs(E)**2)[:, 0, :] + weight_all[:, 1, :]
wO = weight_all[:, 2, :] + weight_all[:, 3, :] + weight_all[:, 4, :] + weight_all[:, 5, :]
wB = weight_all[:, 6, :] + weight_all[:, 7, :]
dos_tot, _ = np.histogram(HW.ravel(), bins=edges); dos_Cu, _ = np.histogram(HW.ravel(), bins=edges, weights=wCu.ravel())
dos_O, _ = np.histogram(HW.ravel(), bins=edges, weights=wO.ravel()); dos_B, _ = np.histogram(HW.ravel(), bins=edges, weights=wB.ravel())
norm = len(Q) * (edges[1] - edges[0])

# ---------------- figures --------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(16, 6.5), gridspec_kw={"width_ratios": [2, 1]})
for b in range(W.shape[1]):
    ax[0].plot(dist, W[:, b], "k-", lw=1.6)
for x in lab: ax[0].axvline(x, color="gray", lw=0.7)
ax[0].set_xticks(lab); ax[0].set_xticklabels([r"$\Gamma$", "X", "M", r"$\Gamma$"]); ax[0].set_xlim(0, dist[-1])
ax[0].set_ylabel(r"$\hbar\omega$ (meV)"); ax[0].set_ylim(0, 92)
ax[0].set_title("In-plane modes of the CuO$_2$ + La$_2$O$_2$-block spring model")
for (yv, txt) in [(70, "half-breathing (X) 70"), (75, "breathing (M) 75"), (41.2, "O bending 41.2"), (19.7, "Cu-La optic 19.7"), (11.4, "ZB acoustic 11.4")]:
    ax[0].axhline(yv, color="C3", lw=0.6, ls=":")
    ax[0].text(dist[-1] * 1.005, yv, txt, fontsize=10, color="C3", va="center")
ax[1].plot(dos_tot / norm, Ec, "k-", lw=2, label="total"); ax[1].plot(dos_Cu / norm, Ec, "C0-", lw=1.8, label="Cu")
ax[1].plot(dos_O / norm, Ec, "C3-", lw=1.8, label="O (in-plane)"); ax[1].plot(dos_B / norm, Ec, "C2-", lw=1.8, label="La$_2$O$_2$ block")
ax[1].set_xlabel("modes per meV per cell"); ax[1].set_ylim(0, 92); ax[1].set_title("Density of modes, projected"); ax[1].legend()
fig.tight_layout(); p1 = os.path.join(OUT, f"cuo2_springs_dispersion_{STAMP}.png"); fig.savefig(p1, dpi=150); plt.close(fig)

fig, ax = plt.subplots(1, 3, figsize=(20, 6))
Tq = np.array(TEMPS); sd_q = np.array([s["sigma_d"] for s in S_q]); sd_c = np.array([s["sigma_d"] for s in S_c])
sl_q = np.array([s["sigma_l"] for s in S_q]); sl_c = np.array([s["sigma_l"] for s in S_c])
ax[0].plot(Tq, sd_q, "o-", color="C3", lw=2, label="Cu-O bond, quantum"); ax[0].plot(Tq, sd_c, "s--", color="C3", lw=1.5, label="Cu-O bond, classical")
ax[0].plot(Tq, sl_q, "o-", color="C0", lw=2, label="Cu-Cu distance, quantum"); ax[0].plot(Tq, sl_c, "s--", color="C0", lw=1.5, label="Cu-Cu distance, classical")
ax[0].set_xlabel("T (K)"); ax[0].set_ylabel(r"rms bond-length fluctuation ($\AA$)"); ax[0].set_title("Widths of the bond-length distributions"); ax[0].legend(); ax[0].set_ylim(0, None)
xx = np.linspace(-0.25, 0.25, 600)
for s, c, lab_ in [(S_q[0], "C3", "Cu-O, 15 K"), (S_q[6], "C3", "Cu-O, 290 K"), (S_q[0], "C0", "Cu-Cu, 15 K"), (S_q[6], "C0", "Cu-Cu, 290 K")]:
    sig = s["sigma_d"] if "Cu-O" in lab_ else s["sigma_l"]
    ax[1].plot(xx, np.exp(-xx**2 / (2 * sig**2)) / (sig * np.sqrt(2 * np.pi)), color=c, ls="-" if "15" in lab_ else "--", lw=2, label=f"{lab_}, $\\sigma$ = {sig:.3f} $\\AA$")
ax[1].set_xlabel(r"$\delta$(bond length) ($\AA$)"); ax[1].set_ylabel(r"probability density ($\AA^{-1}$)"); ax[1].set_title("Bond-length distributions (Gaussian, harmonic)"); ax[1].legend(fontsize=10)
UCu_q = np.array([s["U_Cu_x"] for s in S_q]); UOp = np.array([s["U_Ox_par"] for s in S_q]); UOt = np.array([s["U_Ox_perp"] for s in S_q])
ax[2].plot(Tq, 1e3 * UCu_q, "o-", color="C0", lw=2, label="Cu, in-plane (model)"); ax[2].plot(Tq, 1e3 * UOp, "o-", color="C3", lw=2, label="O1 along bond (model)")
ax[2].plot(Tq, 1e3 * UOt, "o-", color="C1", lw=2, label="O1 in-plane, transverse (model)")
ax[2].errorbar([15, 290], [1.4, 2.7], yerr=[0.1, 1.1], fmt="s", color="C0", ms=9, mfc="none", label="Cu, neutron (Häfliger 2014)")
ax[2].errorbar([15, 290], [2.4, 2.95], yerr=[0.4, 0.4], fmt="s", color="C3", ms=9, mfc="none", label="O1 along bond, neutron")
ax[2].errorbar([15, 290], [3.2, 6.15], yerr=[0.4, 0.4], fmt="s", color="C1", ms=9, mfc="none", label="O1 transverse, neutron")
ax[2].set_xlabel("T (K)"); ax[2].set_ylabel(r"$\langle u^2\rangle$ ($10^{-3}$ $\AA^2$)"); ax[2].set_title("Mean-square displacements (2D model: thermal part is size-dependent)"); ax[2].legend(fontsize=9); ax[2].set_ylim(0, None)
fig.tight_layout(); p2 = os.path.join(OUT, f"cuo2_springs_bonds_{STAMP}.png"); fig.savefig(p2, dpi=150); plt.close(fig)

# eigenvector pictures at X (half-breathing) and M (breathing) and Gamma bending
def draw_mode(ax, q, e_col, title, ncell=2):
    imax = np.argmax(np.abs(e_col)); ph0 = np.exp(1j * (q[0] * POS[imax // 2][0] + q[1] * POS[imax // 2][1]))
    e_col = e_col * np.exp(-1j * np.angle(e_col[imax] * ph0))   # global phase: largest displacement (with its Bloch phase) real
    for i in range(-1, ncell + 1):
        for j in range(-1, ncell + 1):
            for k in range(3):
                r = (POS[k] + np.array([i, j])) * A_LAT
                ph = np.exp(1j * (q[0] * (POS[k][0] + i) + q[1] * (POS[k][1] + j)))
                u = np.real(e_col[2 * k:2 * k + 2] * ph) / np.sqrt(MASS[k])
                u = u / 0.06 * 0.9
                col = "C0" if k == 0 else "C3"; ms = 14 if k == 0 else 10
                ax.plot(r[0], r[1], "o", color=col, ms=ms)
                if np.linalg.norm(u) > 0.05: ax.arrow(r[0], r[1], u[0], u[1], head_width=0.25, color="k", lw=1.2)
    ax.set_aspect("equal"); ax.set_xlim(-0.5 * A_LAT, (ncell + 0.5) * A_LAT); ax.set_ylim(-0.5 * A_LAT, (ncell + 0.5) * A_LAT)
    ax.set_title(title); ax.set_xticks([]); ax.set_yticks([])
hwG, eG = modes(GAMMA, TERMS)
fig, ax = plt.subplots(1, 3, figsize=(18, 6))
iX = np.argmax(weight(eX, 1, 0)); draw_mode(ax[0], X, eX[:, iX], f"X half-breathing, {hwX[iX]:.1f} meV")
iM = np.argmax(weight(eM, 1, 0) + weight(eM, 2, 1)); draw_mode(ax[1], Mpt, eM[:, iM], f"M breathing, {hwM[iM]:.1f} meV")
iG = np.argmax(weight(eG, 2, 0)); draw_mode(ax[2], GAMMA, eG[:, iG], f"$\\Gamma$ O bending (x-polarized), {hwG[iG]:.1f} meV")
fig.suptitle("Blue: Cu, red: O; arrows: in-plane displacement pattern (block not shown)", fontsize=13)
fig.tight_layout(); p3 = os.path.join(OUT, f"cuo2_springs_modes_{STAMP}.png"); fig.savefig(p3, dpi=150); plt.close(fig)

# ---------------- save ------------------------------------------------------------------
res = dict(stamp=STAMP, a=A_LAT, d0=D0, masses=dict(zip(ATOMS, MASS.tolist())),
           K_eV_A2=dict(zip(["Ks", "Koo", "Kb", "KB", "KBB"], P.tolist())),
           K_dyn_cm=dict(zip(["Ks", "Koo", "Kb", "KB", "KBB"], (P * EV_A2_TO_DYN_CM).tolist())),
           targets_meV=dict(zip(["hb_X", "br_M", "bend_G", "CuLa_G", "za_X"], TGT.tolist())), fitted_meV=got.tolist(),
           k1_eff=k1_eff, k1_perp=k1_perp, k2_eff=k2_eff, k20=-Phi20[0, 0],
           stats_quantum=S_q, stats_classical=S_c, stats_T0=S0, mesh=L)
p4 = os.path.join(OUT, f"cuo2_springs_{STAMP}.json")
json.dump(res, open(p4, "w"), indent=1, default=float)
np.savez(os.path.join(OUT, f"cuo2_springs_{STAMP}.npz"), path_dist=dist, path_W=W, labels=lab, Ec=Ec, dos_tot=dos_tot / norm,
         dos_Cu=dos_Cu / norm, dos_O=dos_O / norm, dos_B=dos_B / norm, K=P, TEMPS=TEMPS)
for s in [S0] + S_q:
    print(f"T={s['T']:4.0f} K  sigma_d={s['sigma_d']:.4f} A  sigma_l={s['sigma_l']:.4f} A  U_Cu={1e3*s['U_Cu_x']:.2f}  U_O|| ={1e3*s['U_Ox_par']:.2f}  U_O_perp={1e3*s['U_Ox_perp']:.2f} (1e-3 A^2)"
          f"  corr(d1,d2)={s['corr_d1d2']:+.3f}  corr(l,l collinear)={s['corr_l_collinear']:+.3f}  corr(l_x,l_y same Cu)={s['corr_l_perp_sameCu']:+.3f}  dt/t={s['dt_over_t_rms']:.3f}")
for s in S_c:
    print(f"classical T={s['T']:4.0f} K  sigma_d={s['sigma_d']:.4f}  sigma_l={s['sigma_l']:.4f}")
print(p1); print(p2); print(p3); print(p4)
