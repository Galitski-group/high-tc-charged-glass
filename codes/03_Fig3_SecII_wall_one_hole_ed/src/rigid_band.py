"""Rigid-band estimate of wall formation from one-hole wall bands, with one or two species of wall states and no
interaction between the holes (module, imported by binding_analysis.py). The construction follows Eq. (13) of
A. L. Chernyshev, S. R. White and A. H. Castro Neto, Phys. Rev. B 65, 214527 (2002) (equation number as given
in the original version of this file, not verified).

All energies in t1, relative to the static references: wall holes relative to 3J/2 above the empty straight wall,
bulk holes relative to 2J above the Neel state (per hole). Formation function per wall site:
  f(nu) = J/2 - nu (J/2 + E_ref) + (1/L) sum over occupied wall states of their energy,
  E_ref = reference energy per bulk hole (dressed polaron E_sp, or half the bound-pair energy).
Composite band E_w(K) (hole at a step of the wall), K = pi (1 - q): occupied |q| < q_F, nu_comp = q_F (q in
units of pi); (1/L) sum = (1/pi) int_0^{pi nu} E_w dq, so that f = nu [e(nu) - E_ref] + J/2 (1 - nu) with e(nu)
the mean band energy per hole.
Dimer band E_d(K) (straight-wall, S = 0 sector), period pi in K, from its values at K = pi, 3pi/4, pi/2:
  E_d = A + B cos 2K + C cos 4K.
Two species: common chemical potential mu; composites fill up to E_w = mu, dimers fill E_d < mu.
nu_c = first zero of f(nu) (linear interpolation between grid points).

Inputs and outputs: none (functions only). Usage: see binding_analysis.py.
The function f_composite uses numpy.trapezoid (numpy 2.0 or later).

Authors: see the paper.
"""
import numpy as np


def comp_interp(qgrid, Ew):
    """monotone piecewise-linear E_w(q) on the grid (q in units of pi)"""
    q = np.asarray(qgrid, float); E = np.asarray(Ew, float)
    return lambda x: np.interp(x, q, E)


def f_composite(J, Eref, qgrid, Ew, nus):
    Eq = comp_interp(qgrid, Ew)
    out = []
    for nu in nus:
        x = np.linspace(0, nu, 401)
        kin = np.trapezoid(Eq(x), x)              # (1/pi) int_0^{pi nu} E dq = int_0^{nu} E(x) dx, x = q/pi
        out.append(0.5 * J - nu * (0.5 * J + Eref) + kin)
    return np.array(out)


def first_zero(nus, f):
    i = np.where(f < 0)[0]
    if len(i) == 0:
        return np.nan
    j = i[0]
    if j == 0:
        return nus[0]
    return nus[j - 1] - f[j - 1] * (nus[j] - nus[j - 1]) / (f[j] - f[j - 1])


def dimer_band(Ed_pi, Ed_3pi4, Ed_pi2):
    B = 0.5 * (Ed_pi - Ed_pi2); AC = 0.5 * (Ed_pi + Ed_pi2)
    A = 0.5 * (AC + Ed_3pi4); C = 0.5 * (AC - Ed_3pi4)
    return lambda K: A + B * np.cos(2 * K) + C * np.cos(4 * K)


def f_two_species(J, Eref, qgrid, Ew, Ed, nus, nK=4001, nmu=4001):
    """Ed: callable dimer band. Returns f(nu) on nus and the species densities."""
    qs = np.linspace(qgrid[0], qgrid[-1], 2001)
    Eq = comp_interp(qgrid, Ew)(qs)
    # the lowest S = 1 level is monotone in q up to the flat dimer-kink manifold; tiny non-monotone wiggles of the
    # manifold (unconverged, 1e-4) lie above the dimer band and are never filled: use the running maximum
    if np.any(np.diff(Eq) < -1e-3):
        raise ValueError("composite band not monotone on the grid")
    Eq = np.maximum.accumulate(Eq)
    K = np.linspace(-np.pi, np.pi, nK, endpoint=False)
    EdK = np.sort(Ed(K))
    mus = np.linspace(min(Eq[0], EdK[0]) - 1e-9, max(Eq[-1], EdK[-1]) + 1e-9, nmu)
    nu_tot, e_tot, nuc, nud = [], [], [], []
    cumq = np.concatenate(([0.0], np.cumsum(0.5 * (Eq[1:] + Eq[:-1]) * np.diff(qs))))
    cumd = np.concatenate(([0.0], np.cumsum(EdK))) / nK
    for mu in mus:
        qF = np.interp(mu, Eq, qs) if mu < Eq[-1] else qs[-1]
        if mu <= Eq[0]:
            qF = 0.0
        ec = np.interp(qF, qs, cumq)
        nd = np.searchsorted(EdK, mu) / nK
        ed = cumd[np.searchsorted(EdK, mu)]
        nuc.append(qF); nud.append(nd); nu_tot.append(qF + nd); e_tot.append(ec + ed)
    nu_tot = np.array(nu_tot); e_tot = np.array(e_tot)
    o = np.argsort(nu_tot); nu_tot, e_tot = nu_tot[o], e_tot[o]
    nuc = np.array(nuc)[o]; nud = np.array(nud)[o]
    ok = nu_tot <= qgrid[-1] + 1.0
    f = 0.5 * J - nus * (0.5 * J + Eref) + np.interp(nus, nu_tot[ok], e_tot[ok])
    return f, np.interp(nus, nu_tot, nuc), np.interp(nus, nu_tot, nud), (nu_tot.max() if len(nu_tot) else 0)
