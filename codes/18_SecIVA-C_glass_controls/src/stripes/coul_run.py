#!/usr/bin/env python
"""coul_run.py: run a program of the stripe glass with the wall term switched off.

Model of the sets WN1, WN1m (stripe glass with the effective Coulomb interaction alone):
    E = (1/2) sum_{i != j} h_i h_j U_ij - sum_{i,l} h_i Us_il
    h_i = 0, 1: hole on wall site i;  l: Sr ions;  U_ij, Us_il: the tables of the pseudopotential (eV, e^2/kappa
    included). This is Eq. (Ecl) of the paper without its last term sum_w (lam/2L)(N_w - nu0 L)^2, i.e. lam = 0.
    nu0 = 0.42 is kept only as the number of holes of the start (nu0 L per wall).

The programs of the stripe glass (sw_core.py, sw_cool.py in the folder 06_Fig7_SecIVA_stripe_glass_annealing/src,
dos_common.py, dos_moves.py, dos_hw.py in the folder 08_Fig9_SecIVA-B_stripe_glass_densities/src, multi_moves.py,
multi_merge.py in the folder 16_SecIVB-D_multihole_census/src/stripes) are imported from these folders (path lines
below); none is edited. They take lam from module constants. This wrapper sets these constants to 0 before the program
starts, checks that the change took effect, and then calls the program's main():
    sw_core.LAM = 0;  default lam of sw_core.Geometry = 0 (so c2 = lam/2L = 0);  dos_common.LAM = 0.

usage: python coul_run.py <program> [arguments of that program]
       <program> = sw_cool | dos_moves | dos_hw | multi_moves | multi_merge
Authors: see the paper.
"""
import os
for _k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"
import importlib
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
# the programs of the stripe glass are published once, in these folders of the folder codes
for _p in (("06_Fig7_SecIVA_stripe_glass_annealing", "src"), ("08_Fig9_SecIVA-B_stripe_glass_densities", "src"),
           ("16_SecIVB-D_multihole_census", "src", "stripes")):
    sys.path.insert(0, os.path.join(HERE, "..", "..", "..", *_p))
PROGRAMS = ("sw_cool", "cool_pilot", "dos_moves", "dos_hw", "multi_moves", "multi_merge")
STAMP = "coul_run 20261126-0125 (lam = 0)"


def switch_off_wall_term():
    """Set lam = 0 in the core and in the common module of the density programs; return the two modules."""
    import numpy as np
    import sw_core as sw
    sw.LAM = 0.0
    sw.Geometry.__init__.__defaults__ = (0.0, sw.NU0)
    small = dict(L=8, Uh=np.zeros((8, 8)), Us=np.zeros((8, 8)))
    geo = sw.Geometry(small)
    if geo.lam != 0.0 or geo.c2 != 0.0 or sw.LAM != 0.0:
        sys.exit("coul_run: the wall term is not switched off in sw_core")
    import dos_common as dc
    dc.LAM = 0.0
    if dc.LAM != 0.0:
        sys.exit("coul_run: the wall term is not switched off in dos_common")
    return sw, dc


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in PROGRAMS:
        sys.exit(__doc__)
    name = sys.argv[1]
    sw, dc = switch_off_wall_term()
    print("%s: program %s from %s; sw_core.LAM = %g eV, dos_common.LAM = %g eV (wall term off)" %
          (STAMP, name, HERE, sw.LAM, dc.LAM))
    sys.stdout.flush()
    sys.argv = [os.path.join(HERE, name + ".py")] + sys.argv[2:]
    mod = importlib.import_module(name)
    mod.main()


if __name__ == "__main__":
    main()
