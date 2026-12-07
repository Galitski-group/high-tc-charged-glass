#!/usr/bin/env python
"""cool_lam.py: sw_cool.py with another value of the wall-term constant lam (eV), given in the variable SW_LAM.
Used for one control only (the 120 x 120 Thomas-Fermi run with lam scaled so that lam/L equals its 200 x 200 value).
sw_core.py and sw_cool.py are not changed: the constant is set in the loaded module before the run; the value is
recorded in set.json and in the meta array of every sample file. All other options as for sw_cool.py.
sw_core.py and sw_cool.py are imported from the folder 06_Fig7_SecIVA_stripe_glass_annealing/src (path line below).
Authors: see the paper."""
import os
import sys

# sw_core.py and sw_cool.py are published once, in the folder 06_Fig7_SecIVA_stripe_glass_annealing of the folder codes
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "06_Fig7_SecIVA_stripe_glass_annealing", "src"))
import sw_core as sw

sw.LAM = float(os.environ["SW_LAM"])
import sw_cool as sc

if __name__ == "__main__":
    print("cool_lam: lam = %.6f eV" % sw.LAM)
    sc.main()
