"""Checks of Sec. VII (Planckian universality): the plateau coefficient, the Lorentzian field distribution, and the effect of relaxation.

Purpose
    An independent numerical check. It is not the source of a number that the paper prints as computed.
    (1) alpha = pi^2/ln(d_max/d_min), Eq. (39) of the paper, evaluated for four decades of tunnel splittings (an example value).
    (2) Crossover when the half width eta of the distribution of asymmetries is finite: fraction of the plateau
        slope reached at a given eta/T (functions slope and rate_over_T), and the eta needed for 90, 95, 99 percent.
    (3) Field h_i = sum_j J_ij tau_j with J_ij = sin(theta_ij)/(pi r_ij^2), theta_ij uniform in (0, 2 pi), unit
        density of systems at random positions in a periodic box of N systems, tau_j = +-1. For independent signs
        the distribution of h is Lorentzian with half width 1 in the infinite plane (Eq. (37) in these units):
        the script samples the median of |h| and the fraction with |h| < 1/4 (ideal value (2/pi) arctan(1/4)).
    (4) The same after relaxation to a state stable against every single flip (tau_i h_i >= 0 for all i): the
        fraction at small |h| falls. Eq. (37) of the paper is the average over independent states, case (3).
        Case (4) is an additional result that the paper does not use.
    The entry AG_Tc_ratio_alpha_1 of the output is not used by the paper.
Inputs
    none (random seeds 77391 + N, N = 64 and 144, 240 boxes each)
Outputs
    ../output/verification.json
    The stored result of the run of 2026-12-03: ../data/verification_20261203.json
Usage
    python3 src/check_field_distribution.py
Authors: see the paper.
"""
from pathlib import Path
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import digamma

pi = math.pi

def avg(func):
    def integrand(x):
        return x / math.sinh(x) * func(x)
    return quad(integrand, 0, 60, epsabs=1e-12)[0] / (pi*pi/4)

def slope(width_over_T):
    return avg(lambda x: 1 / (1+(x/width_over_T)**2))

def rate_over_T(width_over_T):
    return avg(lambda x: math.atan(x/width_over_T) / (x/width_over_T))

def sample_fields(N, repetitions, seed):
    # Area=N, density=1. Symmetric pair marks sampled independently and frozen.
    # A=1/pi makes the infinite-plane field HWHM one.
    rng=np.random.default_rng(seed)
    events=[[],[]]
    medians=[[],[]]
    for _ in range(repetitions):
        pos=rng.random((N,2))
        disp=pos[:,None,:]-pos[None,:,:]
        disp-=np.rint(disp)
        r2=N*np.sum(disp**2,axis=-1)
        np.fill_diagonal(r2,np.inf)
        Jij=np.triu(np.sin(rng.uniform(0,2*pi,size=(N,N)))/(pi*r2),1)
        Jij=Jij+Jij.T
        spin=rng.choice([-1.,1.],size=N)
        for state in range(2):
            if state:
                for step in range(20*N):
                    field=Jij@spin
                    site=np.argmin(spin*field)
                    if spin[site]*field[site]>=0:
                        break
                    spin[site]*=-1
                else:
                    raise RuntimeError("quench failed to stabilize")
            field=np.abs(Jij@spin)
            events[state].append(np.mean(field<.25))
            medians[state].extend(field.tolist())
    return {label:{"median_abs_field":float(np.median(medians[i])),
                   "fraction_below_quarter":float(np.mean(events[i])),
                   "standard_error_over_boxes":float(np.std(events[i],ddof=1)/math.sqrt(repetitions))}
            for i,label in enumerate(["independent_signs","one_flip_stable"])}

targets={str(k):brentq(lambda b:slope(b)-k,.001,100) for k in [.9,.95,.99]}
result={"alpha_four_decades_one_species":pi*pi/math.log(1e4),
        "threshold_w_over_kBT":targets,
        "width_meV_for_90_percent_at_20K":targets["0.9"]*20*8.617333262145e-2,
        "crossover":{str(b):{"local_fraction":slope(b),"rate_fraction":rate_over_T(b)} for b in [1,3,5,10]},
        "ideal_abs_h_below_quarter":2/pi*math.atan(.25),
        "quench_sampling":{str(N):sample_fields(N,240,77391+N) for N in [64,144]},
        "toy_box_count_each":240,
        "AG_Tc_ratio_alpha_1":math.exp(digamma(.5)-digamma(.5+1/(4*pi)))}
for b in [1,3,5,10]:
    h=1e-4
    d=((1+h)*rate_over_T(b/(1+h))-(1-h)*rate_over_T(b/(1-h)))/(2*h)
    assert abs(slope(b)-d)<2e-9
OUT = Path(__file__).resolve().parent.parent / "output"
OUT.mkdir(exist_ok=True)
(OUT / "verification.json").write_text(json.dumps(result,indent=2)+"\n")
print(json.dumps(result,indent=2))

