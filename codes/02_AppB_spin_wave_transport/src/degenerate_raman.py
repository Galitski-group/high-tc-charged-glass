"""Two-magnon resistivity of a degenerate hole gas: check of the powers T^5 and T^7 (Appendix B, Eq. (rhomag)).

Purpose
    Kinetic equation for holes that diffuse in momentum by absorbing and re-emitting magnons, in the limit of
    Fermi velocity much smaller than the spin-wave velocity and T much smaller than the Fermi energy E_F
    (isotropic band, equilibrium magnons). Solves -d_e(2 e w d_e A) + w A/(2 e) = sqrt(2 e) w by a Galerkin
    expansion in Legendre polynomials (w the thermal window f(1-f), e the energy) and checks: the Fermi-window
    identity, convergence in degree, cutoff and nodes, an independent finite-volume solution, and that the
    resistance R proportional to T^(2d+1)/S(T) has logarithmic slope 5 for two-dimensional magnons (d = 2) and 7
    for three-dimensional magnons (d = 3). S -> 2 E_F^2 in the degenerate limit, S = 2 - (5 pi^2/6) T^2 + O(T^4).
    Units: mass = E_F = momentum diffusion constant = force = 1. Single core.
Inputs
    none
Outputs
    ../output/degenerate_raman.json (refuses to replace an existing file)
    The stored result of the paper's run: ../data/degenerate_raman_20261015-001450.json
Usage
    python3 src/degenerate_raman.py
Authors: see the paper.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'
import json
import time
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, legval, legder
from scipy.integrate import quad
from scipy.special import expit

start = time.perf_counter()

def response(temp, degree=12, cutoff=24., nodes=320):
    # Galerkin solution of -d_e(2 e w d_e A) + w A/(2 e) = sqrt(2 e) w.
    # x=(e-mu)/T; natural zero radial flux at x=+-cutoff.
    # Constant DOS: n/nu = EF = 1, exactly, including the band bottom.
    mu = 1. + temp*np.log1p(-np.exp(-1./temp))
    x0, weights = leggauss(nodes)
    x = cutoff*x0
    weights *= cutoff
    energy = mu + temp*x
    assert np.min(energy) > 0, 'Thermal window intersects the band edge.'
    w = expit(x)*expit(-x)
    basis, deriv = [], []
    for j in range(degree+1):
        coef = np.zeros(j+1)
        coef[-1] = 1.
        basis.append(legval(x0, coef))
        deriv.append(legval(x0, legder(coef))/cutoff)
    basis, deriv = np.array(basis), np.array(deriv)
    matrix = ((deriv*(weights*w*2*energy/temp**2)) @ deriv.T
              + (basis*(weights*w/(2*energy))) @ basis.T)
    rhs = basis @ (weights*w*np.sqrt(2*energy))
    coeff = np.linalg.solve(matrix, rhs)
    # S = sigma D/(e^2 nu); degenerate limit S=2 EF^2 = 2.
    S = float(rhs @ coeff/2)
    relative_residual = np.linalg.norm(matrix@coeff-rhs)/np.linalg.norm(rhs)
    return S, float(relative_residual)

fermi = []
for t in (.01, .005, .0025):
    for y in (-.5, 0., .5):
        value = quad(lambda x: expit(-x)*expit(x+y), -1/t, 80.,
                     epsabs=1e-12, epsrel=1e-12)[0]
        exact = 1. if y == 0 else y/(-np.expm1(-y))
        fermi.append(abs(value/exact-1))

rows = []
for t in (.02, .01, .005, .0025):
    val, residual = response(t)
    low_degree, _ = response(t, degree=8)
    high_degree, _ = response(t, degree=16)
    wider, _ = response(t, cutoff=28.)
    fine, _ = response(t, nodes=640)
    # Analytic expansion: S = 2 - 5*pi^2*T^2/6 + O(T^4).
    rows.append(dict(T_over_EF=t, S=val, R_over_leading=2/val,
                     coefficient=(2-val)/t**2, coefficient_limit=5*np.pi**2/6,
                     degree8_vs12=abs(low_degree/val-1),
                     degree16_vs12=abs(high_degree/val-1),
                     cutoff28_vs24=abs(wider/val-1),
                     nodes640_vs320=abs(fine/val-1), residual=residual))

slopes = {}
for magnon_d in (2, 3):
    t1, t2 = rows[-2]['T_over_EF'], rows[-1]['T_over_EF']
    R1 = t1**(2*magnon_d+1)/rows[-2]['S']
    R2 = t2**(2*magnon_d+1)/rows[-1]['S']
    slopes[str(magnon_d)] = float(np.log(R1/R2)/np.log(t1/t2))

# An independent finite-volume tridiagonal solve of the same differential equation.
from scipy.linalg import solve_banded
def finite_volume(temp, cells):
    length = 24.
    dx = 2*length/cells
    edges = np.linspace(-length, length, cells+1)
    x = (edges[:-1]+edges[1:])/2
    energy = 1.+temp*x
    w = expit(x)*expit(-x)
    e_edge = 1.+temp*edges[1:-1]
    w_edge = expit(edges[1:-1])*expit(-edges[1:-1])
    flux = 2*e_edge*w_edge/(temp**2*dx**2)
    diagonal = w/(2*energy)
    diagonal[:-1] += flux
    diagonal[1:] += flux
    band = np.zeros((3, cells))
    band[0, 1:] = -flux
    band[1] = diagonal
    band[2, :-1] = -flux
    rhs = w*np.sqrt(2*energy)
    A = solve_banded((1, 1), band, rhs)
    return float(dx*np.dot(rhs, A)/2)
fv = []
target = rows[0]['S']
for cells in (400, 800, 1600):
    value = finite_volume(.02, cells)
    fv.append(dict(cells=cells, S=value, relative_error=abs(value/target-1)))

data = dict(assumptions='Subsonic vF/v_sw << 1; degenerate T/EF << 1; equilibrium bath; isotropic kinetic benchmark.',
            fermi_identity_max_relative_error=max(fermi), rows=rows,
            slopes=slopes, finite_volume=fv,
            runtime_seconds=time.perf_counter()-start)
assert max(fermi) < 1e-10
assert max(r['degree16_vs12'] for r in rows) < 1e-8
assert max(r['cutoff28_vs24'] for r in rows) < 1e-8
assert max(r['nodes640_vs320'] for r in rows) < 1e-9
assert fv[-1]['relative_error'] < 1e-6
assert abs(slopes['2']-5) < 2e-4
assert abs(slopes['3']-7) < 2e-4
destination = Path(__file__).resolve().parent.parent / 'output' / 'degenerate_raman.json'
destination.parent.mkdir(exist_ok=True)
with destination.open('x') as output:
    json.dump(data, output, indent=2)
print(json.dumps(data, indent=2))
