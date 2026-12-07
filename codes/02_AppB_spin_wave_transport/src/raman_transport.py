"""Two-magnon scattering of a dilute hole gas: check of the amplitude and of the temperature laws (Appendix B).

Purpose
    Effective theory of a slow hole in a quantum antiferromagnet (no microscopic t-J simulation). Checks, by
    deterministic quadrature and explicit spin matrices:
    (1) the amplitude to absorb a magnon q and emit a magnon q' of the same energy: the two virtual one-magnon
        orderings plus the Berry-phase contact term sum to +-i sigma_z/(4 chi) [1 - (g/c)^2 u v], finite at small q
        (chi the transverse susceptibility, c the spin-wave velocity, g the one-magnon coupling, u and v the
        direction cosines of q and q')
    (2) the angular averages of the squared amplitude times the momentum transfer, for two- and three-dimensional
        magnons, with b = (g/c)^2
    (3) the thermal integral F(T) = int x^4 n(x)[1 + n(x)] I(T x) dx (n the Bose function) and its limits: the
        friction of a non-degenerate hole scales as T^4 for two-dimensional magnons (T above the interlayer magnon
        energy) and as T^6 for three-dimensional magnons (T below it).
    Units of the dimensionless integrals: interlayer magnon energy = 1. The inputs chi, c and g are not matched to
    the microscopic model.
Inputs
    none
Outputs
    <prefix>.json   the checks (errors, limits, logarithmic slopes at the two ends)
    <prefix>.npz    temp, friction_scaled, F, log_slope, b
    The stored result of the paper's run: ../data/raman_transport_20261014-234858.json and .npz
Usage
    OPENBLAS_NUM_THREADS=1 python3 src/raman_transport.py --out output/raman_transport
    (refuses to replace an existing <prefix>.json)
Authors: see the paper.
"""
import argparse
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta
from numpy.polynomial.legendre import leggauss


def moments(energy, order=64):
    """A0,A2,A4: exact z support; integrate smooth polar substitution below edge."""
    r = energy / 2
    if r >= 1:
        return np.array([1., 1-2/energy**2, 1-4/energy**2+6/energy**4])
    nodes, weights = QUAD[order]
    theta = np.pi/4*(nodes+1)
    fac = 2*r/np.pi * (np.pi/4)*weights * np.cos(theta)/np.sqrt(1-r*r*np.sin(theta)**2)
    return np.array([2/np.pi*np.arcsin(r), np.sum(fac*np.cos(theta)**2), np.sum(fac*np.cos(theta)**4)])


QUAD = {n: leggauss(n) for n in (32, 64, 128)}


def angular(energy, b, order=64):
    a0,a2,a4 = moments(energy,order)
    return np.array([a0*a2+b*a2*a2+3*b*b*a2*a4/8,
                     a0*a2+b*b*a2*a4/8])


def integral(temp, b, order=64, tol=2e-9):
    """F_parallel,F_perp = int x^4 n(x)(1+n(x)) I(Tx) dx."""
    edge = 2/temp
    points = [0] + ([edge] if edge < 80 else []) + [80]
    ans=[]
    for direction in (0,1):
        def fun(x):
            bose = np.exp(-x)/(-np.expm1(-x))**2
            return x**4*bose*angular(temp*x,b,order)[direction]
        ans.append(sum(quad(fun,lo,hi,epsabs=1e-21,epsrel=tol,limit=140)[0]
                       for lo,hi in zip(points[:-1],points[1:])))
    return np.array(ans)


def asymptotes(b):
    i2=np.array([1+b+3*b*b/8, 1+b*b/8])
    i3=np.array([2/3+4*b/9+2*b*b/15, 2/3+2*b*b/45])
    return math.factorial(4)*zeta(4)*i2, math.factorial(6)*zeta(6)/np.pi**2*i3


def harmonic(x):
    return 2*x[...,0]*x[...,1]/(x[...,0]+x[...,1])


def independent_angular_check(dim,b):
    """Direct product quadrature on two circles/spheres, no moment formula."""
    phi=(np.arange(24)+.5)*2*np.pi/24
    if dim==2:
        n=np.array([np.cos(phi),np.sin(phi)]).T
        w=np.full(len(n),1/len(n))
    else:
        z,wz=leggauss(10)
        zz,pp=np.meshgrid(z,phi,indexing='ij')
        n=np.stack([np.sqrt(1-zz**2)*np.cos(pp),np.sqrt(1-zz**2)*np.sin(pp),zz],axis=-1).reshape(-1,3)
        w=np.repeat(wz/2/len(phi),len(phi))
    amp=(1-b*n[:,0,None]*n[None,:,0])**2
    return np.array([np.sum(w[:,None]*w[None,:]*amp*(n[:,j,None]-n[None,:,j])**2) for j in (0,1)])


def matrix_check():
    """Check two time orderings plus the Berry contact using explicit spin matrices."""
    sx=np.array([[0,1],[1,0]],complex)
    sy=np.array([[0,-1j],[1j,0]],complex)
    sz=np.diag([1.,-1.])
    vertices=[-sy,sx]
    err=0.
    for energy in (.0001,.03,.8):
        for u,v in ((.3,-.8),(-.9,.7),(.6,.6)):
            chi,c,g=.7,1.3,2.1
            q,qp=energy/c*u,energy/c*v
            for a in range(2):
                for b in range(2):
                    absorb=1j*g*q*vertices[a]/(2*np.sqrt(2*chi*energy))
                    emit=-1j*g*qp*vertices[b]/(2*np.sqrt(2*chi*energy))
                    virtual=emit@absorb/energy+absorb@emit/(-energy)
                    sign=1 if (b,a)==(1,0) else -1 if (b,a)==(0,1) else 0
                    contact=sign*1j*sz/(4*chi)
                    target=sign*1j*sz/(4*chi)*(1-(g/c)**2*u*v)
                    err=max(err,float(np.max(abs(contact+virtual-target))))
    return err


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',required=True)
    args=parser.parse_args()
    prefix=Path(args.out)
    if prefix.with_suffix('.json').exists():
        raise FileExistsError('Preserve prior output: choose a new --out prefix')
    start=time.perf_counter()
    checks={'matrix_absolute_error':matrix_check()}
    angerr=0.
    for d in (2,3):
        for b in (0.,.5,2.):
            direct=independent_angular_check(d,b)
            analytic=np.array([2/d+4*b/d**2+6*b*b/(d*d*(d+2)),2/d+2*b*b/(d*d*(d+2))])
            angerr=max(angerr,float(np.max(abs(direct-analytic))))
    checks['direct_angular_absolute_error']=angerr
    checks['radial_integrals']={}
    for power in (4,6):
        val=quad(lambda x:x**power*np.exp(-x)/(-np.expm1(-x))**2,0,80,epsabs=1e-11)[0]
        exact=math.factorial(power)*zeta(power)
        checks['radial_integrals'][str(power)]={'numeric':val,'analytic':exact,'relative_error':abs(val/exact-1)}
    checks['convergence']=[]
    for temp in (.01,.1,.5,2.,20.):
        f32=integral(temp,1.,32)
        f128=integral(temp,1.,128)
        checks['convergence'].append({'T_over_kappa':temp,'F_parallel_perp':f128.tolist(),'relative_32_vs_128':float(np.max(abs(f32/f128-1)))})
    t=np.geomspace(.001,100.,81)
    fs=np.array([integral(temp,1.,64) for temp in t])
    f2,f3=asymptotes(1.)
    eta=t**4*harmonic(fs)
    slope=np.gradient(np.log(eta),np.log(t))
    checks['low_T_ratio']= (fs[0]/(t[0]**2*f3)).tolist()
    checks['high_T_ratio']= (fs[-1]/f2).tolist()
    checks['endpoint_log_slopes']=[float(slope[0]),float(slope[-1])]
    # Detailed balance of thermal factors, with delta energy = omega - omega'.
    db=[]
    for omega,omegap,temp in ((.3,.2,.7),(.07,.09,.1),(1.,.2,.8)):
        n=lambda x:1/np.expm1(x/temp)
        ratio=n(omega)*(1+n(omegap))/(n(omegap)*(1+n(omega)))
        db.append(abs(ratio/np.exp(-(omega-omegap)/temp)-1))
    checks['detailed_balance_relative_error']=max(db)
    checks['elapsed_seconds']=time.perf_counter()-start
    assert checks['matrix_absolute_error']<1e-12
    assert angerr<1e-12
    assert max(x['relative_32_vs_128'] for x in checks['convergence'])<1e-5
    assert max(abs(np.array(checks['low_T_ratio'])-1))<1e-4
    assert max(abs(np.array(checks['high_T_ratio'])-1))<1e-4
    prefix.parent.mkdir(parents=True,exist_ok=True)
    prefix.with_suffix('.json').write_text(json.dumps(checks,indent=2)+'\n')
    np.savez(prefix.with_suffix('.npz'),temp=t,friction_scaled=eta,F=fs,log_slope=slope,b=1.)
    print(json.dumps(checks,indent=2))


if __name__=='__main__':
    main()
