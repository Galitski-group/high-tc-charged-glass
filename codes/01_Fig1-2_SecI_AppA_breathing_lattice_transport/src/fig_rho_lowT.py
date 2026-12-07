"""Fig. fig:rho_lowT of the paper (file fig_rho_lowT_zoom_20261006-180029): resistivity of the breathing-lattice model below 300 K.

Blue line   frozen-lattice result, linear in T; dashed below T_cut (defined below).
Red curve   the same lattice with quantum phonons (one-phonon Bose weight).
Grey shade  1 - rho_quantum / rho_frozen.
Dotted line T_cut, the temperature at which rho_quantum / rho_frozen = 0.3.

Inputs:  data/phonon_resistivity_nn_p0.15_xi0.543_K4.56_20261006-170556.npz, written by phonon_resistivity_nn.py:
         Ts (temperatures, K), rho_cl (frozen lattice) and rho_q (quantum
         phonons), both sheet resistances of one CuO2 plane in units of h/e^2.
Outputs: output/fig_rho_lowT.pdf and .png
Usage:   python3 src/fig_rho_lowT.py      (from the folder of this package item)
Authors: see the paper.
"""
import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # the folder of this package item
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "output", os.path.splitext(os.path.basename(__file__))[0])
os.makedirs(os.path.join(ROOT, "output"), exist_ok=True)
import os, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

d = np.load(os.path.join(DATA, "phonon_resistivity_nn_p0.15_xi0.543_K4.56_20261006-170556.npz"))
out = OUT

# mu converts the sheet resistance of one plane, in units of h/e^2, into the bulk resistivity for planes
# 6.6 Angstrom apart: 1 h/e^2 per plane = 1.8956e-15 s (Gaussian) = 1703.645 micro-ohm cm, the unit of the axis.
Ts,rc,rq=d["Ts"],d["rho_cl"],d["rho_q"]; mu=1703.645
T=np.linspace(0,300,601); C=rc[-1]/Ts[-1]            # C: slope of the frozen-lattice line, from the highest temperature stored
rcl=C*T; rqq=np.interp(T,Ts,rq,left=0.0)              # quantum curve: linear interpolation, zero below the lowest stored temperature
ratio=np.where(rcl>0,rqq/np.where(rcl>0,rcl,1),0.0); dev=1-ratio
Tcut=float(np.interp(0.30,ratio[1:],T[1:]))
plt.rcParams.update({"font.size":13})
fig,ax=plt.subplots(figsize=(7.2,4.8))
cmap=LinearSegmentedColormap.from_list("g",[(1,1,1,0),(0.6,0.6,0.6,0.55)])
X,Y=np.meshgrid(T,np.linspace(0,1.08*rcl[-1]*mu,2)); Z=np.vstack([dev,dev])
ax.pcolormesh(X,Y,Z,cmap=cmap,vmin=0,vmax=1,shading="auto",rasterized=True)
m=T<=Tcut
ax.plot(T[m],rcl[m]*mu,"C0--",lw=2.2); ax.plot(T[~m],rcl[~m]*mu,"C0-",lw=2.2,label="frozen lattice")
ax.plot(T,rqq*mu,"C3-",lw=2.2,label="quantum phonons")
ax.axvline(Tcut,color="gray",lw=0.9,ls=":")
ax.text(Tcut+4,0.97*rcl[-1]*mu,f"$\\rho_{{\\rm qu}}/\\rho_{{\\rm frozen}}=0.3$ at {Tcut:.0f} K",fontsize=10,color="dimgray",va="top")
ax.set_xlim(0,300); ax.set_ylim(0,1.08*rcl[-1]*mu); ax.set_xlabel("$T$ (K)"); ax.set_ylabel("$\\rho$ ($\\mu\\Omega\\,$cm)")
ax.legend(loc="lower right",frameon=False,fontsize=11)
fig.tight_layout(); fig.savefig(out+".pdf",dpi=200); fig.savefig(out+".png",dpi=160); print(out)
