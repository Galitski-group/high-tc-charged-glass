"""Model lattices with central springs, thermal snapshots of their normal modes, and the tight-binding
Hamiltonian of a snapshot.

Purpose
    Module used by fig_breathing_lattice.py to draw one thermal snapshot of the harmonic square lattice.
    Lattices (a = 1 = bond length): square, triangular, honeycomb, kagome. Central springs k1 (nearest
    neighbours) and k2 (next-nearest neighbours), one-orbital tight binding t(d) = t0 exp(-beta (d-1)),
    thermal snapshots from the lattice's own normal modes, level statistics of the snapshot electron
    spectrum. All energies in t0, phonon frequencies in sqrt(k1/M).
    The figure of the paper uses only lattice("square", L), phonon_mesh, snapshot and harmonic_energy,
    with the default springs k1 = 1, k2 = 0.25. The other lattices, the tight-binding functions and the
    level-statistics functions are not used by the paper and are kept unchanged.
Inputs
    none (functions only)
Outputs
    none (functions only)
Usage
    from lattice_rmt import lattice, phonon_mesh, snapshot, harmonic_energy
Authors: see the paper.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS","1")
import numpy as np, itertools, time

# ------------------------------------------------------------------ lattices
def lattice(name, L):
    """returns dict: a1,a2 (cell vectors), basis (nb,2), bonds list of (b1,b2,n1,n2,shell) with shell 1 = NN, 2 = NNN,
    plus supercell site positions pos (N,2) for an L x L periodic box and the bond arrays for the supercell."""
    s3=np.sqrt(3.0)
    if name=="square":     a1,a2=np.array([1.,0]),np.array([0,1.]); basis=np.array([[0.,0.]])
    elif name=="triangular": a1,a2=np.array([1.,0]),np.array([.5,s3/2]); basis=np.array([[0.,0.]])
    elif name=="honeycomb": a1,a2=np.array([1.5,s3/2]),np.array([1.5,-s3/2]); basis=np.array([[0.,0.],[1.,0.]])
    elif name=="kagome":    a1,a2=np.array([2.,0]),np.array([1.,s3]); basis=np.array([[0.,0.],[1.,0.],[.5,s3/2]])
    else: raise ValueError(name)
    nb=len(basis); d1,d2=1.0,{"square":np.sqrt(2),"triangular":s3,"honeycomb":s3,"kagome":s3}[name]
    bonds=[]
    for b1 in range(nb):
        for b2 in range(nb):
            for n1,n2 in itertools.product(range(-2,3),repeat=2):
                v=basis[b2]+n1*a1+n2*a2-basis[b1]; d=np.linalg.norm(v)
                if d<1e-9: continue
                shell=1 if abs(d-d1)<1e-6 else (2 if abs(d-d2)<1e-6 else 0)
                if shell: bonds.append((b1,b2,n1,n2,shell,v))
    # keep each bond once: order by (b1,b2,n1,n2) vs its reverse
    keep=[]
    for b in bonds:
        b1,b2,n1,n2,sh,v=b; rev=(b2,b1,-n1,-n2)
        if (b1,b2,n1,n2)<rev or (b1,b2,n1,n2)==rev: keep.append(b)
    lat=dict(name=name,L=L,a1=a1,a2=a2,basis=basis,nb=nb,bonds=keep)
    # reciprocal vectors
    A=np.array([a1,a2]); B=2*np.pi*np.linalg.inv(A).T; lat["b1"],lat["b2"]=B[0],B[1]
    # supercell
    cells=np.array(list(itertools.product(range(L),range(L)))); N=L*L*nb; lat["N"]=N
    pos=np.zeros((N,2)); idx=lambda c1,c2,b:(( (c1%L)*L+(c2%L))*nb+b)
    for (c1,c2) in cells:
        for b in range(nb): pos[idx(c1,c2,b)]=basis[b]+c1*a1+c2*a2
    I=[];J=[];V=[];SH=[];WR=[]
    for (c1,c2) in cells:
        for (b1,b2,n1,n2,sh,v) in keep:
            i=idx(c1,c2,b1); j=idx(c1+n1,c2+n2,b2); I.append(i);J.append(j);V.append(v);SH.append(sh)
            WR.append(((c1+n1)//L,(c2+n2)//L))     # boundary wrap counts for the twist phase
    lat.update(pos=pos,bi=np.array(I),bj=np.array(J),bv=np.array(V),bshell=np.array(SH),bwrap=np.array(WR))
    return lat

# ------------------------------------------------------------------ phonons
def dynamical_matrix(lat,q,k1=1.0,k2=0.25,M=1.0):
    nb=lat["nb"]; D=np.zeros((2*nb,2*nb),dtype=complex)
    for (b1,b2,n1,n2,sh,v) in lat["bonds"]:
        k=k1 if sh==1 else k2; dh=v/np.linalg.norm(v); P=k*np.outer(dh,dh); ph=np.exp(1j*np.dot(q,v))
        D[2*b1:2*b1+2,2*b1:2*b1+2]+=P; D[2*b2:2*b2+2,2*b2:2*b2+2]+=P
        D[2*b1:2*b1+2,2*b2:2*b2+2]-=P*ph; D[2*b2:2*b2+2,2*b1:2*b1+2]-=P*np.conj(ph)
    return D/M
def phonon_freqs(lat,q,**kw):
    w2=np.linalg.eigvalsh(dynamical_matrix(lat,q,**kw)); return np.sign(w2)*np.sqrt(np.abs(w2))
def kpath(lat,npts=200):
    """square: G-X-M-G; the three hexagonal-family lattices (cell vectors at 60 degrees): G-M-K-G with M = b1/2, K = (2 b1 + b2)/3"""
    b1,b2=lat["b1"],lat["b2"]
    if lat["name"]=="square": pts={"G":np.zeros(2),"X":0.5*b1,"M":0.5*(b1+b2)}; seq=["G","X","M","G"]
    else: pts={"G":np.zeros(2),"M":0.5*b1,"K":(2*b1+b2)/3}; seq=["G","M","K","G"]
    qs=[];x=[];ticks=[0];xx=0.0
    for s0,s1 in zip(seq[:-1],seq[1:]):
        seg=np.linspace(0,1,npts,endpoint=False)[:,None]*(pts[s1]-pts[s0])+pts[s0]; qs+=list(seg)
        d=np.linalg.norm(pts[s1]-pts[s0]); x+=list(xx+np.linspace(0,d,npts,endpoint=False)); xx+=d; ticks.append(xx)
    qs.append(pts[seq[-1]]); x.append(xx)
    return np.array(qs),np.array(x),ticks,seq
def phonon_mesh(lat,**kw):
    """all modes on the L x L mesh: returns q (Nq,2), omega (Nq,2nb), eigenvectors (Nq,2nb,2nb)"""
    L=lat["L"]; b1,b2=lat["b1"],lat["b2"]; qs=[];W=[];E=[]
    for n1 in range(L):
        for n2 in range(L):
            q=(n1*b1+n2*b2)/L; w2,e=np.linalg.eigh(dynamical_matrix(lat,q,**kw)); qs.append(q); W.append(np.sign(w2)*np.sqrt(np.abs(w2))); E.append(e)
    return np.array(qs),np.array(W),np.array(E)

# ------------------------------------------------------------------ tight binding
def bloch_h(lat,k,t0=1.0):
    nb=lat["nb"]; H=np.zeros((nb,nb),dtype=complex)
    for (b1,b2,n1,n2,sh,v) in lat["bonds"]:
        if sh!=1: continue
        ph=np.exp(1j*np.dot(k,v)); H[b1,b2]-=t0*ph; H[b2,b1]-=t0*np.conj(ph)
    return H
def tb_bands(lat,ks,t0=1.0): return np.array([np.linalg.eigvalsh(bloch_h(lat,k,t0)) for k in ks])
def tb_hamiltonian(lat,pos,beta=2.5,theta=(0.0,0.0),t0=1.0,onsite=None):
    """supercell H with bond-length dependent hopping t = t0 exp(-beta (d-1)); theta = twist phases across the two boundaries"""
    N=lat["N"]; nn=lat["bshell"]==1; i=lat["bi"][nn]; j=lat["bj"][nn]; wr=lat["bwrap"][nn]
    d=np.linalg.norm(pos[j]+wr[:,0:1]*lat["a1"]*lat["L"]+wr[:,1:2]*lat["a2"]*lat["L"]-pos[i],axis=1)
    t=t0*np.exp(-beta*(d-1.0)); ph=np.exp(1j*(wr[:,0]*theta[0]+wr[:,1]*theta[1]))
    real=(theta[0]%np.pi==0)&(theta[1]%np.pi==0)
    H=np.zeros((N,N),dtype=float if real else complex)
    np.add.at(H,(i,j),-t*(ph.real if real else ph)); np.add.at(H,(j,i),-t*(ph.real if real else np.conj(ph)))
    if onsite is not None: H[np.arange(N),np.arange(N)]+=onsite
    return H,d

# ------------------------------------------------------------------ snapshots
def snapshot(lat,T,rng,mesh=None,quantum=False,hbar=1.0,**kw):
    """classical (or quantum) thermal displacements from the normal modes; returns displaced positions and u (N,2)"""
    if mesh is None: mesh=phonon_mesh(lat,**kw)
    qs,W,E=mesh; L=lat["L"]; nb=lat["nb"]; Nc=L*L
    cellpos=lat["pos"].reshape(Nc,nb,2)[:,0,:]-lat["basis"][0]   # cell origins in supercell order
    u=np.zeros((Nc,nb,2),dtype=complex)
    for iq in range(len(qs)):
        q=qs[iq]; w=W[iq]; e=E[iq]
        for nu in range(2*nb):
            if w[nu]<1e-6: continue
            var=T/w[nu]**2 if not quantum else (hbar*w[nu]/2)/np.tanh(hbar*w[nu]/(2*T))/w[nu]**2
            xi=(rng.normal()+1j*rng.normal())/np.sqrt(2)          # <|xi|^2> = 1
            amp=np.sqrt(var/Nc)*xi
            phase=np.exp(1j*((cellpos@q)[:,None]+(lat["basis"]@q)[None,:]))      # Bloch phase with the basis position included (same convention as D(q))
            u+=amp*e[:,nu].reshape(nb,2)[None,:,:]*phase[:,:,None]
    u=np.sqrt(2.0)*u.real                                            # real combination of q and -q; <u^2> matches equipartition
    return lat["pos"]+u.reshape(-1,2),u.reshape(-1,2)
def harmonic_energy(lat,u,k1=1.0,k2=0.25):
    i,j,v,sh=lat["bi"],lat["bj"],lat["bv"],lat["bshell"]; dh=v/np.linalg.norm(v,axis=1)[:,None]
    dd=np.einsum("ij,ij->i",dh,u[j]-u[i]); k=np.where(sh==1,k1,k2); return 0.5*np.sum(k*dd**2),dd[sh==1]

# ------------------------------------------------------------------ statistics
def rstat(e):
    s=np.diff(np.sort(e)); s=s[s>1e-12]
    return np.minimum(s[:-1],s[1:])/np.maximum(s[:-1],s[1:]) if len(s)>=4 else np.array([])
def unfold(eigs_list,deg=9):
    """polynomial fit to the ensemble-averaged staircase; returns unfolded spacings pooled over the ensemble"""
    alle=np.concatenate(eigs_list); alle.sort(); n=np.arange(1,len(alle)+1)/len(eigs_list)
    p=np.polyfit(alle,n,deg); out=[]
    for e in eigs_list:
        x=np.polyval(p,np.sort(e)); out.append(np.diff(x))
    return np.concatenate(out)
def r_by_energy(eigs_list,edges):
    out=[]
    for lo,hi in zip(edges[:-1],edges[1:]):
        rs=[rstat(e[(e>lo)&(e<hi)]) for e in eigs_list]; rs=np.concatenate(rs) if rs else np.array([])
        out.append(rs.mean() if len(rs)>50 else np.nan)
    return np.array(out)
POISSON,GOE,GUE=0.386,0.531,0.600
