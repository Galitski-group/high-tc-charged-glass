"""Rebuilds one stored two-hole two-level system of the stripe glass by an independent 36-state diagonalization.

Purpose
    Two ordered hard-core holes on one wall between their fixed neighbours (nine sites, 36 configurations), frozen
    environment, hop t_w = 1 meV along the wall. Reads the record of one two-level system from the list written by
    src/stripes/multi_moves.py (set WB1q3, realization 1, row 1067 of the list), rebuilds the Hamiltonian from the
    stored potential of the realization and the potential table, diagonalizes it, and compares splitting, tunnel
    amplitude, asymmetry, moved charge and the stored density profiles with the record (assertions).
    One process, a single small matrix.
Inputs
    argument 1: the folder "stripes" of a run, with results/WB1q3/s0001.npz, results/WB1q3/multi3/m0001.npz and
    results/WB1q3/tables.bin (larger inputs, not part of this package: steps 1 and 2 of "How to run" make them)
Outputs
    output/plots/two_hole_WB1q3_seed1_wall15.json, two_hole_profiles.csv, two_hole_configuration_grid.csv
    The stored result: data/plots/ (same names)
Usage
    python3 src/plots/reconstruct_pair.py <folder stripes of a run>
Authors: see the paper.
"""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[k] = "1"
import csv, hashlib, itertools, json, struct
import sys
from pathlib import Path
import numpy as np

root = Path(sys.argv[1])
out = Path(__file__).resolve().parents[2]/'output'/'plots'
out.mkdir(parents=True, exist_ok=True)
state_file = root/'results/WB1q3/s0001.npz'
list_file = root/'results/WB1q3/multi3/m0001.npz'
table_file = root/'results/WB1q3/tables.bin'
row_index = 1067
z, st = np.load(list_file), np.load(state_file)
q = z['q_list'][row_index]
names = 'n tw_index E_eV d0_eV asym_eV m Y01 wall yL M dim sA1 sA2 sA3 shift1 shift2 shift3 wA0 E0_eV rho_ptr dY0 p_a mk1 mk2 mk3'.split()
record = dict(zip(names, map(float,q)))
L, n, w, yL, M = int(st['L']), int(q[0]), int(q[7]), int(q[8]), int(q[9])
t = float(z['tw_meV'][int(q[1])])*1e-3
assert n == 2 and M == 9 and t == .001
with table_file.open('rb') as f:
    assert f.read(4) == b'PWTB'
    assert struct.unpack('<i',f.read(4))[0] == L
    header = struct.unpack('<5d',f.read(40))
    Uh = np.frombuffer(f.read(8*L*L),dtype='<f8').reshape(L,L)
rep = Uh[:,0]
sites = (yL+1+np.arange(M))%L
sA = q[11:13].astype(int)
u = st['V'][w,sites].copy()
for a in sA:
    u -= rep[np.abs(np.arange(M)-a)]
conf = np.array(list(itertools.combinations(range(M),2)),dtype=int)
lookup = {tuple(c):i for i,c in enumerate(conf)}
e = np.array([u[a]+u[b]+rep[b-a] for a,b in conf])
kA = lookup[tuple(sA)]
H = np.diag(e-e[kA])
for i,c in enumerate(conf):
    for r in range(n):
        d = c.copy(); d[r] += 1
        if d[r] >= M or (r == 0 and d[0] >= d[1]): continue
        j = lookup[tuple(d)]; H[i,j] = H[j,i] = -t
ev,vec = np.linalg.eigh(H)
v0,v1 = vec[:,0],vec[:,1]
y00 = np.sum(conf*v0[:,None]**2,axis=0)
y11 = np.sum(conf*v1[:,None]**2,axis=0)
y01 = np.sum(conf*(v0*v1)[:,None],axis=0)
A,B = y00-y11,2*y01
theta = .25*np.arctan2(2*np.dot(A,B),np.dot(A,A)-np.dot(B,B))
ct,sn = np.cos(theta),np.sin(theta)
va,vb = ct*v0+sn*v1,-sn*v0+ct*v1
ra,rb = np.zeros((n,M)),np.zeros((n,M))
rho01,drho = np.zeros(M),np.zeros(M)
for i,c in enumerate(conf):
    for r,s in enumerate(c):
        ra[r,s] += va[i]**2; rb[r,s] += vb[i]**2
        rho01[s] += v0[i]*v1[i]; drho[s] += v1[i]**2-v0[i]**2
gap = ev[1]-ev[0]
mk = .5*np.sum(np.abs(ra-rb),axis=1)
m = .5*np.abs((ra-rb).sum(axis=0)).sum()
shift = ((rb-ra)*np.arange(M)).sum(axis=1)
d0,bias = gap*abs(np.sin(2*theta)),gap*abs(np.cos(2*theta))
savedrho = z['q_rho'][int(q[19]):int(q[19])+M]
signerr = min(np.max(np.abs(rho01-savedrho[:,0])),np.max(np.abs(rho01+savedrho[:,0])))
checks = dict(gap_abs_error_eV=float(abs(gap-q[2])),d0_abs_error_eV=float(abs(d0-q[3])),bias_abs_error_eV=float(abs(bias-q[4])),
              moved_charge_max_abs_error=float(np.max(abs(mk-q[22:24]))),mean_shift_max_abs_error=float(np.max(abs(shift-q[14:16]))),
              saved_rho01_error_allow_global_sign=float(signerr),saved_drho_error=float(np.max(abs(drho-savedrho[:,1]))))
assert max(checks.values()) < 1e-6,checks
assert checks['gap_abs_error_eV'] < 1e-10
def dominant(v):
    idx=np.argsort(-v*v)[:5]
    return [dict(y_positions=sites[conf[i]].tolist(),weight=float(v[i]**2)) for i in idx]
ca,cb = conf[np.argmax(va*va)],conf[np.argmax(vb*vb)]
partial=[]
for r in range(n):
    c=ca.copy();c[r]=cb[r];c=np.sort(c)
    if len(set(c))==n:
        partial.append(dict(moved_hole_index=r+1,y_positions=sites[c].tolist(),energy_above_dominant_A_meV=float((e[lookup[tuple(c)]]-e[lookup[tuple(ca)]])*1e3)))
kb=8.617333e-5
result=dict(source_state=str(state_file),source_list=str(list_file),source_table=str(table_file),table_md5=hashlib.md5(table_file.read_bytes()).hexdigest(),
            source_row_zero_based=row_index,source_record=record,model='Two ordered hard-core holes on one wall, frozen environment; exact 36-state diagonalization',
            set='WB1q3',seed=1,L=L,wall=w,x_Cu=w*4,segment_y=sites.tolist(),fixed_boundary_y=[yL,(yL+M+1)%L],annealed_holes_y=sites[sA].tolist(),
            t_w_meV=t*1e3,E_meV=gap*1e3,E_K=gap/kb,d0_meV=d0*1e3,effective_bias_meV=bias*1e3,
            next_gap_E2_minus_E1_meV=float((ev[2]-ev[1])*1e3),third_level_isolation_ratio=float((ev[2]-ev[1])/gap),
            per_hole_moved_charge=mk.tolist(),total_moved_charge=float(m),per_hole_mean_shift_a=shift.tolist(),
            well_A_dominant_configurations=dominant(va),well_B_dominant_configurations=dominant(vb),
            well_A_per_hole_mean_y=(yL+1+(ra*np.arange(M)).sum(axis=1)).tolist(),well_B_per_hole_mean_y=(yL+1+(rb*np.arange(M)).sum(axis=1)).tolist(),
            classical_dominant_B_minus_A_meV=float((e[lookup[tuple(cb)]]-e[lookup[tuple(ca)]])*1e3),one_hole_partial_moves=partial,
            profiles=dict(well_A_hole1=ra[0].tolist(),well_A_hole2=ra[1].tolist(),well_B_hole1=rb[0].tolist(),well_B_hole2=rb[1].tolist(),rho01=rho01.tolist(),drho=drho.tolist()),
            checks=checks,plot_notes=['The saved q_sA is the annealed reference configuration, not generally the center of a quantum well.',
              'The saved q_shift contains differences of per-hole mean positions, not literal integer displacements.',
              'Saved q_rho has total transition and eigenstate-density-difference profiles; it does not store individual well-state profiles. Those are reconstructed here from this single tiny matrix.',
              'Label this a selected representative excitation; its existence does not establish spectral flatness or a transport coefficient.'])
(out/'two_hole_WB1q3_seed1_wall15.json').write_text(json.dumps(result,indent=2)+'\n')
with (out/'two_hole_profiles.csv').open('w') as f:
    writer=csv.writer(f);writer.writerow(['y','well_A_hole1','well_A_hole2','well_B_hole1','well_B_hole2','rho01','drho'])
    writer.writerows(zip(sites,ra[0],ra[1],rb[0],rb[1],rho01,drho))
with (out/'two_hole_configuration_grid.csv').open('w') as f:
    writer=csv.writer(f);writer.writerow(['y_hole1','y_hole2','classical_energy_above_A_meV','well_A_weight','well_B_weight'])
    writer.writerows((int(sites[c[0]]),int(sites[c[1]]),float((e[i]-e[kA])*1e3),float(va[i]**2),float(vb[i]**2)) for i,c in enumerate(conf))
print(json.dumps({k:result[k]for k in ['E_K','E_meV','d0_meV','effective_bias_meV','per_hole_moved_charge','third_level_isolation_ratio','well_A_dominant_configurations','well_B_dominant_configurations','classical_dominant_B_minus_A_meV','one_hole_partial_moves','checks']},indent=2))
