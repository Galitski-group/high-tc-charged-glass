# Stripe glass: geometry, table files, sample files

This file describes the indices and the files of `sw_core.py` and `sw_cool.py`. The analysis programs of the folder `08_Fig9_SecIVA-B_stripe_glass_densities` read the same files.

## 1. Geometry and indices

- Cu sites (x, y), x and y = 0 .. L-1, periodic. Lengths are in units of the lattice constant a = 3.80 Angstrom.
- Walls: nw = L/4 straight walls along y. Wall w = 0 .. nw-1 is the column x = 4 w. Wall site index i = w L + y, y = 0 .. L-1. There are nsite = nw L wall sites.
- Sr ion l: over the plaquette (px, py), whose centre is (px + 1/2, py + 1/2), at the height 1.84 Angstrom. sign = +1 above the plane, -1 below. The energy does not depend on the sign.
- Tables (eV, the factor e^2/kappa included, periodic L x L, index [dy, dx]): `Uh[dy % L, dx % L]` is the energy of two holes displaced by (dx, dy), with `Uh[0, 0] = 0`. `Us[dy % L, dx % L]` is the energy of a hole at the site (px + dx, py + dy) and the Sr ion over the plaquette (px, py). It enters the energy with a minus sign.
- Reduced table of the walls: `K[dw % nw, dy % L] = Uh[dy % L, (4 dw) % L]`. For two wall sites i = (wi, yi) and j = (wj, yj): U_ij = K[(wj - wi) % nw, (yj - yi) % L].
- Energy, Eq. (Ecl) of the paper, with the tables in eV: E = (1/2) sum_{i != j} h_i h_j U_ij - sum_{i,l} h_i Us_il + sum_w (lam/2L)(N_w - nu0 L)^2. Here h_i = 0 or 1 is the number of holes on wall site i, N_w the number of holes on wall w, lam = 0.37 eV, nu0 = 0.42.
- Potential kept by the programs: V_i = -sum_l Us_il + sum_{j != i} h_j U_ij for every wall site i, occupied or empty. Vsr_i is its first term.
- One-hole move i -> j (j empty): dE = V_j - V_i - U_ij + (lam/2L)[(N_wi - 1 - n0)^2 - (N_wi - n0)^2 + (N_wj + 1 - n0)^2 - (N_wj - n0)^2], with n0 = nu0 L. The last term is present only when the two sites are on different walls.
- The 20 moves of a hole, numbered m = 0 .. 19. m = 0..5: same wall, y shift +1, -1, +2, -2, +3, -3. m = 6..12: wall w+1, y shift -3 .. +3. m = 13..19: wall w-1, y shift -3 .. +3. Arrays `MDW`, `MDY` of `sw_core.py`.

## 2. Table file (binary format PWTB)

4 bytes `PWTB`, int32 L, five doubles (a in Angstrom, kappa, N_F per eV per Cu, z in Angstrom, q_s per Angstrom), then L*L doubles `Uh`, then L*L doubles `Us`, index `dy*L + dx`, little-endian, eV. `sw_core.load_tables` also reads an npz file with the arrays `Uh` and `Us`.

## 3. Files of a set

A set is one folder. All its samples use one table and one cooling schedule.

- `set.json`: options of the set (L, mode, nsweeps, T0 and T1 in eV, table file name, md5 of the table file, lam, nu0, x, program stamps, first seed, number of samples).
- `tables.bin`: copy of the table file used.
- `sNNNN.npz`: one file per sample, NNNN = seed with four digits. Written once when the sample is finished. `sNNNN.done`: empty marker written after it.
- `summary.npz`: the scalar rows of all samples, written when the set ends. In a set made of several blocks of seeds each block writes `summary_b<first seed>_<samples>.npz` and the marker `block_b<first seed>_<samples>.done`.

## 4. Contents of `sNNNN.npz` (energies in eV, temperatures in eV unless marked K)

State after the quench:

- `L`, `nw`, `seed`, `mode` (0 = the procedure of the paper, 1 = with transfers to any empty wall site): integers.
- `sr`: int32 [nSr, 3], rows (px, py, sign).
- `occ`: int8 [nw, L]. `occ[w, y]` = 1 for a hole on wall site (w, y), else 0. This is the state. Everything else can be rebuilt from `sr`, `occ` and the table.
- `pos`: int32 [nh], wall-site index i = w L + y of each hole. The order is the label of the hole in the cooling program.
- `Nw`: int32 [nw], holes per wall.
- `E`: total energy. `Eparts`: [hole-hole, hole-Sr (negative), wall term].
- `V`: float64 [nw, L], the potential V_i of section 1 in the quenched state, recomputed from scratch.
- `lev`: float64 [nw, L], level of every wall site. For an occupied site s_i = E(state) - E(state without that hole). For an empty site a_j = E(state plus a hole there) - E(state). A move i -> j costs a_j - s_i - U_ij, minus lam/L when the two sites are on the same wall.

Snapshots during the cooling:

- `snap_TK`: float64 [8] = 500, 250, 100, 50, 20, 10, 5, 2 (K). `snap_T`: the Monte-Carlo temperature (eV) of the sweep after which each snapshot was taken (the first sweep with T_MC at or below the listed value). `snap_sweep`: index of that sweep.
- `snap_occ`: int8 [8, nw, L]. `snap_E`: float64 [8], total energy at each snapshot.
- `cooled_occ`: int8 [nw, L], `cooled_E`: the state at the end of the cooling, before the quench.
- `init_occ`: int8 [nw, L], `init_pos`: int32 [nh], `init_E`: the random start, with the same hole labels as `pos`.

Record of the run:

- `trace`: float64 [ntrace, 5], one row per block of nsweeps // 200 sweeps: last sweep of the block, T_MC of that sweep (eV), total energy (eV), share of attempted moves accepted in the block, share of the accepted moves that changed wall.
- `scal`: float64 [20] = seed, nacc (accepted moves in the cooling), npass (quench passes), nq (moves of the quench), check (largest difference between the potential kept during the run and the one recomputed at the end), ident (largest difference between dE and a_j - s_i - U_ij over the 20 moves), smax (highest occupied level), amin (lowest empty level), mean occupied level, mean empty level, nneg (pairs occupied i, empty j on any walls with dE < 0), nlow (moves of the 20 with 0 < dE < 1e-7 eV), ntab, min N_w, max N_w, nh, echeck (energy kept during the run minus energy recomputed), E, seconds of the cooling, seconds total. `scal_names`: the same list as strings.
- `hist_local`: int64 [32], number of moves of the 20 with dE > 0 per quarter-decade bin of dE from 1e-7 eV to 10 eV. `hist_pairs`: the same for all pairs (occupied i, empty j).
- `table`: float64 [ntab, 6], moves of the 20 with 0 < dE < 2 meV: dE, wall offset, y shift, U_ij (plus lam/L on the same wall), s_i, a_j.
- `meta`: array of strings `key=value` (parameters, table name and md5, program stamps, name of the computer).

All arrays are plain numeric or string arrays. No pickled object is stored.

## 5. Reading a state in Python

```python
import sys
sys.path.insert(0, "<...>/06_Fig7_SecIVA_stripe_glass_annealing/src")
import sw_core as sw
tab = sw.load_tables("<set folder>/tables.bin")          # dict: L, Uh, Us (eV, [dy, dx]), md5, name
st = sw.load_state("<set folder>/s0001.npz")             # dict of the arrays above
geo = sw.Geometry(tab)                                    # K, nw, L, c2 = lam/(2L), n0 = nu0 L
Vsr = sw.sr_potential(geo, st["sr"])                      # float64 [nsite]
V = sw.potential(geo, Vsr, st["pos"])                     # float64 [nsite]
E, parts = sw.energy(geo, Vsr, V, st["pos"], st["Nw"])    # equals st["E"] to 1e-10 eV
dE = sw.d_move(i, j, V, geo.K, geo.L, geo.nw, Nw, geo.c2, geo.n0)   # one hole i -> j
```

`sw.energy_direct(tab, sr, pos, Nw)` is the slow double sum over the full tables, independent of V, for checks.

## 6. Sets of the paper (L = 200, x = 0.15, mode 0, T1 = 1e-4 eV, lam = 0.37 eV, nu0 = 0.42)

| Set | Interaction (table of folder 07) | T0 (eV) | Sweeps | Seeds |
|---|---|---|---|---|
| WB1 | pseudopotential, r_c = 3.65 a (`tables_L200_switch.bin`) | 0.33 | 26073 | 1 to 128 |
| WB1x | the same | 0.33 | 26073 | 129 to 1024, seven blocks of 128 |
| WT2 | Thomas-Fermi (`tables_L200_tf_D1.bin`) | 0.33 | 26073 | 1 to 128 |
| WT2x | the same | 0.33 | 26073 | 129 to 1024, seven blocks of 128 |
| WB1rc | pseudopotential, r_c = 2.58 a (`tables_L200_switch_rc258.bin`) | 0.33 | 26073 | 1 to 128 |
| WB1rc47 | pseudopotential, r_c = 4.71 a (`tables_L200_switch_rc471.bin`) | 0.33 | 26073 | 1 to 128 |
| WB1p4 | pseudopotential with the weight exp(-(d/r_c)^4) (`tables_L200_switch_p4.bin`) | 0.33 | 26073 | 1 to 128 |
| WB1nl | nonlinear Thomas-Fermi pair energies (`tables_L200_nltf.bin`) | 0.156 | 23662 | 1 to 128 |

All sets use the same seeds, so the same Sr positions and the same random start for a given seed. The pooled 1024 realizations are WB1 + WB1x and WT2 + WT2x.
