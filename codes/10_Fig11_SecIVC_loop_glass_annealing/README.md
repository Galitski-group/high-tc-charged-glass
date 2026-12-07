# 10. Cooling of the charged loop glass (Fig. 11, Sec. IV C, Eq. (15))

Labels (figure, equation and section numbers) are those printed in the paper. The header of the script names the figure and the equations by their LaTeX labels in the LaTeX source of the paper (`fig:loopannealpp` is Fig. 11, `eq:Eloop` is Eq. (15), `eq:phipp` is Eq. (13)). The command is run from this folder. The script writes into `output/` (created on demand) and never into `data/` or `figures/`. k_B = 1, 1 K = 8.617333e-5 eV.

This folder holds the data of the figure, the script that redraws the figure from these data, and the model and the method in equations. The programs that generate the loop-glass states follow in a later release.

## Reproduces

"Measured" runtimes are wall times of the run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the log of the original run on a cluster node with 128 cores.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| One cooling run of the loop model | Fig. 11 (p. 9), file `fig_loop_anneal_pseudopotential_20261126-131641` | window of 95 x 95 sites (sites 50 to 144 along x and y) of a 200 x 200 sample at x = 0.15, at T_MC = 1500, 750, 250, 100, 20 K and after the final quench | `src/fig_loop_anneal_pseudopotential.py` | the six files of `data/` | `python3 src/fig_loop_anneal_pseudopotential.py` | 0.7 s (measured) |
| Energy of the loop model | Eq. (15) | lambda = 0.37 eV, nu_0 = 0.42, kappa = 30. See "Model" | not in this release | none | none | none |
| "200 x 200 lattice at the 15% doping" | unnumbered, p. 9 | header of every state file: `200 6000` (L and the number of Sr ions) | figure script (reads the header) | the six files of `data/` | as above | as above |
| "the localized holes, N_h = x L^2/2" | unnumbered, p. 9 | 3000 localized holes. The figure script asserts 3000 hole sites in the final state | figure script | `data/s0001.dq.state` | as above | as above |
| "the cost of an empty wall", lambda nu_0^2/2 of about 33 meV per unit length | unnumbered, p. 9 | arithmetic: 0.37 eV x 0.42^2/2 = 32.6 meV | none | none | none | none |
| "from 0.30 eV (3500 K) down to 1.2 K" "in 2.2 x 10^4 sweeps", caption: "from 0.30 eV in 21896 sweeps" | unnumbered, p. 9, and caption of Fig. 11 | T_hi = 0.30 eV = 3481 K, T_lo = 1e-4 eV = 1.16 K, n = 21896 sweeps (third field of the header of `data/s0001.dq.state`) | not in this release | `data/s0001.dq.state` | none | cooling 4643 s per realization on one core (recorded, median) |
| An update "flips one spin, or two neighboring spins, or moves a localized hole" | unnumbered, p. 9 | probabilities 0.4, 0.2, 0.3 + 0.1 per attempt, see "Method" | not in this release | none | none | none |
| "128 realizations of the Sr positions" | unnumbered, p. 9 | seeds 1 to 128 of the set LB2. The figure uses seed 1 | not in this release | `data/states_LB2/s0001.dq.state` to `s0128.dq.state` (the state of every realization after the second quench) | none | whole job of the set 7858 s on 128 cores (recorded) |
| Five temperatures of the cooling | caption of Fig. 11 | snapshots at 1500, 750, 250, 100, 20 K, written after 2303, 4199, 7203, 9709, 14111 sweeps (headers of the snapshot files) | figure script | `data/s0001.snap_<T>K.state` | as above | as above |
| "formation of glassy domains between 750 and 250 K" | unnumbered, p. 9 | read off the figure. Mean cooling curve of the 128 realizations: 25262 frustrated bonds and a largest wall of 129 sites at 807 K, 10806 and 1818 at 269 K, 6595 and 3334 at 130 K | none (table written by the cooling statistics of the original run) | `data/cool_curve_LB2_20261126-054012.txt` | none | none |

## Model

Energy of a configuration, Eq. (15):

E_loop = (e^2/kappa) [ (1/2) sum_{i != j} h_i h_j phi_ij - sum_{i,l} h_i phi_il ] + sum_w (lambda / (2 P_w)) (N_w - nu_0 P_w)^2

Symbols. i, j: sites of an L x L square lattice of Cu sites with periodic boundaries, L = 200. h_i = 1 on a site with a localized hole and 0 otherwise. Every other site holds an Ising spin. l: Sr ions, x L^2 = 6000 of them at x = 0.15, each over the centre of a plaquette, 1.84 Angstrom above or below the plane, no two on the same place. (e^2/kappa) phi_ij: energy of two localized holes. (e^2/kappa) phi_il: energy of a localized hole and a Sr ion. e is the electron charge and kappa = 30 the dielectric constant. Both energies are read from a table file. For this folder the table is the pseudopotential, Eq. (13), file `tables_L200_switch.bin` of folder `07_Fig8_SecIVA_coulomb_pseudopotential`. w: a wall. lambda = 0.37 eV and nu_0 = 0.42 are the stiffness and the optimal filling of a wall. The number of localized holes is N_h = x L^2/2 = 3000 and stays fixed.

Walls. A spin is stored as its Neel label d = 0 or 1, with s = (-1)^(x+y) (1 - 2d), so that the two labels are the two Neel patterns. A domain is a connected set of spins of one label. A frustrated bond is a nearest-neighbour bond between two spins of different labels. A hole is on a wall when its spin neighbours include both labels. A wall is the boundary between two neighbouring domains: a connected set of frustrated bonds and holes that separate the same pair of domains, joined through common plaquettes. P_w is the number of frustrated bonds of the wall plus its holes. N_w is the number of its holes. A hole that touches k pairs of domains (k = 1 to 4) lies on k walls and counts 1/k in P_w and in N_w of each. In the set of the paper 2.9 percent of the holes lie on more than one wall. A change that leaves any hole off a wall is refused, so every localized hole is always on a wall.

## Method

Cooling (Metropolis Monte Carlo). Start: random labels, the holes placed at random so that each is on a wall. Sweep s = 0 to n - 1 runs at the temperature

T(s) = T_hi (T_lo / T_hi)^(s/n),  T_hi = 0.30 eV = 3481 K,  T_lo = 1e-4 eV = 1.16 K,  n = 21896.

One sweep is L^2 = 40000 attempts. An attempt is, with probability 0.4, the change of one spin. With probability 0.2, the change of two neighbouring spins. With probability 0.3, the move of a hole to a spin site within 2 sites or within 10 sites along each axis (each range with probability 1/2). With probability 0.1, the move of a hole to any spin site of the lattice. The spin that takes the place of a moved hole gets a random label. A change of energy dE is accepted when dE <= -T ln r, with r uniform in (0, 1).

First quench, after the last sweep. Every change of one spin, of two neighbouring spins, every move of a hole within 10 sites along each axis and every move of a hole to any site next to a wall, with either label on the vacated site, is applied when it lowers the energy by more than 1e-10 eV. Rounds are repeated until a round applies nothing.

Second quench. For each hole the configurations reached by hops of that hole inside the 81 sites within distance 5 of it are searched, with the spins following: on a hop to a nearest neighbour the spin of the target site takes the vacated site and the other label, on a hop to a diagonal or second neighbour it keeps its label. All other holes and all spins outside these 81 sites stay fixed. The search keeps at most 20000 configurations per hole and none more than 0.25 eV above the present state. If a kept configuration lies below the present state, the lowest one is applied. Passes through all holes alternate with the first quench until neither applies anything. Record of the set: 89.7 configurations applied per realization in the second quench, energy lowered by 1.26e-5 eV per Cu site, complete in 128 of 128 realizations. The panel "annealed" of the figure and the states of folders 11 and 16 are states after this second quench.

Sets. LB2 is the name of the set of this figure in the data files: pseudopotential table, 21896 sweeps from 0.30 eV, 128 realizations (seeds 1 to 128). LT2 is the same with the Thomas-Fermi table, Eq. (12) (used in folders 11 and 16). The file names in `data/` are those of realization 1 of LB2: `s0001.snap_<T>K.state` during the cooling, `s0001.dq.state` after the second quench.

## Files

| File | Content |
|---|---|
| `src/fig_loop_anneal_pseudopotential.py` | draws Fig. 11 from the six state files |
| `data/s0001.snap_1500K.state`, `_750K`, `_250K`, `_100K`, `_20K` (97 kB each) | realization 1 of LB2: five snapshots of the cooling |
| `data/s0001.dq.state` (97 kB) | the same realization after the second quench |
| `data/states_LB2/s0001.dq.state` to `s0128.dq.state` (128 files, 12.4 MB) | the states of all 128 realizations of LB2 after the second quench, same format. `states_LB2/s0001.dq.state` is the same file as `data/s0001.dq.state`. No script of this folder reads them. They are the states on which the densities of folder 11 (json files) and pass 0 of the census of folder 16 were computed |
| `data/cool_curve_LB2_20261126-054012.txt` (2 kB) | mean cooling curve of the 128 realizations of LB2, text table. Columns: sweep, temperature in K, energy per Cu in meV, number of frustrated bonds, wall filling N_w/P_w, number of walls, sites of the largest wall, accepted share of the hole moves, accepted share of the long-distance hole moves, largest difference between the tracked and the recomputed energy in eV. Two last lines: the same quantities after the first and after the second quench ("deep quench") |
| `figures/fig_loop_anneal_pseudopotential_20261126-131641.pdf`, `.png` | Fig. 11 as in the paper |

Format of a state file (text). Line 1: `L nSr sweeps E s0 s1 s2 s3`, with L the lattice size, nSr the number of Sr ions, `sweeps` the number of sweeps made (in a snapshot file: before the snapshot), E the energy in eV, s0 to s3 the state of the random number generator. Then nSr lines `px py sign`, one per Sr ion: the plaquette of the ion and +1 or -1 for above or below the plane. Then L lines of L characters, line y, character x: `0` and `1` are the two Neel labels, `2` is a localized hole.

## Requirements

Python 3 with numpy and matplotlib. The figure file of the paper was written with Matplotlib 3.10.5.

## Re-run record

On 2026-12-05 `python3 src/fig_loop_anneal_pseudopotential.py` was run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5. The new PNG equals the stored PNG byte for byte. Since that run one sentence of the header comment of the script was changed (the place where the file format is described). It was not run again after that change.

## Not included

- The programs that cool and quench the loop glass. They follow in a later release. A run is a function of the seed, the table and the options given under "Method". The snapshots were written for the first 8 seeds only.
- The other result files of the set LB2 (417 MB in all): snapshots of the other seeds, states before the quenches, lists of moves, logs.
- The table file of the pseudopotential: it is `data/tables_L200_switch.bin` of folder 07.
