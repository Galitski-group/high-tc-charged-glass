# 06. Classical stripe glass: simulated annealing and quench (Fig. 7, Sec. IV A, Eq. (10))

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:wallstate` is Fig. 7, `eq:Ecl` is Eq. (10), `eq:phiscr` is Eq. (12), `eq:phipp` is Eq. (13), `fig:dosstraight` is Fig. 9). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/` or `figures/`. k_B = 1, so temperatures are given in eV or in K (1 K = 8.617333e-5 eV).

## Reproduces

"Measured" runtimes are wall times of the run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the logs of the original runs on a cluster node with 128 cores.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Part of one annealed configuration of the stripe glass | Fig. 7 (p. 6), file `fig_stripe_glass_state_20261126-131207` | eight of the 50 walls, 100 sites along each, L = 200, x = 0.15, kappa = 30 (`NW, NY = 8, 100` in the script, array `occ` of shape [50, 200]) | `src/fig_stripe_glass_state.py` | `data/stripes_pseudopotential_rc3.65_state_sample1.npz` | `python3 src/fig_stripe_glass_state.py` | 0.3 s (measured) |
| Classical energy of a configuration of wall holes | Eq. (10) | functions `_energy`, `energy_direct`, `d_move` | `src/sw_core.py` | a table file of folder `07_Fig8_SecIVA_coulomb_pseudopotential` | self-test: `python3 src/sw_core.py ../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_switch.bin` | not recorded |
| nu_0 = 0.42, lambda = 0.37 eV | Sec. IV A (p. 6), parameters of Eq. (10) | constants `NU0 = 0.42`, `LAM = 0.37`. Their origin (wall energy by DMRG) is in folder `04_Fig4_SecII_wall_energy_dmrg` | `src/sw_core.py` | `data/WB1_set.json`, keys `nu0`, `lam` | none | none |
| "L x L copper sites (L = 200) with periodic boundary conditions", "L/4 parallel domain walls of L sites each, four lattice constants apart" | unnumbered, p. 7 | `L` = 200, `SPACING = 4`, `nw = L // SPACING` = 50. All index arithmetic is modulo L | `src/sw_core.py` | `data/WB1_set.json`, key `L` | none | none |
| Sr ions "placed at random among the 2 L^2 plaquette centers", 1.84 Angstrom above and below the plane | unnumbered, p. 7 | function `make_sample`: the first round(x L^2) = 6000 entries of a random permutation of the 2 L^2 places. Height `ZSR_A = 1.84`, used in the tables of folder 07 | `src/sw_core.py` | none | none | none |
| "Each wall initially holds nu_0 L holes at random sites" | unnumbered, p. 7 | `make_sample`: 84 holes on each wall, 4200 in all | `src/sw_core.py` | none | none | none |
| Metropolis rule, probability min(1, exp(-dE/T_MC)) | unnumbered, p. 7 | function `cool`: `if d <= 0.0 or np.random.random() < math.exp(-d / T)` | `src/sw_cool.py` | none | none | none |
| "hops by one, two, or three sites along the wall" in either direction, and hops to either neighboring wall "with a shift of up to three sites" | unnumbered, p. 7 | arrays `MDW`, `MDY`: 6 + 7 + 7 = 20 moves | `src/sw_core.py` | none | none | none |
| T_MC lowered geometrically "from 0.33 eV to 10^-4 eV over 2.6 x 10^4 sweeps" | unnumbered, p. 7 | `T0` = 0.33, `T1` = 0.0001, `nsweeps` = 26073 | `src/sw_cool.py` | `data/WB1_set.json` | step 1 of "How to run" | 187 s per realization on one core, 217 s for 128 realizations on 128 cores (recorded) |
| Quench: "each hole takes the first of its allowed moves" that lowers the energy | unnumbered, p. 7 | function `finish` | `src/sw_cool.py` | none | part of step 1 | included above |
| "50 walls, 6000 Sr ions, and 4200 holes on the walls", "1024 independent realizations of the Sr positions" | unnumbered, p. 7 | `XDOP = 0.15`. The figure script asserts 50 walls, 4200 holes, 6000 Sr ions. Seeds 1 to 1024 (sets WB1, WB1x and WT2, WT2x below) | `src/sw_cool.py`, `src/cool_set.sh`, `src/cool_setx.sh`, `src/cool_submit_WT2.sh` | not included (see "Not included") | steps 1 to 3 of "How to run" | 207 s per block of 128 realizations on 128 cores, pseudopotential. 431 s, Thomas-Fermi (recorded) |

## Model

Energy of a configuration, Eq. (10):

E_cl = (e^2/kappa) [ (1/2) sum_{i != j} h_i h_j phi_ij - sum_{i,l} h_i phi_il ] + sum_w (lambda/2L) (N_w - nu_0 L)^2

h_i = 0 or 1 is the number of holes on wall site i. The index l runs over the Sr ions. N_w = sum_{i in w} h_i is the number of holes on wall w. L is the number of sites of a wall. nu_0 = 0.42 is the filling of a wall with the lowest wall energy. lambda = 0.37 eV is the stiffness of the wall energy around that filling. phi_ij is the Coulomb potential between two wall sites and phi_il between a wall site and a Sr ion, in units of 1/length. e is the electron charge and kappa = 30 the dielectric constant. The programs read U_ij = (e^2/kappa) phi_ij and U^s_il = (e^2/kappa) phi_il in eV from a table file. The tables and the programs that make them are in folder `07_Fig8_SecIVA_coulomb_pseudopotential`.

Geometry. L x L copper sites with L = 200, periodic in both directions. Lengths are in units of the lattice constant a = 3.80 Angstrom. There are L/4 = 50 straight walls along y. Wall w is the column x = 4 w. The Sr content is x = 0.15. The x L^2 = 6000 Sr ions sit over plaquette centres, 1.84 Angstrom above or below the plane, at places drawn at random among the 2 L^2 places. Each wall starts with nu_0 L = 84 holes at random sites, 4200 holes in all. The remaining holes are itinerant and enter only through the screening in the tables.

## Method

Simulated annealing with the Metropolis rule, then a quench. T_MC is the temperature of the annealing.

1. One attempt: a hole is drawn at random, and one of its 20 moves is drawn at random. The 20 moves are hops by 1, 2 or 3 sites along the wall in either direction (6 moves) and hops to either neighbouring wall with a shift of -3 to 3 sites along it (14 moves). An attempt on an occupied site is rejected. Otherwise the move is accepted with the probability min(1, exp(-dE/T_MC)), where dE is the change of E_cl.
2. One sweep is 4200 attempts. The hole of each attempt is drawn at random, so a hole is tried once per sweep on average. In sweep s = 0 .. n - 1 the temperature is T_MC = T0 (T1/T0)^(s/(n - 1)), with T0 = 0.33 eV, T1 = 1e-4 eV, n = 26073 sweeps.
3. Quench: the program goes through the holes one by one. Each hole takes the first of its 20 moves, in the order of the arrays `MDW`, `MDY`, that lowers the energy by more than 1e-12 eV. This is repeated until a pass over all holes makes no move.

The program keeps the potential V_i = -sum_l U^s_il + sum_{j != i} h_j U_ij on every wall site. The energy change of a hole going from site i to the empty site j is

dE = V_j - V_i - U_ij + (lambda/2L) [ (N_wi - 1 - n0)^2 - (N_wi - n0)^2 + (N_wj + 1 - n0)^2 - (N_wj - n0)^2 ],  n0 = nu_0 L.

The last term is present only when the two sites are on different walls (wi and wj are the walls of i and j).

Sets. A set is one folder of realizations with one table and one schedule. The set names are those of the data files of this folder and of folders 08 and 16.

| Set | Interaction (table of folder 07) | T0 (eV) | Sweeps | Seeds | Used in |
|---|---|---|---|---|---|
| WB1, WB1x | pseudopotential, r_c = 3.65 a, Eq. (13) | 0.33 | 26073 | 1 to 128, 129 to 1024 | Fig. 7 (seed 1), Fig. 9(a), Fig. 9(c), folder 16 |
| WT2, WT2x | Thomas-Fermi, Eq. (12) | 0.33 | 26073 | 1 to 128, 129 to 1024 | Fig. 9(a) (WT2), Fig. 9(b) |
| WB1rc | pseudopotential, r_c = 2.58 a | 0.33 | 26073 | 1 to 128 | Fig. 9(a) |
| WB1rc47 | pseudopotential, r_c = 4.71 a | 0.33 | 26073 | 1 to 128 | Fig. 9(a) |
| WB1p4 | pseudopotential with the weight exp(-(d/r_c)^4) | 0.33 | 26073 | 1 to 128 | Fig. 9(a) |
| WB1nl | nonlinear Thomas-Fermi pair energies | 0.156 | 23662 | 1 to 128 | Fig. 9(a) |
| WT1, WT1x | Thomas-Fermi, Eq. (12) | 0.05 | 20000 | 1 to 128, 129 to 1024 | folders 16, 17 and 18, no figure of the paper |

For a given seed all sets have the same Sr positions and the same start. The set WB1nl has the same number of sweeps per decade of temperature as the sets cooled from 0.33 eV. Fig. 7 also shows the Cu sites between the walls as grey dots.

## Files

| File | Content |
|---|---|
| `src/sw_core.py` | module: tables, geometry, potential, energy, move energies, random start, sample files. Imported by `sw_cool.py`, by `dos_common.py` of folder 08 and by the programs of folder 16 |
| `src/sw_cool.py` | cooling and quench of one set, one process per realization |
| `src/cool_set.sh` | Slurm job script (Slurm: the batch system of the cluster) for a set of 128 seeds |
| `src/cool_setx.sh` | the same for one block of 128 seeds of a set with more seeds |
| `src/cool_submit_WT2.sh` | submission of the sets WT2 and WT2x (eight jobs) |
| `src/FORMAT.md` | geometry, indices, table file format, contents of a sample file, list of the sets |
| `src/fig_stripe_glass_state.py` | draws Fig. 7 |
| `data/stripes_pseudopotential_rc3.65_state_sample1.npz` (83 kB) | numpy archive with three plain arrays of the sample file of seed 1 of the set WB1: `L` (integer 200), `occ` (int8 [50, 200], 1 for a hole on wall site [wall, site]), `sr` (int32 [6000, 3], rows: plaquette x, plaquette y, sign of the height above the plane). No pickled object |
| `data/WB1_set.json` (288 bytes) | options of the set WB1 as written by `sw_cool.py`: lattice size, schedule, md5 sum of the table file, lambda, nu_0, x, program stamps, first seed, number of realizations |
| `figures/fig_stripe_glass_state_20261126-131207.pdf`, `.png` | Fig. 7 as in the paper |

In comments and output strings of the programs the word "draft" means the paper.

## How to run

`<table>` is a table file of `../07_Fig8_SecIVA_coulomb_pseudopotential/data/`. Replace `<account>` and `<partition>` by the allocation and the partition of your cluster.

| Step | Command | Reads | Writes | Runtime, memory |
|---|---|---|---|---|
| 0 | `python3 src/sw_core.py ../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_switch.bin` | the table | prints the self-test (energy from the potential against the double sum, move energies against energy differences) | not recorded |
| 1 | `python3 src/sw_cool.py --table ../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_switch.bin --out output/WB1 --mode 0 --nsweeps 26073 --T0 0.33 --T1 1e-4 --nsamp 128 --seed0 1 --cores 128` | the table | `output/WB1/set.json`, `s0001.npz` .. `s0128.npz`, markers, `summary.npz` | 187 s per realization on one core, 217 s for the set on 128 cores (recorded). Memory not recorded (the job had a whole node) |
| 1, as a job | `sbatch --account=<account> -p <partition> -t 11 --export=ALL,SET=WB1,TABLE=<table>,MODE=0,NSWEEPS=26073,T0=0.33,T1=1e-4,NSAMP=128,SEED0=1 src/cool_set.sh` | the table | the same | the same |
| 2 | seven jobs `src/cool_setx.sh` with `SET=WB1x` and `SEED0` = 129, 257, 385, 513, 641, 769, 897, other variables as in step 1 | the table | `output/WB1x/s0129.npz` .. `s1024.npz` | 207 s per block on 128 cores (recorded, first block) |
| 3 | `bash src/cool_submit_WT2.sh` after editing the account and the partition in it | `tables_L200_tf_D1.bin` of folder 07 | `output/WT2`, `output/WT2x` | 393 s per realization on one core, 431 s for 128 realizations on 128 cores (recorded) |
| 4 | `python3 src/fig_stripe_glass_state.py` | `data/stripes_pseudopotential_rc3.65_state_sample1.npz` | `output/fig_stripe_glass_state.pdf`, `.png` | 0.3 s (measured) |

The other sets of 128 seeds use step 1 with their table and, for WB1nl, with `--nsweeps 23662 --T0 0.156`. The sets WT1 and WT1x use steps 1 and 2 with `tables_L200_tf_D1.bin`, `--nsweeps 20000 --T0 0.05`. To draw the figure from a new run, store the arrays `L`, `occ`, `sr` of `output/WB1/s0001.npz` under the name read by step 4 in a copy of `data/`.

## Requirements

Python 3 with numpy and numba for the simulation, numpy and matplotlib for the figure. Versions in the records: numpy 2.2.6 on the cluster. The figure files of the paper were written with Matplotlib 3.10.5. The versions of Python and of numba of the cluster runs are not recorded.

## Re-run record

On 2026-12-05 `python3 src/fig_stripe_glass_state.py` was run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5. The new PNG equals the stored PNG byte for byte. The new PDF differs from the stored PDF in the line of the creation date only. Since that run only comment lines of the script were changed (folder names). It was not run again after that change.

The self-test of `src/sw_core.py` could not be run on 2026-12-05: the package numba was not installed in the interpreter of that run. For the same reason the cooling program `src/sw_cool.py` was not re-run. The stored state of seed 1 and the recorded runtimes are those of the run of 2026-11-26. Whether a new run reproduces seed 1 bit for bit depends on the versions of numpy and numba and has not been tested.

## Not included

- The sample files of the sets. One sample file is about 225 kB. The 128 files of a set of 128 seeds are about 29 MB, the 1024 files of one interaction about 230 MB. They are regenerated by steps 1 to 3 from the tables of folder 07 and the seeds. The random numbers are drawn in a fixed order, so a set is a function of its table, its options and its seeds.
- Programs of the run that give no number of the paper: a pilot that measures the accepted share of moves at fixed temperature (used to choose the start temperature), a consistency check of finished sets, and a program for statistics of the cooled states.
