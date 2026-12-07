# 08. Stripe glass: density of one-hole moves and of quantum two-level systems (Fig. 9, Secs. IV A and IV B, Eq. (14))

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:dosstraight` is Fig. 9, `eq:Ecl` is Eq. (10), `eq:phiscr` is Eq. (12), `eq:phipp` is Eq. (13), `eq:Hw` is Eq. (14)). All commands are run from this folder. Scripts write into `output/` and never into `data/` or `figures/`. k_B = 1: energies are in eV in the files and in K on the axes, 1 K = 8.617333e-5 eV.

Set names (defined in the README of folder `06_Fig7_SecIVA_stripe_glass_annealing`): WB1 + WB1x = pseudopotential, 1024 realizations. WT2 + WT2x = Thomas-Fermi, 1024 realizations, same cooling. WB1, WB1rc, WB1rc47, WB1p4, WT2, WB1nl = the six forms of the interaction, 128 realizations each.

## Reproduces

"Measured" runtimes are wall times of the run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the logs of the original runs.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Densities of the stripe glass, three panels | Fig. 9 (p. 7), file `fig_stripe_dos_three_panels_20261126-143432` | densities per K per Cu against energy in K | `src/fig_stripe_dos_three_panels.py` | all files of `data/` except the numbers file | `python3 src/fig_stripe_dos_three_panels.py` | 0.6 s (measured) |
| Panel (a): density of one-hole moves for six choices of Coulomb, L = 200, x = 0.15, kappa = 30, 128 realizations each | Fig. 9(a) | symbols and lines as in the caption: WT2 squares, WB1nl triangles, WB1 circles, WB1rc and WB1rc47 dotted, WB1p4 dashed. `nsamp` = 128 and `ncu` = 5,120,000 in each folder | `src/dos_moves.py` (lists and histograms), figure script | six folders `data/dos_moves_<set>_L200_R128_<stamp>/` | step 1 of "How to run", then the figure script | 17 s for 128 realizations on 16 cores (recorded) |
| Panel (b): Thomas-Fermi, 1024 realizations, "4 x 10^7 Cu sites" | Fig. 9(b) | 1024 x 200^2 = 4.096e7 Cu sites | `src/dos_moves.py`, `src/dos_hw.py`, `src/dos_pool.py`, `src/dos_summary.py` | keys `ref_*` of `data/dos_SD1_20261126-143119.npz` and `data/dos_SD2a_20261126-143119.npz` | steps 1 to 3 | 43 s and 85 s for 896 realizations on 128 cores (recorded) |
| Panel (c): pseudopotential, 1024 realizations | Fig. 9(c) | the same with the sets WB1 + WB1x | the same | keys `main_*` of the same two files | steps 1 to 3 | as above |
| Quantum curves for t_w = 0.3, 1, 3 meV, "shown below 2 t_w" | Fig. 9(b), (c) | mask of the figure script: bin centre below 2 t_w = 6.96 K, 23.2 K, 69.6 K | `src/dos_hw.py`, figure script | keys `*_tw0.3_*`, `*_tw1_*`, `*_tw3_*` of `data/dos_SD2a_20261126-143119.npz` | steps 1 to 4 | as above |
| "about 0.03 K for Thomas-Fermi and 0.2 K for the pseudopotential" (lowest move of a typical realization) | unnumbered, p. 7 | median over the 1024 realizations of the lowest move of each: 0.0344 K (Thomas-Fermi), 0.160 K (pseudopotential) | `src/dos_summary.py` | `data/dos_numbers_20261126-143119.json`, `sets.ref.classical_lowest_move_K.median`, `sets.main.classical_lowest_move_K.median` | step 3 | seconds (not recorded) |
| "rare moves across the 1024 realizations as low as 10^-4 K" | unnumbered, p. 7 | smallest move: 1.33e-4 K (pseudopotential), 7.6e-5 K (Thomas-Fermi) | `src/dos_summary.py` | same file, key `smallest` of the same two entries | step 3 | as above |
| "spans across three orders of magnitude in energy" (flat density of one-hole moves) | unnumbered, p. 7 | per eV per Cu: 1.253 +- 0.020 between 0.1 and 1 K and 1.280 +- 0.006 between 1 and 10 K (pseudopotential), 6.086 +- 0.044 and 5.581 +- 0.013 (Thomas-Fermi). By half decade in the logs of the runs: 1.25 to 1.41 from 3.2e-3 K to 31.6 K (pseudopotential), 5.1 to 6.4 from 1e-3 K to 31.6 K (Thomas-Fermi) | `src/dos_moves.py`, `src/dos_summary.py` | `data/dos_numbers_20261126-143119.json`, keys `classical_0.1_to_1K`, `classical_1_to_10K`. Binned curves: `data/dos_SD1_20261126-143119.npz`. The logs are not included | steps 1 to 3 | as above |
| One-hole Hamiltonian H_w: each wall hole hops between its two neighbouring holes, which are kept fixed | Eq. (14) | functions `chain_eps` (V_i) and `process` (matrix, `np.linalg.eigh`, splitting E_1 - E_0) | `src/dos_hw.py` | none | step 1 | 20 s for 128 realizations on 16 cores (recorded) |
| "varying it from t_w = 0 ... to t_w = 70 meV" | unnumbered, p. 8 | the runs on the 200 x 200 sets used t_w = 0, 0.3, 1, 3, 10, 30, 61 meV (default of `--tw`). The list 0, 0.01, 0.03, 0.1, 0.3, 1, 3, 11.5, 30, 70 meV is that of `tls_cage.py` in folder `09_Fig10_SecIVB_stripe_one_hole_move`, which ran on the 120 x 120 set of that folder | `src/dos_hw.py` | `data/dos_numbers_20261126-143119.json`, keys `quantum_0.1_to_10K.tw_<value>_meV` | step 1 | as above |
| "the quantum TLS DoS remains approximately flat below the edge" at 2 t_w | unnumbered, p. 8, Fig. 9(b), (c) | coloured curves of the figure. Between 0.1 and 10 K at t_w = 1 meV: 0.0397 per eV per Cu (1389 systems, pseudopotential), 0.321 (11224 systems, Thomas-Fermi), against 1.277 and 5.627 for the one-hole moves | `src/dos_hw.py`, `src/dos_summary.py` | `data/dos_SD2a_20261126-143119.npz`, `data/dos_numbers_20261126-143119.json` | steps 1 to 4 | as above |
| "The flatness appears largely independent of the model" | unnumbered, p. 1 (abstract) | panel (a): six forms of the Coulomb interaction. Other controls: folder `18_SecIVA-C_glass_controls` | as panel (a) | as panel (a) | as panel (a) | as panel (a) |

## Model

Classical energy E_cl of a configuration of wall holes: Eq. (10), written out in the README of folder 06. The states analysed here are the quenched states of folder 06, each a local minimum of E_cl with respect to the 20 moves of a hole (hops by 1, 2, 3 sites along its wall, hops to either neighbouring wall with a shift of up to 3 sites).

One-hole moves (`dos_moves.py`). For every hole of a quenched state and each of its 20 moves with an empty target site, the energy of the move is dE = E_cl(after) - E_cl(before), all other holes fixed. Density of moves:

n(E) = (number of moves with energy in the bin) / (bin width x N_s x L^2),

with N_s the number of realizations and L^2 = 40000 the number of Cu sites of one realization. Only dE > 0 is counted. Bins: 20 per decade in K from 1e-4 K to 1e4 K. The figure joins five of them into quarter decades.

Quantum two-level systems (`dos_hw.py`, Eq. (14)). For every wall hole, with all other holes fixed:

H_w = sum_i V_i |i><i| - t_w sum_i ( |i><i+1| + |i+1><i| ).

|i> is the state with the hole on wall site i. The sites i are those of the wall strictly between the two neighbouring holes of the same wall (an open chain of n sites). V_i = E_cl(hole at i) - E_cl(hole at its site in the quenched state). t_w is the hop amplitude along the wall, a parameter. The matrix is diagonalized exactly. The two lowest levels E_0, E_1 of each hole form a two-level system with the splitting E = E_1 - E_0. A hole with n = 1 has none. The density of two-level systems is the histogram of E over all holes with the same normalization as above. For two neighbouring free sites of classical energy difference eps the splitting is sqrt(eps^2 + (2 t_w)^2), so no such pair lies below 2 t_w. The figure shows the density below 2 t_w only.

The black curves of panels (b) and (c), labelled "classical (t_w = 0)", are the density of the 20 one-hole moves of the annealing list (`dos_moves.py`). This list includes hops to the neighbouring walls and stops at 3 sites along the wall. `dos_hw.py` also stores the t_w = 0 limit of H_w (lowest pair of every hole on its chain, any distance, same wall only), which the figure does not draw. Counts between 0.1 and 10 K: 196634 moves of the list against 182782 lowest pairs at t_w = 0 (Thomas-Fermi), 44639 against 42678 (pseudopotential).

Cuts of the drawing. Panel (a): quarter-decade bins with fewer than 15 moves and bins outside 0.008 K to 12 K are left out. Panels (b), (c): bins of the black curve with fewer than 15 moves, bins of the coloured curves with fewer than 10 (b) or 3 (c) systems, and energies below 0.01 K (b) or 0.1 K (c) are left out. In panel (a) the set WB1nl was cooled from 0.156 eV in 23662 sweeps, the other five sets from 0.33 eV in 26073 sweeps.

Units of the figure. Panel (a) divides the counts by the bin width in K and by the number of Cu sites. Panels (b) and (c) multiply the stored densities per eV per Cu by 8.617333e-5 eV/K. Both are per K per Cu.

## Words used in the files

"The draft" in comments, in printed lines and in the text entries of `data/dos_numbers_20261126-143119.json` means the paper. "The 20 moves of the draft's list" are the moves of the annealing. "Switch" in file names is the pseudopotential of Eq. (13). In the numbers file `sets.main` is the pseudopotential (WB1 + WB1x), `sets.ref` is Thomas-Fermi (WT2 + WT2x), and `sets.c0` is Thomas-Fermi with the cooling from 0.05 eV in 20000 sweeps (WT1 + WT1x, used in folder 16 and not in Fig. 9).

## Files

| File | Content |
|---|---|
| `src/dos_common.py` | module: tables, list of states, potential on the wall sites, move energy, bins. Imports `sw_core.py` from `../06_Fig7_SecIVA_stripe_glass_annealing/src` for one check (the path is set by a `sys.path` line at the top of the file, relative to the location of the file) |
| `src/dos_moves.py` | lists and histograms of the one-hole moves of a set |
| `src/dos_hw.py` | diagonalization of H_w for every hole of a set, histograms and lists of the two-level systems |
| `src/dos_set.sh` | Slurm job script (Slurm: the batch system of the cluster) that runs the two programs on one set |
| `src/dos_pool.py` | sums the result files of several blocks of realizations of one model |
| `src/dos_summary.py` | binned curves of a main set and a reference set (files `dos_SD1_*.npz`, `dos_SD2a_*.npz`) and the numbers file `dos_numbers_*.json` |
| `src/dos_below2t.py` | counts of two-level systems below 2 t_w and by the distance of the two states (table, not a figure of the paper) |
| `src/dos_plot.py` | survey figures and a table with the range of flat density (not a figure of the paper) |
| `src/fig_stripe_dos_three_panels.py` | draws Fig. 9 |
| `data/dos_moves_<set>_L200_R128_<stamp>/` (six folders, 11 kB each) | numpy files: `hist.npy` (int64 [7, 162], moves per move type and bin, first and last column below and above the range), `edges_K.npy` (161 bin edges in K), `ncu.npy` (Cu sites of all realizations), `nsamp.npy` (realizations). They are members of the result file of `dos_moves.py` with that name |
| `data/dos_SD1_20261126-143119.npz` (3.7 kB) | one-hole moves of the two pooled sets: `main_E_K`, `main_density_per_eV_per_Cu`, `main_error`, `main_counts` and the same with `ref_` |
| `data/dos_SD2a_20261126-143119.npz` (10 kB) | two-level systems: the same four arrays for `main_tw0.3_`, `main_tw1_`, `main_tw3_` and `ref_tw0.3_`, `ref_tw1_`, `ref_tw3_` |
| `data/dos_numbers_20261126-143119.json` (16 kB) | numbers of the pooled sets: counts and densities of the one-hole moves in three windows, lowest moves, two-level systems for each t_w, counts by distance |
| `data/run_files/dos_moves_<set>_L200_R<n>_<stamp>.npz` (six files, 84 MB together with the next row) | complete output files of `dos_moves.py` of the original run for the sets WB1, WB1rc, WB1rc47, WB1p4, WB1nl (128 realizations each, 5.9 MB to 13.6 MB) and for the block WB1x (896 realizations, 45 MB): histograms, the list of every one-hole move below 600 K, the lowest move of each realization. Keys: header of `src/dos_moves.py` |
| `data/run_files/dos_hw_<set>_L200_R<n>_<stamp>.npz` (four files, 28 kB to 100 kB) | complete output files of `dos_hw.py` for WB1, WB1x, WT2, WT2x: histograms of the two-level systems for the seven values of t_w. Keys: header of `src/dos_hw.py` |
| `figures/fig_stripe_dos_three_panels_20261126-143432.pdf`, `.png` | Fig. 9 as in the paper |

All arrays in `data/` are plain numeric arrays. No file needs pickle. In the two npz files `E_K` is the geometric centre of a quarter-decade bin in K, `error` is sqrt(N) in the units of the density, and bins with fewer than 3 entries are left out.

## How to run

`<06>` = `../06_Fig7_SecIVA_stripe_glass_annealing/output`, the set folders written by the cooling program. `<stamp>` is the date and time that the programs put into their file names. Replace `<account>` and `<partition>` by the allocation and the partition of your cluster.

| Step | Command | Reads | Writes | Runtime, memory |
|---|---|---|---|---|
| 1 | `python3 src/dos_moves.py --set <06>/WB1 --cores 16 --tag WB1 --out output/WB1` and `python3 src/dos_hw.py --set <06>/WB1 --cores 16 --tag WB1 --out output/WB1` | the sample files and `tables.bin` of the set | `output/WB1/dos_moves_WB1_L200_R128_<stamp>.npz`, `dos_hw_WB1_..npz`, `tls_list_WB1_..npz` | 17 s and 20 s for 128 realizations on 16 cores (recorded). 43 s and 85 s for 896 realizations on 128 cores (recorded, WT2x). The job asked for 16 GB |
| 1, as a job | `sbatch --account=<account> -p <partition> -t 9 --export=ALL,SET=WB1 src/dos_set.sh` | the same | the same | the same |
| 2 | `python3 src/dos_pool.py moves output/WB1pool_moves.npz <moves file of WB1> <moves file of WB1x>` and the same with `hw`. Likewise for WT2 and WT2x | result files of step 1 | pooled files of 1024 realizations | seconds, not recorded |
| 3 | `python3 src/dos_summary.py <stamp> --out output --main pseudopotential <pooled moves WB1> <pooled hw WB1> --ref Thomas-Fermi <pooled moves WT2> <pooled hw WT2>` | pooled files | `output/dos_SD1_<stamp>.npz`, `dos_SD2a_<stamp>.npz`, `dos_numbers_<stamp>.json` and small figures | seconds, not recorded |
| 4 | `python3 src/fig_stripe_dos_three_panels.py` | `data/` | `output/fig_stripe_dos_three_panels.pdf`, `.png` | 0.6 s (measured) |

Step 1 is repeated for the eight sets WB1, WB1x, WT2, WT2x, WB1rc, WB1rc47, WB1p4, WB1nl. The command line of step 3 is reconstructed from the labels and file names in the numbers file. The original run gave a third set with `--control`.

To draw the figure from a new run: put `dos_SD1_<stamp>.npz` and `dos_SD2a_<stamp>.npz` of step 3 into a copy of `data/` under the two names that the figure script reads, and for each of the six sets store the arrays `hist`, `edges_K`, `ncu` of its `dos_moves` file as `.npy` files in a folder `dos_moves_<set>_L200_R128_<stamp>/`.

## Requirements

Python 3 with numpy and numba for `dos_moves.py` and `dos_hw.py`, numpy and matplotlib for the other programs. Versions in the records: numpy 2.2.6 and scipy 1.15.3 on the cluster. The figure files of the paper were written with Matplotlib 3.10.5. The versions of Python and of numba of the cluster runs are not recorded.

## Re-run record

On 2026-12-05 `python3 src/fig_stripe_dos_three_panels.py` was run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5. The new PNG equals the stored PNG byte for byte. The new PDF differs in the line of the creation date only. In the same run the six folders `data/dos_moves_*/` were read: `nsamp` = 128 and `ncu` = 5120000 in each. Since that run only comment lines of the figure script were changed (folder names). It was not run again after that change.

Steps 1 to 3 were not re-run. In `src/dos_common.py` the path line that imports `sw_core.py` and in `src/dos_set.sh` the default folder of the set were changed to the folder names of this release after the original runs. These two files have not been executed in their present form.

## Not included

- The result files of `dos_moves.py` for the Thomas-Fermi sets WT2 (51 MB) and WT2x (360 MB). Step 1 writes them. For WT2 the four arrays that the figure needs are in `data/dos_moves_WT2_L200_R128_20261126-142233/`. The result files of the other sets are in `data/run_files/`.
- The lists of two-level systems `tls_list_*.npz` (99 MB to 1.1 GB). Step 1 writes them.
- The pooled result files of 1024 realizations (36 kB and 112 kB). Step 2 writes them. For the pseudopotential step 2 can be run on the files of `data/run_files/` (sets WB1 and WB1x). This has not been done.
- The quenched states: see the README of folder 06.
- The logs of the runs.
- Programs that give no number of the paper: one that puts the curves of several sets into one file and one that draws the energy of a single hole along its chain. The options `--old` and `--wsdir` of `dos_moves.py` and `dos_hw.py` read results of an earlier program that is not part of this folder.
