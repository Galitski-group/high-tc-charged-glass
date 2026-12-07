# 09. One wall hole moved along a straight wall between two classical minima (Fig. 10, Sec. IV B)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:qtls` is Fig. 10, `eq:Ecl` is Eq. (10), `eq:phiscr` is Eq. (12), `eq:Hw` is Eq. (14)). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/` or `figures/`. Units are CGS-Gaussian with energies in eV and lengths in Angstrom, k_B = 1, 1 eV = 11604.5 K.

Terms. Arrangement (the paper's "realization"): one random placement of the Sr ions with its annealed hole configuration. Free stretch: the wall sites strictly between the two neighbouring holes of a hole on the same wall (the code calls it a cage). The sea: the itinerant holes.

## Reproduces

"Measured" runtimes are wall times of the run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the log of the original run on a cluster node with 128 cores.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| One wall hole moved from a classical minimum A to a second minimum B | Fig. 10 (p. 8), file `fig_onehole_move_hopindex_arr632_w22_18to30_20261120-230228` | arrangement 632 of 7000 (counted from 0), wall 22 (the column x = 88) of the 120 x 120 Thomas-Fermi set described under "Model" | `src/fig_qtls.py` (from the stored data of the one arrangement). The script that drew the paper's file from the full run: `src/fig_qtls_from_full_run.py` | `data/straight_wall_example_move.npz` | `python3 src/fig_qtls.py` | 0.3 s (measured) |
| "a second minimum B of its energy along the wall", "12 sites away" | caption of Fig. 10 (p. 8) | `site_A` = 18, `site_B` = 30 | `src/fig_qtls.py` | same file | as above | as above |
| "Gray bands: the neighboring holes on the same wall" | caption of Fig. 10 | `left_neighbour` = 15, `right_neighbour` = 33 | `src/fig_qtls.py` | same file | as above | as above |
| "Numbers: hop index along the path" | caption of Fig. 10 | hop index = (site - site_A) times the sign of (site_B - site_A), for the 17 sites 16 to 32 between the neighbouring holes. It runs from -2 to 14 | `src/fig_qtls.py` | same file, array `sites` | as above | as above |
| "Bottom: classical energy of the hole against the hop index", "with two sites beyond the initial and final positions" | caption of Fig. 10 and p. 8 | array `energy_K` (17 values, K above A). B lies 5.17 K above A. The largest value between A and B is 348.1 K, at site 23 (hop index 5) | `src/fig_qtls.py` (prints the values) | same file | as above | as above |
| "an example of a surviving quantum TLS" | unnumbered, p. 8 | the figure shows the classical energy V_i of Eq. (14) only. No diagonalization enters the figure, and the level splitting of H_w for this hole is not stored in this folder | none | none | none | none |
| Not printed: annealed configurations of the set of the example | Sec. IV A (procedure), Eq. (10), Eq. (12) | 7000 arrangements, 120 x 120 Cu sites | `src/wallsea_v2.py`, `src/wallsea_prod.sh` | `data/dos_walls_L120_x150_k30_n42_sw20000_R7000_prod_c128_20261115-181937.npz` (the output of the original run, 31.9 MB) | step 1 of "How to run" | 429 s on 128 cores after 61 s of compilation (recorded) |
| "varying it from t_w = 0 ... to t_w = 70 meV" | unnumbered, p. 8 | list `TW_MEV` = 0, 0.01, 0.03, 0.1, 0.3, 1, 3, 11.5, 30, 70 meV of the diagonalization of H_w on the 120 x 120 set. The 200 x 200 sets of Fig. 9 used 0 to 61 meV (folder 08) | `src/tls_cage.py` (run as a program) | its output is not included | `python3 src/tls_cage.py --data data/dos_walls_L120_x150_k30_n42_sw20000_R7000_prod_c128_20261115-181937.npz --wsdir src --nsamp 7000 --cores 128 --tag prod` | not recorded |
| "Keeping the neighboring holes fixed is justified for t_w <~ 1 meV" | unnumbered, p. 8 | `tls_cage.py` counts, for each t_w, the free stretches whose lowest state is centred off the annealed site (array `gs_off`). The bound is quoted from the record of the run of 2026-11-15: justified up to 1 meV, marginal at 3 meV, not justified at 11.5 meV and above, where the lowest state is centred off the annealed site for 30 percent of the holes. The output file of that run is not included | `src/tls_cage.py` | not included | as in the row above | not recorded |

## Model

Classical energy of a configuration of wall holes, Eq. (10), with e^2 = 14.3996 eV Angstrom:

E_cl = (1/2) sum_{i != j} h_i h_j U_hh(r_i - r_j) - sum_{i,l} h_i U_hS(r_i - R_l) + sum_w (lambda/(2L)) (N_w - nu_0 L)^2.

h_i = 0, 1 is the number of holes on wall site i, r_i the position of the site, R_l the position of Sr ion l, N_w the number of holes on wall w, L the number of sites of a wall, nu_0 = 0.42 the favoured number of holes per wall site, lambda = 0.37 eV the stiffness of the wall filling (named `K` in the code, `n0` for nu_0).

Thomas-Fermi screened Coulomb energy of two unit charges, Eq. (12), with in-plane wave vector q and height difference z: U(q, z) = (2 pi e^2/kappa) exp(-q|z|)/(q + q_s), q_s = 2 pi e^2 N_F/(kappa a^2). kappa = 30 is the dielectric constant, a = 3.80 Angstrom the lattice constant, N_F = 4.5 per eV per Cu the density of states of the itinerant holes, so q_s = 0.9398 per Angstrom. z = 0 for two holes and z = 1.84 Angstrom for a hole and a Sr ion.

In real space, as coded. Two holes a distance r apart: U_hh(r) = (e^2/kappa) [1/r - (pi/2) q_s (H_0(q_s r) - Y_0(q_s r))] for q_s r below 30, with H_0 the Struve function and Y_0 the Bessel function of the second kind, and (e^2/(kappa r)) [1/x^2 - 9/x^4 + 225/x^6] with x = q_s r above. Hole and Sr ion at in-plane distance r: U_hS(r) = (e^2/kappa) Int_0^infinity dq q/(q + q_s) J_0(q r) exp(-q z), by the Simpson rule on 60001 points up to q = 45/z, and by its large-distance series when q_s sqrt(r^2 + z^2) is above 30. J_0 is the Bessel function of the first kind. The interactions are summed over 7 x 7 periodic copies of the lattice.

Lattice of the set of the example: L x L = 120 x 120 Cu sites, periodic in both directions. 30 straight walls (columns x = 4w, w = 0 to 29), each of 120 sites. x L^2 = 2160 Sr ions (x = 0.15) at random among the 2 L^2 plaquette centres above and below the plane. 1512 wall holes (0.42 per wall site, 12 walls start with 51 holes and 18 walls with 50), their number fixed (mode `walls`). The remaining holes enter only through q_s. This set is not one of the 200 x 200 sets of Fig. 9, which were made by the program of folder 06.

## Method

Simulated annealing with the Metropolis rule: a randomly chosen hole attempts one of 20 moves (1, 2 or 3 sites along its wall in either direction, or to either neighbouring wall with a shift of -3 to 3 sites along it). Only the target site is tested for a hole. The move is accepted with probability min(1, exp(-dE/T_MC)), dE the change of E_cl. One sweep is one attempted move per hole. T_MC falls geometrically from 0.05 eV to 1e-4 eV in 20000 sweeps. During the first 90 percent of the sweeps the table of the hole potential is updated only within 3 walls and 12 rows of a moved hole (options `--rw`, `--ry`). It is recomputed exactly at the switch, and the last 10 percent of the sweeps use exact updates. Then a descent: each hole takes its first move that lowers E_cl by more than 1e-12 eV, repeated until none is left. The potential is recomputed and the descent is run a second time. Random seed of arrangement i: 20261115 + i, for the Sr positions and for the moves.

Energy drawn in the figure. For the chosen hole at site i_0 = A of wall w, with all other holes fixed: V_i = E_cl(hole at site i) - E_cl(hole at A), for every site i of the free stretch. As coded: V_i = W(i) - W(i_0) - U_per(i - i_0) + U_per(0), where W is the potential of all holes (the moved one included) minus the potential of the Sr ions on the wall sites and U_per is U_hh summed over the periodic copies of the lattice. The wall term does not change for a move along a wall. V_i is the diagonal term of the hopping Hamiltonian of Eq. (14), H_w = sum_i V_i |i><i| - t_w sum_i (|i><i+1| + h.c.), with t_w the hopping amplitude along the wall. The figure draws V_i on all 17 sites of the free stretch (sites 16 to 32 of wall 22) against the hop index (site minus 18). Hop indices -2, -1, 13 and 14 are the sites of the free stretch beyond A and beyond B.

## Files

| File | Content |
|---|---|
| `src/wallsea_v2.py` | annealing program: tables of U_hh and U_hS, annealing, descent, list of all single moves out of the minimum, annealed configurations of every arrangement |
| `src/wallsea_prod.sh` | job script of the production run (Slurm scheduler, one node of 128 cores) |
| `src/tls_cage.py` | module with the functions `landscape` (potentials of one stored arrangement) and `cage_eps` (V_i on the free stretch), used by `fig_qtls_from_full_run.py`. Run as a program it diagonalizes H_w for every wall hole of every arrangement for the list of t_w. Its header also describes a second mode (a whole wall as free fermions), which no figure of the paper uses |
| `src/fig_qtls_from_full_run.py` | the script that drew the figure of the paper. Reads the full output of the annealing run |
| `src/fig_qtls.py` | draws the same figure from `data/straight_wall_example_move.npz` |
| `data/straight_wall_example_move.npz` (41.7 kB) | numpy archive of arrangement 632, plain arrays: `L`, `number_of_walls`, `wall_spacing`, `wall`, `site_A`, `site_B`, `left_neighbour`, `right_neighbour`, `occupation[wall, site]` (1 for a hole), `sr_x`, `sr_y` (plaquettes of the Sr ions), `sites`, `energy_K` (V_i in K above A) |
| `data/dos_walls_L120_x150_k30_n42_sw20000_R7000_prod_c128_20261115-181937.npz` (31.9 MB) | the output of the production run of `wallsea_v2.py` in mode `walls`: `params` (one string, the JSON text of the options), the histograms of the move energies, and the annealed configurations of all 7000 arrangements (`states_packed`, uint8 [7000, 450], the 30 x 120 occupation bits of each arrangement. `sr_index`, uint16 [7000, 2160], plaquette index px L + py of each Sr ion) |
| `figures/fig_onehole_move_hopindex_arr632_w22_18to30_20261120-230228.pdf`, `.png` | Fig. 10 as in the paper |

## How to run

| Step | Command | Reads | Writes | Runtime, memory |
|---|---|---|---|---|
| 1 | `python3 src/wallsea_v2.py --mode walls --nsamp 7000 --cores 128 --tag prod` (or the four steps of `src/wallsea_prod.sh`, after replacing `<account>` in it) | nothing | `output/dos_walls_L120_x150_k30_n42_sw20000_R7000_prod_c128_<date-time>.npz` (about 32 MB) | 429 s for the 7000 arrangements on 128 cores after 61 s of compilation (recorded). The whole job script, four steps: 23 min 51 s (recorded). Memory not recorded |
| 2 | `python3 src/fig_qtls_from_full_run.py data/dos_walls_L120_x150_k30_n42_sw20000_R7000_prod_c128_20261115-181937.npz` (the stored output of the original run), or the same with the npz of a new step 1 | the npz, `src/wallsea_v2.py`, `src/tls_cage.py` | `output/fig_onehole_move_hopindex_arr632_w22_18to30.pdf`, `.png` | not recorded |
| 2' | `python3 src/fig_qtls.py` | `data/straight_wall_example_move.npz` | `output/fig_qtls.pdf`, `.png` | 0.3 s (measured) |

With the npz of a new step 1, step 2 reproduces the figure of the paper only if step 1 reproduces arrangement 632 bit for bit. The seeds are fixed, so this is expected on the same software. It has not been tested.

## Requirements

Python 3 with numpy, scipy, numba, matplotlib. Versions in the records: the annealing run of 2026-11-15 used Python 3.10, numpy 2.2.6, scipy 1.15.3, numba 0.68.0, llvmlite 0.50.0. The figure files of the paper were written with Matplotlib 3.10.8.

## Re-run record

On 2026-12-05 `python3 src/fig_qtls.py` was run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5. The new PNG (1036 x 1020 pixels) equals the stored PNG in every pixel. The files differ in bytes because the stored one carries the tag of Matplotlib 3.10.8. The script printed V_B = 5.17 K and 348.1 K for the highest point between A and B. A direct reading of the data file in the same run gave 5.17284705 K at site 30 and 348.14468209 K at site 23.

Steps 1 and 2 and the program mode of `src/tls_cage.py` were not re-run.

## Not included

- The other three output files of the production job (mode `sea`, and the two check runs of 256 arrangements). Step 1 and `src/wallsea_prod.sh` regenerate them.
- The output of `tls_cage.py` run as a program on the stored file (levels of every wall hole for the ten values of t_w). The command is in the table "Reproduces".
