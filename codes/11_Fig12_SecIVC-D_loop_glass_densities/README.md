# 11. Loop glass: densities of classical moves and of quantum two-level systems (Fig. 12, Secs. IV C and IV D)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:loopdos` is Fig. 12, `eq:Eloop` is Eq. (15), `eq:phiscr` is Eq. (12), `eq:phipp` is Eq. (13)). All commands are run from this folder unless stated. k_B = 1, 1 K = 8.617333e-5 eV. Densities are per eV per Cu site.

This folder holds the data of the figure, the scripts that count and draw them, and the model and the method in equations. The programs that generate the loop-glass states follow in a later release.

The paper uses two definitions of a two-level system of the loop glass. Fig. 12 uses definition A (caption of Fig. 12: the holes hop between the sites of their classical moves, spins fixed). The text of Sec. IV D gives definition B (one hole hops with its spins, with three hop amplitudes). This folder holds the data of both. They are defined under "Model".

## Reproduces

No script of this folder has been run in its present form (see "Re-run record"). "Recorded" runtimes are taken from the logs of the original runs.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Densities of the loop glass with the pseudopotential, 200 x 200 sites, 128 realizations | Fig. 12 (p. 9), file `fig_loop_dos_n123_20261206-002626` | classical one-hole moves (circles) and two-level systems of one, two, three holes at a hop of 1 meV (squares, triangles, diamonds), definition A, eight bins between 0.1 and 10 K | `src/fig_loop_dos_n123.py` (redraws from the table). The program that counted the table from the lists and drew the paper's file: `src/loop_dos_n123_from_lists.py` | `data/loop_dos_n123_20261206-002626.csv` | `python3 src/fig_loop_dos_n123.py` | not measured |
| Not printed: counts and densities behind the four curves, 0.1 K <= E < 10 K | Fig. 12 | classical one-hole moves: 3093, 0.708. Two-level systems of one, two, three holes: 432, 979, 231, which is 0.0989, 0.224, 0.0529 | `src/loop_dos_n123_from_lists.py` | sums of the column `count` of the same table | see "How to run" | not recorded |
| a system is counted when each of its holes "moves by more than one half of a charge" | caption of Fig. 12 | line `if min(mk) > 0.5 and 0.1 <= ep < min(10.0, 2 * TW / K)`, with `mk` the moved charges of the n holes | `src/loop_dos_n123_from_lists.py` | same table | as above | as above |
| The states are quenched further, "until no move of two or three holes lowers the energy" | caption of Fig. 12 | three rounds of a further quench (folder `16_SecIVB-D_multihole_census`). For each realization the lists of its last round are used: round 3 for 55 realizations, round 2 for 70, round 1 for 3. After these rounds 14 two-hole and 6 three-hole moves of negative energy are still listed in the 128 realizations | `src/loop_dos_n123_from_lists.py` | `../16_SecIVB-D_multihole_census/data/loops/LB2_pass0_to_pass3_20261126-103218.json`, keys `last_pass_histogram`, `counts.after.n2_neg_listed`, `counts.after.n3_neg_listed` | none | none |
| "The three-hole curve is a lower bound" | caption of Fig. 12 | the search for groups of three holes is restricted (one hole and two holes within 4 lattice constants, limits in the README of folder 16) | none | none | none | none |
| Definition of a two-level system in the text: hops t_w to the nearest neighbors and "-0.17 t_w, 0.10 t_w to the second and third ones", charge moved "by more than one half" | unnumbered, p. 9 (Sec. IV D) | definition B. Between 0.1 and 10 K at a hop of 1 meV: 806 pairs, 0.185 (pseudopotential) and 2117 pairs, 0.485 (Thomas-Fermi). Classical one-hole moves of the same states: 3299, 0.755 and 16632, 3.81. These are the states before the further quench | `src/fig_loop_dos_classical_quantum.py` (plots the stored histograms. The plot is not a figure of the paper) | `data/dos_LD2a_quantum_LB2_20261126-071619.json` (key `"1"` of each set), `data/dos_LD1_classical_LB2_20261126-071619.json` | `python3 src/fig_loop_dos_classical_quantum.py` | 0.4 s (measured 2026-12-05, before the header of the script was changed) |
| "It is several times smaller than that of the classical moves" | unnumbered, p. 9 | definition A, Fig. 12: 0.0989 against 0.708, a factor 7.2. Definition B: 0.185 against 0.755, a factor 4.1 (pseudopotential), 0.485 against 3.81, a factor 7.9 (Thomas-Fermi) | as in the rows above | as in the rows above | as above | as above |
| "Below 1 K the events are too few to show a trend" | unnumbered, p. 9 | counts in the four bins between 0.1 and 1 K of Fig. 12: one hole 0, 2, 1, 8. Two holes 1, 5, 3, 11. Three holes 1, 3, 3, 7 | `src/loop_dos_n123_from_lists.py` | `data/loop_dos_n123_20261206-002626.csv` | as above | as above |
| "we observe no decrease in their density of states" (two- and three-hole systems) | unnumbered, p. 10 | two holes 0.224 and three holes 0.0529 against one hole 0.0989 (Fig. 12, definition A) | as above | as above | as above | as above |
| "find the same for a variety of models of Coulomb forces" (loop model, Thomas-Fermi) | unnumbered, p. 1 | densities of the loop glass with the Thomas-Fermi table: curves `LT2` of the two json files (definition B) and the census of folder 16 (definition A). Loop glass with the unscreened Coulomb law: no program in this release | `src/fig_loop_dos_classical_quantum.py` | the two json files | as above | as above |

Density from a count in the window: count / (128 x 40000 Cu sites x 9.9 K x 8.617333e-5 eV/K) = count / 4367.95.

## Model

Classical energy, Eq. (15). All symbols and the definition of a wall are given in the README of folder `10_Fig11_SecIVC_loop_glass_annealing`:

E_loop = (e^2/kappa) [ (1/2) sum_{i != j} h_i h_j phi_ij - sum_{i,l} h_i phi_il ] + sum_w (lambda / (2 P_w)) (N_w - nu_0 P_w)^2

The states are those of the sets LB2 (pseudopotential, Eq. (13)) and LT2 (Thomas-Fermi, Eq. (12)) of folder 10 after the second quench: 128 realizations each, 200 x 200 sites, 3000 localized holes.

Configurations of one hole. One localized hole at site A hops inside its window, the 81 sites within distance 5 of A. All other holes and all spins outside the window stay fixed. A hop to a nearest neighbour moves the spin of the target site onto the vacated site, where it has the other Neel label. A hop to a diagonal neighbour or to a second neighbour along an axis moves the spin onto the vacated site with the same label. The search enters configurations lowest barrier first. Barrier = the largest energy above the starting state on a chain of hops, minimized over the chains. It keeps no configuration more than 0.25 eV above the starting state, none with a hole off a wall, and at most 20000. The energy of every kept configuration is E_loop of the whole lattice, exactly.

Classical one-hole move from A to B: the kept configuration of lowest energy with the hole on B. Its energy epsilon is counted from the starting state. One move per hole and site B. Only epsilon above 1e-10 eV is counted.

Definition A (Fig. 12): two-level system of n = 1, 2, 3 holes, sites of the classical moves, spins fixed. The arrangements a of a group of n holes are the sets of n sites found by the classical search, each with its lowest classical energy E_a counted from the quenched state. One hole of the group hops with amplitude t_w to a nearest-neighbour site that no hole of the group holds:

H_n(t_w) = sum_a E_a |a><a| - t_w sum_{<a,a'>} ( |a><a'| + |a'><a| )

<a,a'> are two arrangements that differ by one such step. The spins are those of the classical configurations and are no degrees of freedom of H_n. The splitting is E = E_1 - E_0 of the two lowest levels. The two lowest states are rotated by the angle for which the hole densities of the two rotated states differ most. With rho_a^q(x), rho_b^q(x) the densities of hole q on site x in the two rotated states, the moved charge of hole q is m_q = (1/2) sum_x | rho_a^q(x) - rho_b^q(x) |. A two-level system of n holes is a group in which every hole has m_q > 0.5. The states are those after the rounds of the further quench against moves of two and three holes. The search limits, the rule that selects the moves of two and three holes and the rounds are described in the README of folder 16, loop part.

Fig. 12 counts every listed group that fulfils this rule. The census table of folder 16 also gives rows in which the groups with a listed move of negative energy are left out: 432, 969 and 230 systems in place of 432, 979 and 231.

Definition B (text of Sec. IV D): two-level system of one hole that hops with its spins.

H(t) = sum_c E_c |c><c| + sum_{c, c'} A_{cc'} |c><c'|

c runs over the kept configurations of the hole (positions of the hole and of the spins of its window). E_c is the classical energy of c. A_{cc'} is nonzero when c' follows from c by one hop: -t for a hop to a nearest neighbour, +0.17 t to a diagonal neighbour, -0.10 t to a second neighbour along an axis, each times the fermion sign of the hop in the raster order of the window sites. t is the hop, called t_w in the paper. The three lowest levels E_0, E_1, E_2 are found for t = 0.3, 1, 3, 10, 30, 61 meV. The splitting of a two-level system is E = E_1 - E_0. For two configurations joined by a nearest-neighbour hop, E = sqrt(epsilon^2 + d_0^2) with d_0 = 2t.

Charge moved between the two states, definition B. Let P00(k), P11(k) be the weights of the two lowest states on the configurations with the hole on window site k, and P01(k) the sum over these configurations of the product of the two state vectors. The two lowest states are rotated by the angle theta that separates the mean positions of the hole most. The site weights of the two rotated states are p_L(k) = cos^2(theta) P00 + sin^2(theta) P11 + 2 sin(theta) cos(theta) P01 and p_R(k) = sin^2(theta) P00 + cos^2(theta) P11 - 2 sin(theta) cos(theta) P01. The moved charge is q = (1/2) sum_k |p_L(k) - p_R(k)|. A pair is counted when q > 0.5.

The one-hole numbers of the two definitions are results of two models and are not to be added. For one hole at t_w = 1 meV on the pseudopotential states, definition A gives 0.116 before the further quench and 0.0989 after it, and definition B gives 0.185 before it.

## Method

Fig. 12 (`loop_dos_n123_from_lists.py`). For each realization the lists of its last round are read. Classical one-hole moves: energy in column 6 of the files `.mm.m1`. Two-level systems of n holes: files `.mm.q<n>`, with the hop in column n + 1, the splitting E in column n + 4 (both in eV) and the moved charges of the n holes in the last n columns. Rows with a hop of 1 meV are kept. Bins: 4 per decade from 0.1 K to 10 K. Density of a bin = count / (width of the bin in eV x 128 x 40000). Error bar = standard deviation of the 128 per-realization counts of the bin times sqrt(128), divided by the same denominator. Bins without entries are not drawn.

Definition B (the two json files). Logarithmic bins of 4 per decade from 1e-3 K to 300 K. Density = (number of energies in the bin) / (width of the bin in eV x 128 x 40000). The error is the standard error of the 128 per-realization values. `fig_loop_dos_classical_quantum.py` draws the bins between 0.07 and 12 K with at least 10 entries. The lists behind these histograms are limited by the search: it was cut by the limit of 20000 configurations for 93.8 percent of the holes of LB2 and for more than 99.9 percent of the holes of LT2. A list is complete only below the barrier at which the search of its hole stopped.

## Words used in the files

`LB2`: the set with the pseudopotential. `LT2`: the set with Thomas-Fermi. "Switch" in labels and in the text entries of the json files is the pseudopotential of Eq. (13). `LD1`, `LD2a`: names of the two histogram files (classical density, quantum density). "Of record" in the text entries of `data/dos_LD2a_quantum_LB2_20261126-071619.json` marks the class "moved charge above 0.5". The arrays `main_site_differs` of that file hold another class (the site of largest weight of the hole differs between the two states), which is not drawn. In `data/loop_dos_n123_20261206-002626.csv` the class `cl` is the classical one-hole moves and the classes 1, 2, 3 are the two-level systems of one, two, three holes.

## Files

| File | Content |
|---|---|
| `src/fig_loop_dos_n123.py` | draws Fig. 12 from the table in `data/` |
| `src/loop_dos_n123_from_lists.py` | counts the table from the lists of the census of the loop glass and draws the figure. It wrote the table and the figure file of the paper. It reads the lists of `data/census_lists/` after unpacking |
| `data/census_lists/census_lists_LB2_s<first>-s<last>.tar.gz` (four archives, 68 MB, 198 MB unpacked) | the lists of the last census pass of each of the 128 realizations of LB2: members `LB2q<k>/s<seed>.p<strip>.mm.<type>`, with k the last pass of the realization (3 for 55 realizations, 2 for 70, 1 for 3), strip 0 to 15 and type `m1` (classical one-hole moves), `q1`, `q2`, `q3` (two-level systems of one, two, three holes). Plain text, one line per move or system. The columns that the program reads are given under "Method" |
| `data/census_lists/MEMBERS.tsv` | every member of the four archives with its archive and its size in bytes |
| `data/states_LB2_after_rounds/s0001.dq.state` to `s0128.dq.state` (128 files, 12.4 MB) | the states of the 128 realizations after the rounds of the further quench, on which these lists were made. Format: README of folder 10. No script of this folder reads them |
| `src/fig_loop_dos_classical_quantum.py` | plots the histograms of definition B for both potentials (not a figure of the paper) |
| `data/loop_dos_n123_20261206-002626.csv` (2.5 kB) | data of Fig. 12, text table with a header line: `class`, `lower_K`, `upper_K` (edges of the bin in K), `count`, `per_eV_per_Cu` (density), `se_per_eV_per_Cu` (error). 32 rows: 4 classes times 8 bins |
| `data/dos_LD1_classical_LB2_20261126-071619.json` (4 kB) | classical one-hole moves of the states before the further quench: `edges_K`, `centres_K`, and under `curves` for `LB2` and `LT2` the arrays `density`, `err_over_samples`, `count` |
| `data/dos_LD2a_quantum_LB2_20261126-071619.json` (35 kB) | two-level systems of definition B: the same arrays for each set and each hop (keys `"0.3"`, `"1"`, `"3"`, `"10"`, `"30"`, `"61"`, in meV), for the class drawn and for `main_site_differs` |
| `figures/fig_loop_dos_n123_20261206-002626.pdf`, `.png` | Fig. 12 as in the paper |

## How to run

| Step | Command | Reads | Writes | Runtime |
|---|---|---|---|---|
| 1 | `python3 src/fig_loop_dos_n123.py` | `data/loop_dos_n123_20261206-002626.csv` | `output/fig_loop_dos_n123.pdf`, `.png` | not measured (one small plot) |
| 2 | `python3 src/fig_loop_dos_classical_quantum.py` | the two json files of `data/` | `output/fig_loop_dos_classical_quantum.pdf`, `.png` | 0.4 s (measured 2026-12-05) |
| 3 | `mkdir -p output/lists`, then `tar -xzf` of each of the four archives of `data/census_lists/` with `-C output/lists`, then `cd output` and `python3 ../src/loop_dos_n123_from_lists.py <stamp> lists` | the unpacked lists (`output/lists/LB2q1`, `LB2q2`, `LB2q3`) | in the current folder (`output/`): `loop_dos_n123_<stamp>.csv`, `fig_loop_dos_n123_<stamp>.pdf`, `.png`. Prints the number of realizations taken from each pass folder and the counts | not recorded |

`<stamp>` is any text. It becomes part of the output file names. The program looks for the lists of a realization in the pass folders `LB2q3`, `LB2q2`, `LB2q1`, `LB2` in this order and takes the first that holds them. The archives hold the last pass of each realization only, so the folder `LB2` is not needed.

## Requirements

Python 3 with numpy and matplotlib. The figure file of the paper was written with Matplotlib 3.10.5.

## Re-run record

- `src/loop_dos_n123_from_lists.py` wrote the table and the figure file of the paper on 2026-12-06. After that its header comment and the line that sets the folder of the lists were changed: the folder is now the second command-line argument. It has not been run after this change.
- `src/fig_loop_dos_n123.py` was written for this release. Its drawing lines are those of `loop_dos_n123_from_lists.py`. It has not been run.
- `src/fig_loop_dos_classical_quantum.py` was run on 2026-12-05 in a copy of its folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5 and wrote its plot (0.4 s). After that its header comment was changed. It has not been run after this change.
- A count of the lists of `data/census_lists/` with the rule of `loop_dos_n123_from_lists.py` (hop 1 meV, every hole above 0.5 of a charge, 0.1 K <= E < 10 K) gives 3093 classical one-hole moves and 432, 979, 231 two-level systems of one, two, three holes, and all 32 bin counts of `data/loop_dos_n123_20261206-002626.csv`. This count was made on 2026-12-06 with text tools on the archives. The program itself was not run on the unpacked lists.
- The sums of the column `count` of the table (3093, 432, 979, 231) equal the counts of the census table of folder 16 for the same states (`counts.after.n1`, `qrec1_1`, `qrec2_1`, `qrec3_1` of `LB2_pass0_to_pass3_20261126-103218.json`).

## Not included

- The programs that generate the loop-glass states and the lists of moves and of two-level systems. They follow in a later release.
- The lists of the census that Fig. 12 does not use: the earlier passes of each realization, the other list types, and the lists of the Thomas-Fermi set.
- The lists and the collected files behind the two json files (2.4 GB for the set LB2, collected files of 370 MB and 827 MB).
