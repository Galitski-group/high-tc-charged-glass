# 16. Census of moves and two-level systems of one, two and three holes in the two glasses (Secs. IV B to IV D, curves of Fig. 12)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`eq:Ecl` is Eq. (10), `eq:phiscr` is Eq. (12), `eq:phipp` is Eq. (13), `eq:Hw` is Eq. (14), `eq:Eloop` is Eq. (15), `fig:dosstraight` is Fig. 9, `fig:loopdos` is Fig. 12). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/`. k_B = 1, 1 K = 8.617333e-5 eV. All densities are per eV per Cu site.

A move of n holes is a change of the classical configuration in which n localized holes change site. A two-level system of n holes is the lowest pair of levels of n holes that hop with amplitude t_w in the frozen potential of all other holes. The exact definitions differ between the two glasses and are given in Parts A and B.

| Part | Content | Source code | Data |
|---|---|---|---|
| A | stripe glass of Eq. (10), 1024 realizations for each potential | `src/stripes/` (Python with numba. Imports `sw_core.py` of folder `06_Fig7_SecIVA_stripe_glass_annealing`) | `data/stripes/` |
| B | loop glass of Eq. (15), 128 realizations for each potential | not in this release | `data/loops/` |
| C | two plots drawn from the stripe census (not figures of the paper) | `src/plots/` | `data/plots/` |

For the loop glass (Part B) this folder holds the tables of the census and the model and the method in equations. The programs that generate the loop-glass states and lists follow in a later release.

## Reproduces

P = `data/stripes/multi_pool_1024_WB1_WT1_20261126-031919.json`. LB2.json = `data/loops/LB2_pass0_to_pass3_20261126-103218.json`. LT2.json = `data/loops/LT2_pass0_20261126-071031.json`. Counts are in brackets. The window is 0.1 K <= E < 10 K unless stated. "Measured" runtimes are wall times of the run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the logs and the numbers files of the original runs.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| two- and three-hole TLSs "are at least as numerous as the one-hole ones" (stripe glass) | unnumbered, p. 8 | two-level systems of one, two, three holes at t_w = 1 meV. Pseudopotential: 0.0365 +- 0.0010 (1277), 0.1519 +- 0.0021 (5308), 0.0800 +- 0.0015 (2794). Thomas-Fermi: 0.3219 +- 0.0030 (11249), 0.4722 +- 0.0037 (16501), 0.4523 +- 0.0036 (15805). The other values of t_w are in the table of Part A | `src/stripes/multi_quench.py`, `multi_moves.py`, `multi_merge.py`, `multi_pool.py` | P, keys `WB1.quantum.tw_1_meV` and `WT1.quantum.tw_1_meV`, entries `one`, `two`, `three` | pooling of the 16 stored block files: Part A, step 4. Whole chain: Part A, steps 1 to 4 | pooling 0.05 s (measured). Census per realization on one core: 42 s (classical) and 247 s (two-level systems), pseudopotential (recorded) |
| The same statement, classical moves of one, two, three holes | unnumbered, p. 8 | pseudopotential: 1.2252 +- 0.0059 (42813), 0.2727 +- 0.0028 (9529), 0.1226 +- 0.0019 (4283). Thomas-Fermi: 5.5937 +- 0.0127 (195463), 0.5262 +- 0.0039 (18389), 0.0728 +- 0.0014 (2545) | the same | P, keys `WB1.classical` and `WT1.classical`, entries `n1_pass_rule`, `n2_pass_rule_local`, `n3_pass_rule_local` | the same | the same |
| "the 200 x 200 system" | unnumbered, p. 8 | 1024 realizations of 200 x 200 Cu sites for each potential, 40,960,000 Cu sites | the same | P, keys `WB1.samples`, `WB1.ncu`, `WT1.samples`, `WT1.ncu` | the same | the same |
| The four curves of Fig. 12 (loop glass, pseudopotential) | Fig. 12 (p. 9) | after the rounds of the further quench: classical one-hole moves 0.708 +- 0.012 (3093). Two-level systems of one, two, three holes at t_w = 1 meV, all groups: 0.0989 (432), 0.2241 (979), 0.0529 (231). With the groups left out that have a listed move of negative energy: 0.0989 (432), 0.2218 (969), 0.0527 (230). The figure itself is drawn in folder `11_Fig12_SecIVC-D_loop_glass_densities` | not in this release | LB2.json, keys `counts.after.n1`, `counts.after.qrec<n>_1`, `counts.after.qrecpos<n>_1`, n = 1, 2, 3 | none | pass of the census on 16 nodes of 128 cores: 1678 s (recorded) |
| The states are quenched further, "until no move of two or three holes lowers the energy" | caption of Fig. 12 | three rounds. Round 1: 8496 negative moves listed, 4999 applied. Round 2: 762 listed, 533 applied. Round 3: 114 listed, 85 applied. Last pass of the 128 realizations: pass 3 for 55, pass 2 for 70, pass 1 for 3. After the three rounds 14 two-hole and 6 three-hole moves of negative energy are still listed | not in this release | LB2.json, keys `last_pass_histogram`, `counts.after.n2_neg_listed`, `counts.after.n3_neg_listed` | none | none |
| "The three-hole curve is a lower bound" | caption of Fig. 12 | the search for groups of three holes is restricted, see "Limits" of Parts A and B | none | LB2.json, key `cuts` | none | none |
| "we observe no decrease in their density of states" (two- and three-hole systems, loop glass) | unnumbered, p. 10 | at t_w = 1 meV: 0.2241 (two holes) and 0.0529 (three holes) against 0.0989 (one hole). At the six values of t_w: table of Part B | not in this release | LB2.json | none | none |
| Loop glass with Thomas-Fermi (statement "find the same for a variety of models of Coulomb forces") | unnumbered, p. 1 | no rounds. Classical moves of one, two, three holes: 3.808 +- 0.033 (16632), 1.002 +- 0.017 (4377), 0.198 +- 0.008 (863). Two-level systems at t_w = 1 meV: 0.694, 0.537, 0.093 | not in this release | LT2.json, keys `counts.before.n1`, `n2_local_pos`, `n3_local_pos`, `qrecpos<n>_1` | none | pass on 16 nodes of 128 cores: 2186 s (recorded) |

## Limits of the census

1. The three-hole numbers are lower bounds (the search for triples is restricted).
2. The two-level systems of different n overlap where they share holes. Their sum is an upper bound of the number of independent systems.
3. The states are not the states of Fig. 9 and of Fig. 11. They were quenched further against moves of several holes: one further quench for the stripe glass, three rounds for the loop glass with the pseudopotential, none for the loop glass with Thomas-Fermi. The one-hole densities change by this (stripe glass, pseudopotential: 1.2775 in the states of Fig. 9, 1.2252 here. Loop glass, pseudopotential: 0.755 before the rounds, 0.708 after).
4. The Thomas-Fermi stripe sets of the census (WT1, WT1x) were cooled from 0.05 eV in 20000 sweeps. The Thomas-Fermi sets of Fig. 9(b) (WT2, WT2x) were cooled from 0.33 eV in 26073 sweeps. Before the further quench the one-hole densities of the two agree: 5.622 +- 0.013 and 5.627 +- 0.013 (`data/dos_numbers_20261126-143119.json` of folder 08, `sets.c0.classical_0.1_to_10K` and `sets.ref.classical_0.1_to_10K`).
5. The two-level systems of the two glasses are defined differently. Stripe glass: n consecutive holes of one wall on all sites between their two fixed neighbours, hops along the wall. Loop glass: the holes on the sites of their classical moves, nearest-neighbour hops, spins fixed.
6. Each move and each two-level system is computed with all other holes frozen. Interactions between the systems are not included. The census gives densities of moves and of two-level systems. It gives no transport coefficient.

---

## Part A. Stripe glass

Set names. WB1q3 and WB1xq3: stripe glass with the pseudopotential of Eq. (13), r_c = 3.65 a, seeds 1 to 128 and 129 to 1024. WT1q3 and WT1xq3: the same with the Thomas-Fermi potential of Eq. (12). The suffix q3 marks states that were quenched further against moves of one, two and three holes. In the pooled files the two pools of 1024 realizations are called `WB1` and `WT1`. There "switch" is the pseudopotential and "wall term" is the last term of Eq. (10).

### Numbers of the stripe census

In P the error is sqrt(count) in the units of the density.

| Item | Value | File and key |
|---|---|---|
| Sum of the two-level systems of one, two, three holes at t_w = 1 meV | 0.2684 +- 0.0028 (pseudopotential), 1.2464 +- 0.0060 (Thomas-Fermi) | P, `quantum.tw_1_meV.sum`, `sum_error` |
| Moves of two and of three holes that pass the rule only through the wall term (not counted) | 36 and 53 (pseudopotential), 8022 and 778 (Thomas-Fermi) | P, count of `n2_pass_rule` minus count of `n2_pass_rule_local`, the same for n3 |
| Moves of two or three holes of negative energy left in the states | 0 and 0 | P, `WB1.checks.negative_left`, `WT1.checks.negative_left` |
| Groups of three holes left out of the two-level count (more than 1500 arrangements) | 28440 of 4300800 (0.66 percent), 80859 of 4300800 (1.88 percent) | P, `skipped_three_hole_groups` |
| Sum at t_w = 1 meV with every system that contains a smaller listed system left out | 0.2669 against 0.2684 (pseudopotential), 1.1697 against 1.2464 (Thomas-Fermi) | `data/stripes/multi_overlap_1024_WB1_WT1_20261126-032552.json`, `tw_1_meV.sum_without_contained` and `sum` |

Two-level systems for the six values of the hop t_w (P, `quantum.tw_<value>_meV`, keys `one`, `two`, `three`, `sum`). Window 0.1 K <= E < min(10 K, 2 t_w), which ends at 6.96 K for 0.3 meV and at 10 K for the other values.

| Potential | Holes | 0.3 meV | 1 meV | 3 meV | 10 meV | 30 meV | 61 meV |
|---|---|---|---|---|---|---|---|
| pseudopotential | one | 0.0631 | 0.0365 | 0.0125 | 0.0053 | 0.0022 | 0.0009 |
| pseudopotential | two | 0.2077 | 0.1519 | 0.0253 | 0.0117 | 0.0055 | 0.0012 |
| pseudopotential | three | 0.0800 | 0.0800 | 0.0491 | 0.0185 | 0.0080 | 0.0016 |
| pseudopotential | sum | 0.3507 | 0.2684 | 0.0869 | 0.0355 | 0.0158 | 0.0037 |
| Thomas-Fermi | one | 0.4470 | 0.3219 | 0.2387 | 0.3014 | 0.0328 | 0.0021 |
| Thomas-Fermi | two | 0.9249 | 0.4722 | 0.4496 | 0.2510 | 0.0351 | 0.0018 |
| Thomas-Fermi | three | 0.4662 | 0.4523 | 0.4160 | 0.2660 | 0.0019 | 0.0000 |
| Thomas-Fermi | sum | 1.8380 | 1.2464 | 1.1042 | 0.8184 | 0.0698 | 0.0039 |

The one-hole value 0.0397 at t_w = 1 meV in the data of folder 08 (1389 systems) belongs to the states before the further quench. On the states of this census the same row is 0.0365.

### Model

Energy of a configuration of wall holes, Eq. (10):

E_cl = (e^2/kappa) [ (1/2) sum_{i != j} h_i h_j phi_ij - sum_{i,l} h_i phi_il ] + sum_w (lambda/2L) (N_w - nu_0 L)^2

h_i = 0 or 1 is the number of holes on wall site i. l runs over the Sr ions. N_w is the number of holes on wall w. L = 200 is the number of sites of a wall. nu_0 = 0.42 and lambda = 0.37 eV. phi_ij and phi_il are the Coulomb potentials between two wall sites and between a wall site and a Sr ion, kappa = 30. The programs read U_ij = (e^2/kappa) phi_ij and U^s_il = (e^2/kappa) phi_il in eV from a table file of folder `07_Fig8_SecIVA_coulomb_pseudopotential`. Geometry, table format and state files are described in `src/FORMAT.md` of folder 06. A wall site is (w, y): wall w = 0 .. 49 is the column x = 4 w, y = 0 .. 199 runs along the wall, both periodic. Lengths are in units of the Cu spacing a.

Allowed move of one hole: one of the 20 moves of the annealing (p. 7 of the paper), that is a hop by 1, 2 or 3 sites along its wall in either direction (6 moves) or a hop to either neighbouring wall with a shift of -3 to 3 sites (14 moves), onto an empty site.

Potential on the wall sites: V_i = -sum_l U^s_il + sum_{j != i} h_j U_ij.

### States: the further quench

A is the state of one realization after the annealing and the quench of folder 06. That quench tests moves of one hole only. A can therefore still have moves of two or three holes that lower the energy. The census is made on the state A', which `multi_quench.py` makes from A:

1. It lists every move of one, two or three holes that lowers the energy by more than 1e-12 eV. Groups of two holes are all pairs at minimum-image distance up to R_2 = 99 a (half the lattice). Groups of three holes are one hole and two holes within R_3 = 12 a of it. Every hole of the group makes one allowed move, onto sites that are empty and different. Only moves that lie below each of their partial moves are listed. The most negative move of a state is always of that kind.
2. It applies the most negative move of the list. It computes the energy of every listed move again on the new state and applies the most negative one again, until no move of the list lowers the energy.
3. It makes a new list. It stops when a new list is empty.

In A' no move of one, two or three holes within these ranges lowers the energy. For seeds 1 to 128 the records of the run give, per realization, 35.8 applied moves (14 to 54), 73.9 of the 4200 holes on a new site and an energy lowered by 157 meV for the pseudopotential, and 8.2 applied moves (2 to 18), 15.3 holes and 3.6 meV for Thomas-Fermi.

### Classical move of n holes (`multi_moves.py`)

A move of n holes is a configuration B that differs from A' in the sites of exactly n holes. n sites are emptied (sources i_1 .. i_n) and n sites are filled (targets j_1 .. j_n, all empty in A' and all different). Each of the n holes has made one allowed move. All other holes and the Sr ions stay. Its energy is

eps_n = E_cl(B) - E_cl(A') = sum_k [ V(j_k) - V(i_k) - U(i_k, j_k) ] + sum_{k<l} [ U(j_k, j_l) + U(i_k, i_l) - U(j_k, i_l) - U(i_k, j_l) ] + change of the last term of E_cl.

Holes are identical, so B is the set of occupied sites. A B that can be reached by several assignments of the holes to the targets is counted once.

Rule. B is counted only when eps_n is lower than the energy of every configuration that makes some, and not all, of its n displacements, for every assignment in which each hole makes an allowed move. A move that fails the rule is a sum of smaller moves of lower energy. For n = 1 the rule is empty.

Counted class ("local" in the files). The last term of E_cl couples any two holes that change the number of holes of the same walls, at any distance along the wall. Two holes exchanged between neighbouring walls gain 2 lambda/L = 3.7 meV against the sum of their one-hole moves. The number of moves that pass the rule only through this coupling grows with the search range. A move of two or three holes is counted when it passes the rule and, in at least one assignment, passes it again with this mutual part, (lambda/2L) [ sum_w (dN_w)^2 - sum over the moved holes of the same sum for that hole alone ], left out of its own energy and of the energies of its two-hole partial moves. dN_w is the change of N_w. The moves that pass the rule only with the mutual part are listed apart and are not counted.

Groups searched. n = 2: every two holes at minimum-image distance up to R_2 = 99 a. n = 3: one hole and two holes within R_3 = 12 a of it, each group once. The rule is tested for |eps_n| < 1000 K.

Density of moves of n holes: n_n = N_n / (N_s L^2 dE). N_n is the number of counted moves with 0.1 K <= |eps_n| < 10 K. N_s = 1024 is the number of realizations, L^2 = 40000, dE = 9.9 K = 8.531e-4 eV. In A' every counted move has eps_n > 0. Example: 42813 / (40,960,000 x 9.9 K x 8.617333e-5 eV/K) = 1.2252.

### Two-level system of n holes (`multi_moves.py`)

A group is n holes that follow each other on one wall. Every hole of a wall starts one group for each n = 1, 2, 3. The two holes that bound the group on its wall are fixed. The group moves on the M sites strictly between them:

H_n = sum_C eps(C) |C><C| - t_w sum_{<C,C'>} ( |C><C'| + |C'><C| )

C = (s_1 < ... < s_n) lists the sites of the n holes on the segment. eps(C) = sum_k u(s_k) + sum_{k<l} U(s_l - s_k) minus the same expression for the configuration of A'. u(s) = V(s) - sum_{k in group} U(s, i_k) is the potential of all other holes and of the Sr ions, which are frozen. <C,C'> are two configurations that differ by one hole moved by one site along the wall. t_w is the hop amplitude along the wall, with the values 0.3, 1, 3, 10, 30, 61 meV. For n = 1 this is H_w of Eq. (14). The matrix has C(M, n) rows and is diagonalized exactly. E_0 and E_1 are its two lowest levels and E = E_1 - E_0 is the splitting.

Criterion "every hole moves". Let |a> = cos(theta) |0> + sin(theta) |1> and |b> = -sin(theta) |0> + cos(theta) |1> be the two combinations of the two lowest states that maximize sum_k ( <s_k>_a - <s_k>_b )^2. Holes of one wall keep their order, so hole k has its own density rho^k(s). The moved charge of hole k is m_k = (1/2) sum_s | rho^k_a(s) - rho^k_b(s) |. A two-level system of n holes is the lowest pair of a group of n holes with m_k > 0.5 for each of its n holes. For n = 1 every lowest pair is counted.

Density of two-level systems: count of systems with 0.1 K <= E < min(10 K, 2 t_w), divided by N_s L^2 and by the width of the window in eV. For two neighbouring free sites the splitting is at least 2 t_w, which is why the window stops there.

### Limits of Part A

1. The three-hole rows are lower bounds. Classical: a group is one hole and two holes within 12 a of it, and each hole makes one allowed move. Two-level systems: groups with more than 1500 configurations are left out (0.66 percent of the three-hole groups for the pseudopotential, 1.88 percent for Thomas-Fermi).
2. The two-level systems are restricted to holes that follow each other on one wall, to hops along that wall, and to the segment between the two fixed neighbours. Hops to a neighbouring wall and groups on different walls, which the classical moves include, are absent.
3. The rows of one, two and three holes overlap where systems share holes, because a group of n holes is solved with its two neighbours fixed and every hole starts a group. Leaving out every system that contains a smaller listed system lowers the sum by at most 0.6 percent for the pseudopotential and by 3.8 to 6.2 percent for Thomas-Fermi at t_w up to 10 meV.
4. The two neighbours of every group are kept fixed for all six values of t_w, up to 61 meV.

### Words used in the files

"Draft" in comments and output strings means the paper. "Switch" is the pseudopotential of Eq. (13). "Parabola term" and "wall term" are the last term of Eq. (10). "Local" is the counted class of moves of two and three holes, and "wall-joined" the moves that pass the rule only through the mutual part of that term. "Pass the rule" refers to the rule above. "Every hole moves" (key `all_move`) is the criterion m_k > 0.5. "Class n" or "total rule" (keys `class_n`, `two_total_rule`) is another criterion, total moved charge above n - 0.7, which is stored beside it and is not used for the numbers quoted here. "Block shifts" are systems with every m_k > 0.5 and total moved charge below n - 0.7. "Number of record" marks the quantity that is quoted. A "block" is 128 realizations with consecutive seeds.

### Files of Part A

| File | Content |
|---|---|
| `src/stripes/multi_quench.py` | further quench of the states of one set against moves of one, two and three holes |
| `src/stripes/multi_devstate.py` | random start and one-hole quench without cooling. `multi_quench.py` imports its function `quench` for a small state on which the routines are compiled |
| `src/stripes/multi_moves.py` | classical moves and two-level systems of n = 1, 2, 3 holes of every realization of a set |
| `src/stripes/multi_merge.py` | sums over the realizations of a set or of a block: summary file, list file, numbers file |
| `src/stripes/multi_pool.py` | sums over the blocks of each potential: the pooled files of 1024 realizations |
| `src/stripes/multi_overlap.py` | for one set or block: systems of two and three holes that contain a smaller listed system |
| `src/stripes/multi_table.py` | tables of single sets from their numbers files, with the counts against the search range |
| `src/stripes/multi_report.py` | comparison of sets before and after the further quench. It expects the folders `<SET>/multi3` and `<SET>q3/multi3` under one folder |
| `src/stripes/multi_test.py` | tests of `multi_moves.py`: cases done by hand and a recount by brute force on 16 x 16 sites |
| `src/stripes/multi_quench.sh`, `multi_set.sh`, `multi_merge.sh` | Slurm job scripts (Slurm: the batch system of the cluster) for the quench, for the census with the merge, and for a merge alone |
| `data/stripes/multi_numbers_<set>q3[_b<first seed>]_<stamp>.json` (16 files, 44 kB to 45 kB) | numbers file of each block of 128 realizations: densities, counts, cuts, checks, counts against the search range |
| `data/stripes/multi_pool_1024_WB1_WT1_20261126-031919.json`, `.md` | output of `multi_pool.py` on the 16 files: the pooled numbers, as json and as a text table |
| `data/stripes/multi_overlap_1024_WB1_WT1_20261126-032552.json` | counts of systems that contain a smaller listed system, summed over the 16 blocks |
| `data/stripes/results/<set>/multi3/multi_summary_<set>[_b<first seed>]_<stamp>.npz` (16 files, 880 kB) | block summaries written by `multi_merge.py`, one per block of 128 realizations, in the folder layout of the run: counts and histograms of the classical moves (arrays `c_*`) and of the two-level systems (`q_*`) of one, two, three holes, summed over the block and per realization. The string array `meta` describes every array. Read by `src/plots/plot_multihole.py --recount` |

The programs import `sw_core.py` from `../06_Fig7_SecIVA_stripe_glass_annealing/src`. Each program that needs it sets the path in a `sys.path` line at its top, relative to its own location.

Keys of a numbers file. `classical.n<n>.<class>.<window>`: `pass_rule` (moves that pass the rule), `pass_rule_local` (counted class), `all_joint_moves` (every joint move, no rule), with the windows `0.1-10`, `0.01-10`, `1-30` in K. `quantum_record.n<n>.tw_<value>_meV`: `all_lowest_pairs` for n = 1 and `all_move` for n = 2, 3 in the window 0.1 K <= E < min(10 K, 2 t_w), and the same with `_full_window` for 0.1 to 10 K. `convergence.n<n>`: cumulative counts against the range of the group search. `cuts`, `checks`, `groups`, `seconds_per_sample`: cuts of the search, checks, numbers of groups, run time. In a numbers file the error is the standard deviation of the counts of the realizations times sqrt(N_s). In the pooled file it is sqrt(count).

### How to run Part A

After `mkdir -p output/stripes`. `<06>` = `../06_Fig7_SecIVA_stripe_glass_annealing/output`. `<07>` = `../07_Fig8_SecIVA_coulomb_pseudopotential/data`. `<stamp>` is the date and time that the programs put into their file names. Replace `<account>` and `<partition>` by the allocation and the partition of your cluster.

| Step | Command | Reads | Writes | Runtime, memory |
|---|---|---|---|---|
| 0 | `python3 src/stripes/multi_test.py <07>/tables_L200_switch.bin <07>/tables_L200_tf_D1.bin` | two table files | printed lines, the last one `RESULT quantum PASS  classical PASS` | 154 s on one core in the original run, with tables of 120 x 120 sites (recorded) |
| 1 | the states A: sets WB1 and WB1x as in the README of folder 06 (steps 1 and 2). Sets WT1 and WT1x: the same two steps with `<07>/tables_L200_tf_D1.bin`, `NSWEEPS=20000`, `T0=0.05`, `T1=1e-4` | table files | `<06>/WB1`, `WB1x`, `WT1`, `WT1x` | see folder 06 |
| 2 | `python3 src/stripes/multi_quench.py --set <06>/WB1 --out output/stripes/WB1q3 --R2 99 --R3 12 --lam 0.37 --nsamp 128 --seed0 1 --cores 128` | the states of the set | `output/stripes/WB1q3/s0001.npz` .. `s0128.npz`, `tables.bin`, `set.json`, markers | 220 s to 282 s for 128 realizations on 128 cores (pseudopotential), 154 s to 211 s (Thomas-Fermi) (recorded). Memory not recorded (the jobs had a whole node) |
| 2, as a job | `sbatch --account=<account> -p <partition> -t <minutes> --export=ALL,SET=WB1 src/stripes/multi_quench.sh`. For the seven further blocks `SET=WB1x,OUT=WB1xq3,SEED0=129` and so on in steps of 128 | the same | the same | the same |
| 3 | `python3 src/stripes/multi_moves.py --set output/stripes/WB1q3 --out output/stripes/WB1q3/multi3 --R2 99 --R3 12 --dmax 1500 --lam 0.37 --nsamp 128 --seed0 1 --cores 128`, then `python3 src/stripes/multi_merge.py --multi output/stripes/WB1q3/multi3 --name WB1q3` | the states A' | per realization `m<seed>.npz`. Then `multi_summary_WB1q3_<stamp>.npz`, `tls_multi_list_WB1q3_<stamp>.npz`, `multi_numbers_WB1q3_<stamp>.json` | per realization on one core 42 s (classical) and 247 s (two-level systems) for the pseudopotential, 43 s and 372 s for Thomas-Fermi (recorded in the numbers files, `seconds_per_sample`). Merge alone 15 s |
| 3, as jobs | two jobs per block: `sbatch --account=<account> -p <partition> -t <minutes> --export=ALL,SET=WB1q3,MULTI=multi3,QKS=2,QK=0 src/stripes/multi_set.sh` and the same with `QK=1`. For a further block add `SET=WB1xq3,SEED0=129,NSAMP=128,MNAME=WB1xq3_b129` | the same | the same | 164 s to 228 s for each job on 128 cores (pseudopotential), 235 s to 322 s (Thomas-Fermi) (recorded) |
| 4 | `python3 src/stripes/multi_pool.py --pools "WB1=$(ls data/stripes/multi_numbers_WB1*q3*.json \| tr '\n' ' ')" "WT1=$(ls data/stripes/multi_numbers_WT1*q3*.json \| tr '\n' ' ')" --labels "WB1=switch, with the wall term" "WT1=Thomas-Fermi, with the wall term" --out output/stripes/multi_pool_1024_WB1_WT1` (here on the 16 stored files. For a new run give the 16 new numbers files) | 16 numbers files | `output/stripes/multi_pool_1024_WB1_WT1_<stamp>.json`, `.md` | 0.05 s (measured) |
| 5 | `python3 src/stripes/multi_overlap.py --sets WB1q3=output/stripes/WB1q3/multi3 --out output/stripes/multi_overlap_WB1q3` | list file and numbers file of one set or block | `.md`, `.json` with the overlap counts | not recorded |

Steps 2 and 3 are repeated for the 16 blocks: WB1 and WT1 (seeds 1 to 128), and seven blocks each of WB1x and WT1x (first seeds 129, 257, 385, 513, 641, 769, 897). The command lines of steps 2 to 4 are reconstructed from the job scripts, the first lines of the logs and the file names stored in the pooled file. In the original run, the classical part of the first block of each potential (seeds 1 to 128) was taken over from an earlier pass of the same program on the same states (option `--cfrom`), and only the two-level part was computed anew.

---

## Part B. Loop glass

The programs of this part follow in a later release. This part gives the tables of the census, the model and the method.

### Numbers of the loop census

The numbers sit under `counts.before.<key>` (states before the rounds, defined below) and `counts.after.<key>` (after the rounds), with the entries `total` (number in the 128 realizations), `density_per_eV_per_Cu` and `density_err`. The errors are standard errors over the 128 realizations. Density = count / (128 x 40000 x 9.9 K x 8.617333e-5 eV/K) = count / 4367.95. For the two-level systems at t_w = 0.3 meV the window is 0.1 K <= E < 6.96 K.

| Item | Value | File and key |
|---|---|---|
| Classical moves of one, two, three holes, pseudopotential, after three rounds, 0.1 K <= eps < 10 K | 0.708 +- 0.012 (3093), 0.244 +- 0.007 (1064), 0.055 +- 0.004 (240, a lower bound). Ratio 1 : 0.34 : 0.078 | LB2.json, `counts.after.n1`, `n2_local_pos`, `n3_local_pos` |
| The same before the rounds | 0.755 +- 0.013 (3299), 0.216 +- 0.007 (944), 0.061 +- 0.004 (268) | LB2.json, `counts.before`, the same keys |
| Moves of two and three holes that pass the rule, without the condition "local", after three rounds | 0.251 +- 0.007 (1096), 0.057 +- 0.004 (248) | LB2.json, `counts.after.n2_rule_pos`, `n3_rule_pos` |
| Classical moves of one, two, three holes, Thomas-Fermi, no rounds | 3.808 +- 0.033 (16632), 1.002 +- 0.017 (4377), 0.198 +- 0.008 (863, a lower bound). Ratio 1 : 0.26 : 0.052 | LT2.json, `counts.before.n1`, `n2_local_pos`, `n3_local_pos` |
| Two-level systems, pseudopotential, after three rounds, groups with a listed move of negative energy left out, at t_w = 0.3, 1, 3, 10, 30, 61 meV | one hole 0.125, 0.099, 0.038, 0.021, 0.0062, 0.0037. Two holes 0.252, 0.222, 0.045, 0.022, 0.0050, 0. Three holes (lower bound) 0.055, 0.053, 0.035, 0.0064, 0.0011, 0.0002 | LB2.json, `counts.after.qrecpos<n>_<t_w in meV>`, n = 1, 2, 3 |
| Two-level systems, Thomas-Fermi, no rounds, the same hops | one hole 0.778, 0.694, 0.338, 0.279, 0.058, 0.020. Two holes 1.215, 0.537, 0.444, 0.488, 0.013, 0.0016. Three holes (lower bound) 0.155, 0.093, 0.035, 0.013, 0.0030, 0.0002 | LT2.json, `counts.before.qrecpos<n>_<t_w in meV>` |
| Moves of negative energy left after three rounds, pseudopotential | 14 moves of two holes and 6 of three holes in the 128 realizations. In the window 0.1 K <= -eps < 10 K: 9 and 3 | LB2.json, `counts.after.n2_neg_listed`, `n3_neg_listed`, `n2_rule_neg`, `n3_rule_neg` |

### Model

Classical energy, Eq. (15). All symbols and the definition of a wall are given in the README of folder `10_Fig11_SecIVC_loop_glass_annealing`:

E_loop = (e^2/kappa) [ (1/2) sum_{i != j} h_i h_j phi_ij - sum_{i,l} h_i phi_il ] + sum_w (lambda / (2 P_w)) (N_w - nu_0 P_w)^2

h_i = 1 on a site with a localized hole, 0 otherwise. Every other site holds an Ising spin. (e^2/kappa) phi is the energy of two holes and of a hole and a Sr ion, read from a table file. w runs over the walls, P_w is the number of sites of wall w, N_w the number of its holes. lambda = 0.37 eV, nu_0 = 0.42, kappa = 30. Lattice of 200 x 200 Cu sites with periodic boundaries, 6000 Sr ions, 3000 localized holes, each on a wall.

States before the census. The sets LB2 (pseudopotential, Eq. (13), table md5 47c76fe94c761c3051ce803f00e4422f) and LT2 (Thomas-Fermi, Eq. (12), table md5 eac7979dde24fd0e8f5625376684f7a1) of folder 10: 128 realizations each (seeds 1 to 128), cooled from 0.30 eV to 1e-4 eV in 21896 sweeps, then the two quenches of folder 10. In the files of this folder they are the states "before".

Hops and spins. A hole hops to a nearest neighbour, a diagonal neighbour or a second neighbour along an axis. The spin of the target site goes to the site the hole leaves. After a hop to a nearest neighbour it has the other Neel label. The window of a hole is the 81 sites within distance 5 of it.

Move of n holes (n = 1, 2, 3). A is the quenched state. B is a configuration that differs from A in the sites of exactly n holes (n sites with a hole in A are without one in B, n other sites have one) and in the spins that the hops of these holes displace. All other holes, all other spins and the Sr ions are as in A, and every hole is on a wall. Its energy is

eps_n = E_loop(B) - E_loop(A)

for the spin arrangement of lowest energy that the search finds for the same n new sites. Holes are identical. The move is the set of the n new sites, and its energy is the lowest over the assignments of the holes to these sites that the search finds. A configuration in which one hole lands on the site that another hole of the group left changes the sites of fewer than n holes. It is called a relay, is counted apart and is not a move of n holes. Every energy is E_loop of the whole lattice, exact.

Rule. A move of n = 2 or 3 holes is counted only when its energy lies below that of each of its sub-moves, a sub-move being some but not all of the same holes moved to the same new sites:

eps_n < eps(sub-move) - 1e-10 eV    for every sub-move found.

For two holes the sub-moves are the two one-hole moves. For three holes they are the three one-hole moves and the three two-hole moves. A sub-move that the search did not keep counts as not cheaper.

Class "local", the class quoted for two and three holes. Let X = sum_w N_w^2 / P_w, so that the wall term of E_loop contains (lambda/2) X. For a move whose configuration is the product of the one-hole moves of its holes (the same changed sites with the same contents, no site changed twice), the mutual part of the wall term is (lambda/2) [dX(B) - sum_q dX(q)], with dX(q) the change of X in the one-hole move of hole q alone. The move is local when it passes the rule also with this part taken out:

eps_n - (lambda/2) [ dX(B) - sum_q dX(q) ] < eps(sub-move) - 1e-10 eV.

For three holes the two-hole sub-moves enter without their own mutual part (with their full energy when their hops are not stored). A move whose spins are arranged jointly (it is no product of one-hole moves) and a move with a hole that has no one-hole move to its site count as local. A move that passes the rule only through the mutual part is called wall-joined: its holes are joined only through the term (N_w - nu_0 P_w)^2 of a wall.

Search limits (key `cuts` of the json files, name of the entry in brackets).

- One hole: configurations reached by hops inside the window, lowest barrier first, at most 0.25 eV above A (`cap`), at most 20000 per hole (`nmax`). The move to a site is the lowest kept configuration with the hole there. Listed below 0.03 eV.
- Two holes within 8 lattice constants of each other for the pseudopotential and within 6 for Thomas-Fermi (`Rn`, minimum image), both orders (a, b): hole a is put into each of its one-hole moves with energy up to 0.25 eV (`E1`). In that state hole b is searched in its own window, joint energy at most 0.25 eV above A (`capJ`), at most 1000 configurations (`nmax2`).
- Every two holes within 14 lattice constants (`R`): the products of one one-hole move of each hole. The sum of the two energies plus the Coulomb term of the four sites selects, with a margin of 0.005 eV for the wall term (`wm`), the products that can pass the rule below 0.03 eV or lie below 0.0026 eV in magnitude. Each selected product is applied hop by hop to the full state, which gives its exact energy.
- Three holes: one hole with two holes within 4 lattice constants of it (`R3`), each group once. For each pair of the group within that distance, the 20 lowest two-hole configurations of the pair are the starting points (`M`). In each the third hole is searched in its own window, at most 300 configurations (`nmax3`). The three-hole numbers are therefore lower bounds.
- Listed: every move of two or three holes that passes the rule with |eps| < 0.03 eV (`ekeep`), every move with |eps| < 0.0026 eV = 30 K (`eall`), and every move of negative energy.
- A realization is divided into 16 strips in x (`nparts`). A group belongs to the strip of its hole of lowest index. The strips are disjoint and together complete.

Counting. Window: 0.1 K <= eps < 10 K with eps > 0. A move of negative energy lowers the energy of the state. It is no excitation and is counted in rows of its own.

n = N / (N_s N_Cu dE),  N_s = 128,  N_Cu = 40000,  dE = 9.9 K = 8.5312e-4 eV.

N is the number of moves in the window. The error is the standard error of the 128 per-realization counts, divided by N_Cu dE.

Rounds of the further quench (set LB2 only). The quenches of folder 10 test one hole at a time, so a state can have moves of two or three holes of negative energy. One round does three things. (1) The listed moves of two and three holes with eps < -1e-10 eV of one state are sorted, most negative first. Each is applied when none of its sites was changed by a move applied before it, when every hole stays on a wall, and when E_loop, recomputed for the whole lattice, falls by more than 1e-10 eV. (2) The two quenches of folder 10 are run on the result. (3) The census is made again on the new state (a new pass). A realization in which step 1 applies nothing keeps its state and its lists. Pass 0 is the census of the states of folder 10. Pass k is the census after k rounds. "After" in the data files is, for each realization, its last pass.

Record of the three rounds of LB2: round 1, 8496 negative moves listed, 4999 applied, 128 realizations changed. Round 2, 762 listed, 533 applied, 125 changed. Round 3 (on these 125), 114 listed, 85 applied, 55 changed. Last pass of the 128 realizations: pass 3 for 55, pass 2 for 70, pass 1 for 3. A round applies listed moves only, and the list is limited by the search. The set LT2 has pass 0 only. Its numbers are those of states that are not quenched against moves of two and three holes: in the window, 2510 two-hole and 669 three-hole moves of negative energy stand beside 4486 and 872 of positive energy that pass the rule.

Two-level systems of n holes. The arrangements a of the group are the sets of n sites found by the classical search, each with its lowest classical energy E_a counted from A: A itself, the one-hole moves of each hole, the two-hole moves and relays found, for three holes also the three-hole configurations found. For two holes farther apart than the range of the second-hole search, the products that were not applied to the state enter with the sum of the two one-hole energies plus the Coulomb term of the four sites. One hole of the group hops with amplitude t_w to a nearest-neighbour site that no hole of the group holds:

H_n(t_w) = sum_a E_a |a><a| - t_w sum_{<a,a'>} ( |a><a'| + |a'><a| )

<a,a'> are two arrangements that differ by one such step. The spins are those of the classical configurations. They are no degrees of freedom of H_n. The three lowest levels are found for t_w = 0.3, 1, 3, 10, 30, 61 meV. The splitting is E = E_1 - E_0. Pairs get this problem when they have a two-hole move that passes the rule with |eps| < 0.03 eV, triples when they have such a three-hole move.

Moved charge. Each arrangement is assigned to the holes by the smallest sum of squared displacements from their sites in A. The two lowest states are rotated by the angle theta (720 values between 0 and pi/2) for which the hole densities of the two rotated states differ most. With rho_a^q(x), rho_b^q(x) the densities of hole q on site x in the two rotated states,

m_q = (1/2) sum_x | rho_a^q(x) - rho_b^q(x) |.

A two-level system of n holes is a group in which every hole has m_q > 0.5. Its density is counted for 0.1 K <= E < min(10 K, 2 t_w), because a hole shared by two neighbouring sites has E >= 2 t_w and these systems pile up just above 2 t_w. In the rows `qrecpos` the groups that have a listed move of negative energy (for a triple also one of its pairs) are left out. The rows `qrec` count all groups.

This definition is not the one of the text of Sec. IV D of the paper, where one hole hops with its spins and with three hop amplitudes. The data of that definition are in folder 11. For one hole at t_w = 1 meV the definition of this folder gives 0.099 after three rounds and 0.116 before, and the definition of the text gives 0.185 before the rounds.

### Limits of Part B

1. The lists are limited by the search: 20000 configurations and 0.25 eV for one hole, 1000 configurations for the second hole, 300 for the third, 20 starting configurations per pair for a triple, distances of 8 (or 6), 14 and 4 lattice constants. Evidence for the range of pairs, table `two_hole_window_count_against_range` of LB2.json: 1055 local two-hole moves for pairs within 6 lattice constants, 1062 within 8, 1064 within 14.
2. The Thomas-Fermi set has no rounds. Its numbers are not like for like with the pseudopotential numbers after three rounds. Like for like before the rounds: 0.755, 0.216, 0.061 (pseudopotential) against 3.808, 1.002, 0.198 (Thomas-Fermi).
3. A second count of the one-hole moves on the same 128 states of the last pass by the separate one-hole program of the loop glass (the one behind the classical curves of the json files of folder 11) gives 3093 moves, 0.7081 +- 0.012. The energies of the listed moves of two and three holes of passes 0, 1 and 2 of LB2 and of pass 0 of LT2 were recomputed by a second program (largest difference 3.3e-12 eV and 1.5e-12 eV). The lists of pass 3 were not recomputed. No second program has tested the completeness of the search for moves of two and three holes or the solutions of H_n.

### Words used in the files

`LB2`: the set with the pseudopotential. `LT2`: the set with Thomas-Fermi. `LB2q1`, `LB2q2`, `LB2q3`: the passes after one, two and three rounds. "Before", "after": pass 0, and the last pass of each realization. "Pass the rule", "local", "wall-joined": the classes of "Model". "(record)" in the text tables marks the rows that are quoted. "Block shift": a system in which every hole has m_q > 0.5 while the total moved charge is below n - 0.7 (neighbouring holes that move by one site as a block). "By the total moved charge": a second class kept in the files, total moved charge between n - 0.7 and n + 0.3. "With the pile at 2 t_w": the window 0.1 to 10 K at t_w = 0.3 meV, which includes the systems just above 2 t_w = 6.96 K. "Crowding term", "wall term": the last term of E_loop.

### Files of Part B

| File | Content |
|---|---|
| `data/loops/LB2_pass0_to_pass3_20261126-103218.json` (89 kB) | set LB2: `cuts` (the search limits), `counts.before` and `counts.after` (keys below), `histograms` (densities in bins of 8 per decade from 1e-3 K), `two_hole_window_count_against_range` (two-hole moves in the window against the largest distance of the pair), `last_pass_histogram` |
| `data/loops/LB2_pass0_to_pass3_20261126-103218.md` (17 kB) | the same numbers as a text table |
| `data/loops/LT2_pass0_20261126-071031.json` (94 kB), `.md` (18 kB) | set LT2, pass 0 only (`before` and `after` are equal) |

Keys of `counts`: `n1` (one-hole moves in the window). `n<n>_rule_pos`, `n<n>_local_pos`, `n<n>_walljoined_pos`, `n<n>_norule_pos` (moves of n = 2, 3 holes with eps > 0 in the window: pass the rule, local, wall-joined, listed without passing the rule). The same with `_neg` (eps < 0, counted by |eps|). `n<n>_neg_listed` (every listed move with eps < 0). `n<n>_local_joint_pos`, `n<n>_local_nosingle_pos` (local moves whose spins are arranged jointly, and local moves with a hole that has no one-hole move to its site). `qrecpos<n>_<t>` (two-level systems of n holes at the hop t in meV, groups with a listed move of negative energy left out), `qrec` (the same with all groups), `qfull`, `qfullpos` (window 0.1 to 10 K), `qtot` (by the total moved charge), `qblock` (block shifts).

---

## Part C. Two plots from the stripe census

These two plots are not figures of the paper. They are drawn from the census of Part A.

| File | Content |
|---|---|
| `src/plots/plot_multihole.py` | draws the two plots from the stored files. With `--recount` it rebuilds `spectrum.csv` from the block files of a run |
| `src/plots/reconstruct_pair.py` | rebuilds one stored two-hole two-level system (set WB1q3, realization 1, wall 15) by an independent diagonalization of its 36 configurations and compares with the record of `multi_moves.py` |
| `data/plots/two_hole_WB1q3_seed1_wall15.json` (6 kB), `two_hole_profiles.csv`, `two_hole_configuration_grid.csv` | the example: splitting 0.5296 meV, tunnel amplitude 0.2227 meV, occupations of the two wells, energies of all 36 configurations |
| `data/plots/spectrum.csv` (4 kB) | density of two-level systems of one, two, three holes at t_w = 1 meV in eight bins between 0.1 and 10 K, both potentials, with the standard error over the 16 blocks. Its window totals equal the counts of Part A (1277, 5308, 2794 and 11249, 16501, 15805) |

| Step | Command | Reads | Writes | Runtime |
|---|---|---|---|---|
| 1 | `python3 src/plots/plot_multihole.py` | the stored files of `data/plots/` | `output/plots/fig_multihole_pair_20261203-224736.pdf`, `output/plots/fig_multihole_spectra_20261203-224736.pdf` | 0.5 s (measured) |
| 2 | `python3 src/plots/reconstruct_pair.py <folder stripes of a run>` | `results/WB1q3/s0001.npz`, `results/WB1q3/multi3/m0001.npz`, `results/WB1q3/tables.bin` of a run made with Part A | the three example files in `output/plots/` | not recorded (one 36 x 36 matrix) |
| 3 | `python3 src/plots/plot_multihole.py --recount --archive data/stripes` (on the 16 stored block summaries), or with the folder `stripes` of a new run | the 16 files `results/<set>/multi3/multi_summary_<set>q3*.npz` | `output/plots/spectrum.csv`, the two plots | not recorded |

## Requirements

Part A: Python 3 with numpy and numba for `multi_quench.py`, `multi_devstate.py`, `multi_moves.py`, `multi_test.py`. numpy for `multi_merge.py`, `multi_overlap.py`, `multi_report.py`. The standard library for `multi_pool.py`, `multi_table.py`. The logs of the cooling jobs of the same run give numpy 2.2.6. The versions of Python and of numba of the cluster runs are not recorded. Part C: Python 3 with numpy and matplotlib.

## Re-run record

On 2026-12-05 two commands were run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5.

- Part A, step 4, `multi_pool.py` on the 16 stored block files: the new json (450 entries) equals the stored pooled file except for the 16 file names of the key `files`, and the new text table differs in its date line only. `multi_pool.py` has not been changed since.
- Part C, step 1, `plot_multihole.py`: it wrote the two plots. There is no stored plot to compare with. Since that run the first line of the header comment of the script was changed. It was not run again after that change.

`multi_test.py`, `multi_quench.py` and `multi_moves.py` could not be run on 2026-12-05: the package numba was not installed in the interpreter of that run. In these three files and in `multi_devstate.py` the path line that imports `sw_core.py`, and in the job scripts the default folders, were changed to the folder names of this release after the original runs. These files have not been executed in their present form. In the original run the test that ran beside the census job of the first pseudopotential block ended with `RESULT quantum PASS  classical PASS`.

## Not included

- Part A: the states A' with their census files (852 MB for the pseudopotential, seeds 1 to 128, 3.4 GB for seeds 129 to 1024, 1.4 GB and 5.2 GB for Thomas-Fermi), and the list files `tls_multi_list_<set>_<stamp>.npz` (119 MB for one block). Steps 1 to 3 of Part A write them. The states A: see folder 06.
- Part B: the programs of the loop census and of its rounds, which follow in a later release, and the lists of every pass (about 2 GB). The lists of the last pass of each realization of the pseudopotential set that Fig. 12 uses, and the states after the rounds, are in `data/census_lists/` and `data/states_LB2_after_rounds/` of folder 11. The states before the rounds are in `data/states_LB2/` of folder 10.
- Programs that give no number quoted here: one that draws survey figures of the stripe census, one that splits the counts by the sign of the energy, and three job scripts for tests on states that were not cooled.
