# 17. Spread of the tunnel splittings of the two-level systems in the glasses (Sec. V and Sec. VII)

Labels (figure, equation and section numbers) are those printed in the paper. k_B = 1, energies in kelvin (1 K = 8.617333e-5 eV, 1 meV = 11.60 K).

Sec. V of the paper says that the parameters of the glasses give "non-universal model-dependent numbers" (p. 11). Sec. VII takes from the tunneling model the assumption that the tunnel splittings d_0 are spread evenly in ln d_0 between d_min and d_max (p. 13) and gives alpha = pi^2/L_d, L_d = ln(d_max/d_min), Eq. (39). The paper prints no value of L_d. This folder measures the spread of d_0 on the stored two-level systems of the glasses of Sec. IV and the numbers that follow from it. It is not a transport calculation.

## Reproduces

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| "blindly inserting parameters of our glasses gives us non-universal model-dependent numbers" | unnumbered, p. 11 (Sec. V) | pi^2 p(T), with p(T) the measured share of the listed two-level systems per unit ln d_0 at d_0 = T, for four glasses, three hops and five temperatures: 0.010 to 3.77. Tables under "Result" | `src/tunnel_splitting_spread.py` | `data/d0_alpha_all_classes_20261206-023409.csv`, `data/d0_share_by_class_20261206-023409.csv` | `python3 src/tunnel_splitting_spread.py <stripes results folder> <loops multi folder> output` | 8 s on one core (recorded) |
| "they are spread evenly in ln d_0 between d_min and d_max" (assumption taken from the tunneling model) | unnumbered, p. 13 (Sec. VII) | measured histogram of ln d_0. Share of the one-hole systems with d_0 in the decade around 2 t_w at t_w = 11.6 K: 0.97, 0.78, 0.86, 0.70 for the four glasses. Share per unit ln d_0 at d_0 = 0.1, 0.3, 1, 3 K and t_w = 11.6 K, all classes, stripe glass with the pseudopotential: 0.0089, 0.0118, 0.0310, 0.0490 | `src/tunnel_splitting_spread.py` | `data/d0_histogram_20261206-023409.csv`, `data/d0_summary_20261206-023409.csv`, `data/d0_alpha_all_classes_20261206-023409.csv` | as above | as above |
| alpha = pi^2/L_d | Eq. (39) | for an even spread the share of the systems per unit ln d_0 is 1/L_d. The tables give the measured share p(T) at d_0 = T, pi^2 p(T), and 1/p(T) | `src/tunnel_splitting_spread.py` | `data/d0_alpha_all_classes_20261206-023409.csv` | as above | as above |
| Not printed: plot of the share per unit ln d_0 against d_0 | none | four panels, one for each glass and potential, at one hop | `src/plot_d0_histogram.py` | `data/d0_histogram_20261206-023409.csv`. Stored plots: `data/fig_d0_histogram_tw<hop>K_20261206-023409.pdf`, `.png` | `python3 src/plot_d0_histogram.py data/d0_histogram_20261206-023409.csv 11.60 output/fig_d0_histogram_tw11.60K` after `mkdir -p output` | not recorded |

## Definitions

- Glasses: the stripe glass of Eq. (10) and the loop glass of Eq. (15), 200 x 200 Cu sites. Stripe glass: 1024 realizations for each potential (sets WB1 pseudopotential, WT1 Thomas-Fermi). Loop glass: 128 realizations (LB2 pseudopotential, LT2 Thomas-Fermi).
- System of n holes: the two lowest levels of a group of n holes that hop with amplitude t_w in the frozen potential of all other charges (for one hole, Eq. (14)), in which every one of the n holes moves more than 0.5 of a charge between the two well states. Stripe glass: n consecutive holes of one wall on the sites between their two fixed neighbours. Loop glass: the holes on the sites of their classical moves, nearest-neighbour hops, spins fixed. These are the definitions of the census of folder `16_SecIVB-D_multihole_census`.
- Stripe glass, one hole: every listed pair is counted, as in the census (1,277 systems between 0.1 and 10 K with the pseudopotential at t_w = 11.6 K). With the 0.5 rule applied to one hole the counts between 0.1 and 10 K are the same, except 142,142 against 142,150 for Thomas-Fermi at t_w = 3.5 K (columns 8 and 9 of the summary table).
- E: splitting of the two levels. d_0 = 2 E sqrt(p_a p_b): tunnel splitting, with p_a, p_b the weights of the lower level on the two well states. Read from the lists, not recomputed.
- Listed system: a system present in the stored list. Stripe lists hold systems with E < 100 K. The loop lists hold every solved group (E up to 0.03 eV = 348 K).
- p(T) = (number of systems with T/sqrt(10) <= d_0 < T sqrt(10)) / (number of listed systems) / ln 10. The window is one decade wide.
- alpha(T) = pi^2 p(T) with all classes (one, two, three holes) together, weighted by their numbers of systems. This is the saturated value of Sec. VII for equal coupling of every system and holds inside the conditions of that section only. L_d = 1/p(T).

## Result

alpha(T) = pi^2 p(T), all classes together, with L_d = 1/p(T) in brackets. Hop t_w = 11.6 K (1 meV).

| glass, potential | T = 0.1 K | 0.3 K | 1 K | 3 K | 10 K |
|---|---|---|---|---|---|
| stripe, pseudopotential | 0.087 (113) | 0.117 (85) | 0.306 (32) | 0.484 (20) | 3.77 (2.6) |
| stripe, Thomas-Fermi | 0.281 (35) | 0.276 (36) | 0.460 (21) | 0.449 (22) | 2.65 (3.7) |
| loop, pseudopotential | 0.023 (430) | 0.135 (73) | 0.606 (16) | 0.762 (13) | 3.32 (3.0) |
| loop, Thomas-Fermi | 0.039 (254) | 0.088 (112) | 0.295 (34) | 0.392 (25) | 2.89 (3.4) |

The same for the other two hops (alpha only):

| glass, potential | t_w | 0.1 K | 0.3 K | 1 K | 3 K | 10 K |
|---|---|---|---|---|---|---|
| stripe, pseudopotential | 3.5 K | 0.267 | 0.410 | 0.263 | 3.59 | 3.51 |
| stripe, Thomas-Fermi | 3.5 K | 0.355 | 0.319 | 0.171 | 2.71 | 2.59 |
| loop, pseudopotential | 3.5 K | 0.129 | 0.298 | 0.274 | 3.10 | 3.00 |
| loop, Thomas-Fermi | 3.5 K | 0.140 | 0.237 | 0.306 | 2.81 | 2.61 |
| stripe, pseudopotential | 34.8 K | 0.041 | 0.051 | 0.085 | 0.167 | 0.626 |
| stripe, Thomas-Fermi | 34.8 K | 0.263 | 0.353 | 0.501 | 0.590 | 0.939 |
| loop, pseudopotential | 34.8 K | 0.010 | 0.043 | 0.103 | 0.262 | 0.836 |
| loop, Thomas-Fermi | 34.8 K | 0.091 | 0.265 | 0.411 | 0.403 | 0.666 |

Statistical errors (square root of the count in the window) are below 2.5 percent of every entry except the loop glass with the pseudopotential at 0.1 K and hops of 11.6 K and 34.8 K (3 and 4.5 percent). Full tables with counts: `data/d0_alpha_all_classes_20261206-023409.csv`, by class `data/d0_share_by_class_20261206-023409.csv`.

Facts.

1. Most one-hole systems are a hole shared by two neighbouring sites, for which d_0 = 2 t_w whatever the asymmetry: the share of one-hole systems with d_0 inside the decade around 2 t_w is 0.97 (stripe, pseudopotential), 0.78 (stripe, Thomas-Fermi), 0.86 and 0.70 (loop glass) at t_w = 11.6 K. A window that contains 2 t_w gives alpha of 2.6 to 3.8.
2. Below that peak p(T) is 4 to 140 times smaller and depends on T. Between 0.1 K and 3 K at t_w = 11.6 K, alpha(T) runs from 0.09 to 0.48 (stripe, pseudopotential), 0.28 to 0.46 (stripe, Thomas-Fermi), 0.02 to 0.76 (loop, pseudopotential), 0.04 to 0.39 (loop, Thomas-Fermi). The equivalent L_d is 13 to 430. The smallest variation is that of the stripe glass with Thomas-Fermi (0.28 to 0.46, L_d 21 to 36).
3. By class at t_w = 11.6 K and 1 K, pi^2 p is 0.041, 1.65, 1.42 for one, two, three holes (stripe, pseudopotential) and 0.25, 1.26, 0.53 (stripe, Thomas-Fermi). The one-hole class has the smallest share below the peak and the largest number of systems, so it sets the denominator of the all-class value.
4. Range. In the stripe lists d_0 runs from about 100 K down to below 1e-20 K with no gap: at t_w = 11.6 K each decade between 1e-20 K and 1 K holds 3 to 1,704 one-hole systems (pseudopotential) and 111 to 35,431 (Thomas-Fermi). In the loop lists the smallest positive d_0 is about 1e-3 K (5e-6 K to 1e-2 K by class and hop) and the systems below it are stored with d_0 = 0.

## Cuts (every one that enters a number)

| cut | value | effect |
|---|---|---|
| stripe lists | systems with E < 100 K | sets the population. See the next table |
| loop lists | every solved group, E up to 0.03 eV (348 K) | the loop population reaches higher E than the stripe population |
| loop lists, small d_0 | stored as 0 below about 1e-3 K | at t_w = 11.6 K: 4.7, 18, 53 percent of the one-, two-, three-hole systems (pseudopotential) and 20, 52, 56 percent (Thomas-Fermi). They count in the population and in no window at T >= 0.1 K. Why the lists hold zero there has not been determined |
| stripe lists, small d_0 | no cut. Values below about 1e-16 E are below the double precision of the well weights | 11 of 466,977 one-hole systems have d_0 zero or below 1e-20 K at t_w = 11.6 K (pseudopotential) |
| histogram | 4 bins per decade from 1e-20 K to 1e3 K. Systems with d_0 = 0 or below 1e-20 K in a column of the summary table | each histogram plus that column equals the number of listed systems (assertion in the program) |
| window of p(T) | one decade | |
| hops | 0.3, 1, 3 meV (3.5, 11.6, 34.8 K) | the stripe lists also hold 10, 30, 61 meV |
| loop glass, realization | the lists of its last pass with all 16 strips finished: 55 from round 3, 70 from round 2, 3 from round 1 (pseudopotential). Thomas-Fermi: pass 0, no rounds | as in the census of folder 16 |
| three holes | groups within 12 lattice constants. Groups with more than 1,500 arrangements skipped (stripe) | lower bound, as in the census |
| overlap | systems of two and of three holes that share holes are counted in both classes | as in the census |

Dependence on the population. p(T) at 1 K and t_w = 11.6 K when only systems with E below a cut are counted:

| glass, potential, holes | E < 10 K | E < 30 K | E < 100 K |
|---|---|---|---|
| stripe, pseudopotential, 1 | 0.140 | 0.007 | 0.004 |
| stripe, pseudopotential, 2 | 0.207 | 0.147 | 0.167 |
| stripe, pseudopotential, 3 | 0.155 | 0.154 | 0.144 |
| stripe, Thomas-Fermi, 1 | 0.164 | 0.020 | 0.025 |
| stripe, Thomas-Fermi, 2 | 0.175 | 0.094 | 0.128 |
| stripe, Thomas-Fermi, 3 | 0.071 | 0.073 | 0.054 |

The one-hole share changes by a factor of 35 (pseudopotential) with the cut, because the systems at d_0 = 2 t_w = 23 K have E >= 23 K and enter the population only when the cut is above that. The two- and three-hole shares change by less than a factor of 2. Full table: `data/d0_share_by_list_cut_20261206-023409.csv`.

## Limits

- The states are the further-quenched states of the census of folder 16, not the states of Figs. 9 and 11.
- The neighbours of a group are frozen at every hop.
- t_w is a parameter. The position of the peak at 2 t_w moves with it.
- alpha(T) = pi^2 p(T) assumes equal coupling of all systems and the conditions of Sec. VII.
- No second program has recounted a set from the definitions.

## Files

| File | Content |
|---|---|
| `src/tunnel_splitting_spread.py` | reads the lists, writes the five tables and the run note. Python 3 with numpy |
| `src/plot_d0_histogram.py` | plot of the share per unit ln d_0 against d_0 from the histogram table |
| `data/d0_summary_20261206-023409.csv` | per set, class and hop: realizations, Cu sites, listed systems, counts with 0.1 K <= E < 10 K (without and with the 0.5 rule), systems with d_0 = 0 or below 1e-20 K, smallest positive, median and largest d_0, largest E, share in the decade of 2 t_w |
| `data/d0_histogram_20261206-023409.csv` | histogram of d_0: bin edges in K, count, per Cu per unit ln d_0, share per unit ln d_0 |
| `data/d0_share_by_class_20261206-023409.csv` | p(T), its error, pi^2 p, 1/p by class |
| `data/d0_alpha_all_classes_20261206-023409.csv` | the same for all classes together |
| `data/d0_share_by_list_cut_20261206-023409.csv` | p(T) for populations with E below 10, 30, 100 K |
| `data/d0_run_20261206-023409.txt` | realizations and rows read per set |
| `data/fig_d0_histogram_tw<hop>K_20261206-023409.pdf`, `.png` | the plot for the hops 3.48, 11.60, 34.81 K. Dashed line: share 1/pi^2, for which pi^2 p = 1 |

All csv files are text tables with a header line. Columns `hop_K`, `T_K` and all d_0 and E values are in kelvin. Set names: WB1 and WT1 are the stripe glass with the pseudopotential and with Thomas-Fermi, LB2 and LT2 the loop glass.

## How to run

    python3 src/tunnel_splitting_spread.py <stripes results folder> <loops multi folder> <output folder>

`<stripes results folder>` holds `WB1q3/multi3`, `WB1xq3/multi3`, `WT1q3/multi3`, `WT1xq3/multi3` with the files `tls_multi_list_<set>_<stamp>.npz` (16 files, written by step 3 of Part A of folder 16). `<loops multi folder>` holds the pass folders `LB2`, `LB2q1`, `LB2q2`, `LB2q3`, `LT2` with the files `s<seed>.p<strip>.mm.q1`, `.q2`, `.q3` of the loop census. The program refuses to overwrite a file. `--only WB1` (or WT1, LB2, LT2) restricts it to one set.

## Requirements

Python 3 with numpy, matplotlib for the plot. The stored tables were written with numpy 2.3.2 and the stored plots with Matplotlib 3.10.5.

## Status of the stored tables

The tables of `data/` were written by `src/tunnel_splitting_spread.py` on 2026-12-06 from the lists of the census. Checks built into that run: the counts with 0.1 K <= E < 10 K at t_w = 11.6 K equal those of the census of folder 16 (1,277, 5,308, 2,794 for the stripe glass with the pseudopotential, 11,249, 16,501, 15,805 with Thomas-Fermi, 432, 979, 231 for the loop glass with the pseudopotential), and each histogram integrates to the number of listed systems.

## Not included

- The lists that the program reads (about 3.5 GB). The stripe lists are regenerated by Part A of folder 16. The loop lists are written by the programs of the loop census, which follow in a later release. Folder 11 holds, in `data/census_lists/`, the lists `.mm.q1` to `.mm.q3` of the last pass of the pseudopotential set, but not the marker files `.done` by which this program finds the last pass of a realization, and not the lists of the Thomas-Fermi set.
