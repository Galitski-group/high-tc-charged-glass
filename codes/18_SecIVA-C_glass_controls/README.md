# 18. Controls of the two glasses: other interactions, wall term, cooling and size (Secs. IV A and IV C, abstract)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name equations by their LaTeX labels in the LaTeX source of the paper (`eq:Ecl` is Eq. (10), `eq:Eloop` is Eq. (15), `eq:phiscr` is Eq. (12), `eq:phipp` is Eq. (13)). All commands are run from this folder. k_B = 1, 1 K = 8.617333e-5 eV. "Density" is the number of classical one-hole moves with energy between 0.1 and 10 K per eV per Cu site.

The paper states that the flat density of moves does not depend on the details of the model. No figure and no printed number of the paper comes from this folder. It lists the control sets behind these statements, with their options, the programs that differ from those of folders 06 and 08, and the tables that are stored. For the loop glass this folder holds tables only. The programs that generate the loop-glass states follow in a later release.

## Reproduces

The values are quoted from the records of the runs of 2026-11-24 to 2026-11-26. No command of this folder has been re-run. Where "data file" says "not included", the sample files and move lists of the set are not in this release and the number rests on the record alone.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| "The flatness appears largely independent of the model" "(we varied constraints on the wall shapes and screening properties)" | unnumbered, p. 1 (abstract) | stripe glass: densities 1.17 to 1.31 for the eight sets with the pseudopotential and 5.6 to 5.8 for the sets with Thomas-Fermi screening, table "Stripe glass" below. Loop glass: table "Loop glass" below. Straight walls against free loops: folders 08 and 11 | stripes: `sw_cool.py` of folder 06, `dos_moves.py` of folder 08, `src/stripes/coul_cool.py`, `src/stripes/coul_run.py`. Loops: not in this release | six of the stripe sets: `data/dos_moves_<set>_*/` of folder 08. Options of the sets: `data/stripes/set_<set>.json`. Other sets: not included | "How to run" | cooling 217 s and moves 17 s for 128 realizations (recorded, folders 06 and 08) |
| "push the flat DoS to as low a temperature as desired" by scaling up L | unnumbered, p. 7 | an expectation of the text. Record: the median lowest move of one realization is 0.088 K at 120 x 120 (Thomas-Fermi set of folder 09, 7000 realizations) and 0.034 K at 200 x 200, a ratio 2.6, where the ratio of the areas and of the densities gives 2.7. No larger lattice was run | `dos_moves.py` of folder 08 | 200 x 200: `data/dos_numbers_20261126-143119.json` of folder 08. 120 x 120: not included | none | none |
| flatness "present across a broad range of models, parameters, and system sizes" | unnumbered, p. 9 | sizes: stripe glass with Thomas-Fermi, 120 x 120 against 200 x 200, 1024 realizations each: 5.824 +- 0.026 against 5.622 +- 0.015 (errors from the spread over the realizations). Loop glass: 120 x 120 against 200 x 200 with Thomas-Fermi 3.70 to 3.92. Parameters and models: the two tables below. Loop glass with the unscreened Coulomb law: no program in this release | `src/stripes/cool_lam.py` (stripe set at 120 x 120 with another wall-term constant) | `data/stripes/set_WT120.json`, `data/stripes/cool_numbers_20261126-141940.json`. Loop sets: `data/loops/` (wall statistics). Densities of the loop controls: not included | "How to run" | not recorded |

## Model

Stripe glass, Eq. (10), and loop glass, Eq. (15): see the READMEs of folders `06_Fig7_SecIVA_stripe_glass_annealing` and `10_Fig11_SecIVC_loop_glass_annealing`. The controls change one ingredient at a time.

- Interaction: the six tables of folder `07_Fig8_SecIVA_coulomb_pseudopotential`.
- Wall term: the last term of Eq. (10) switched off (lambda = 0), or, in the loop glass, the part N_w^2 of the last term of Eq. (15) left out.
- Transfers: in the cooling and in the quench a hole may also go to any empty wall site (option `--mode 1` of `sw_cool.py`).
- Cooling: start temperature 0.66 eV in place of 0.33 eV (stripes), five times more sweeps (loops).
- Size: 120 x 120 in place of 200 x 200. For the stripe glass at 120 x 120 the wall term (lambda/2L)(N_w - nu_0 L)^2 was also run with lambda = 0.222 eV, which gives the same lambda/L as 200 x 200.

## Stripe glass: control sets (200 x 200 unless stated, seeds 1 to 128 unless stated)

Counts are the numbers of one-hole moves between 0.1 and 10 K. Errors are those of the records of the runs. The last column is the density in the three decades 0.01 to 0.1 K, 0.1 to 1 K, 1 to 10 K.

| Set | Interaction and procedure | Moves | Density | By decade |
|---|---|---|---|---|
| WB1 | pseudopotential, r_c = 3.65 a (the set of the paper) | 5493 | 1.258 +- 0.017 | 1.18, 1.18, 1.27 |
| WB1rc | pseudopotential, r_c = 2.58 a | 5514 | 1.262 +- 0.016 | 1.54, 1.15, 1.27 |
| WB1rc47 | pseudopotential, r_c = 4.71 a | 5733 | 1.313 +- 0.016 | 1.36, 1.30, 1.31 |
| WB1p4 | pseudopotential with the weight exp(-(d/r_c)^4) | 5141 | 1.177 +- 0.016 | 0.88, 1.08, 1.19 |
| WB1m | pseudopotential, with transfers to any empty wall site | 5146 | 1.178 +- 0.016 | 1.16, 1.11, 1.19 |
| WN1 | pseudopotential, no wall term | 5571 | 1.275 +- 0.016 | 0.93, 1.18, 1.29 |
| WN1m | pseudopotential, no wall term, with transfers | 5102 | 1.168 +- 0.016 | 1.03, 1.06, 1.18 |
| WB1h66 | pseudopotential, cooling started at 0.66 eV (28304 sweeps) | not recorded | 1.2628 +- 0.0178 (WB1 in the same count: 1.2576 +- 0.0170) | not recorded |
| WT1 | Thomas-Fermi, cooled from 0.05 eV in 20000 sweeps | 24729 | 5.662 +- 0.043 | 5.82, 6.04, 5.62 |
| WT2 | Thomas-Fermi, cooled from 0.33 eV in 26073 sweeps | not recorded | 5.698 +- 0.040 | not recorded |
| WB1nl | nonlinear Thomas-Fermi pair energies, cooled from 0.156 eV in 23662 sweeps | not recorded | 5.687 | not recorded |
| WT120 | Thomas-Fermi, 120 x 120, lambda = 0.37 eV, seeds 1 to 1024 | not recorded | 5.824 +- 0.026 | not recorded |
| WT120s | Thomas-Fermi, 120 x 120, lambda = 0.222 eV, seeds 1 to 1024 | not recorded | 5.796 +- 0.026 | not recorded |
| WT1 + WT1x | Thomas-Fermi, 200 x 200, seeds 1 to 1024 | 196445 | 5.622 +- 0.015 (error from the spread over the realizations. From the count: +- 0.013) | not recorded |

Start temperature: 94.0 percent of the holes sit on the same site in the sets WB1h66 and WB1 (random placement would give 42 percent), and the energy after the quench differs by +0.0002 +- 0.0024 meV per hole seed by seed. Size: with lambda/L made equal the 120 x 120 density is still 3.1 +- 0.5 percent above the 200 x 200 density.

## Loop glass: control sets (200 x 200, 128 realizations each)

| Set | Interaction and procedure | Density | Wall filling N_w/P_w |
|---|---|---|---|
| LB2 | pseudopotential, 21896 sweeps from 0.30 eV (the set of the paper) | 0.755 +- 0.013 (3299 moves) | 0.3994 |
| LT2 | Thomas-Fermi, same cooling | 3.808 +- 0.033 (16632 moves) | 0.4155 |
| LB1 | pseudopotential, five times longer cooling | 0.726 +- 0.013 | 0.4026 |
| D1 | Thomas-Fermi, 100000 sweeps from 0.15 eV (the set of Fig. 13) | 4.026 +- 0.035 | 0.4167 |
| LB2p4, LB2rc | pseudopotential with the weight of power 4, and with r_c = 2.58 a | 0.72 to 0.78 | 0.3994, 0.3999 |
| LB2nl | nonlinear Thomas-Fermi pair energies | 2.70 | 0.4039 |
| LN2 | pseudopotential, without the part N_w^2 of the wall term | 0.628 | 0.5559 |

Between 0.1 and 1 K against 1 to 10 K: 0.693 +- 0.044 against 0.762 +- 0.014 (LB2), 3.188 against 3.870 (LT2), 0.710 +- 0.047 against 0.727 +- 0.012 (LB1), 3.216 against 4.107 (D1). With the pseudopotential the density is flat within its errors. With Thomas-Fermi it is about 20 percent lower in the lower decade. The set LN2 is not converged in cooling length (0.628 against 0.548 for a longer cooling), and 35 percent of its wall sites are in closed walls of at most 4 sites. The wall statistics of all sets are in `data/loops/`.

## Files

| File | Content |
|---|---|
| `src/stripes/cool_lam.py` | runs `sw_cool.py` of folder 06 with another value of the wall-term constant lambda, given in the environment variable `SW_LAM` (eV) |
| `src/stripes/coul_cool.py` | cooling and quench of the stripe glass without the wall term (sets WN1, WN1m) |
| `src/stripes/coul_run.py` | runs a program of folders 06, 08 or 16 (`sw_cool`, `dos_moves`, `dos_hw`, `multi_moves`, `multi_merge`) with the wall term switched off. Imported by `coul_cool.py` |
| `data/stripes/set_<set>.json` (10 files) | options of the stripe sets as written by `sw_cool.py`: lattice size, schedule, md5 sum of the table file, lambda, nu_0, x, program stamps, first seed, number of realizations |
| `data/stripes/cool_numbers_20261126-141940.json` (18 kB) | numbers of the cooled stripe sets WT2 + WT2x, WT1 + WT1x, WB1 + WB1x, WT2, WT2x: energies per hole, wall fillings, acceptance, spacings of neighbouring holes, density of one-hole moves (key `local_moves_01_10K`) |
| `data/loops/cool_table_cooled_*.md`, `cool_table_quenched_*.md` (7 files) | text tables of the loop sets after the cooling and after the two quenches: wall filling, shares of long and short walls, walls per realization, largest wall, wall sites per Cu, frustrated bonds, holes on two or more walls, energy per Cu, md5 sum of the table file. "Kernel" in these tables is the table file of the interaction. "Deep quench" is the second quench of folder 10 |

The three programs import the programs of folders 06, 08 and 16 through path lines relative to their own location.

## How to run

`<07>` = `../07_Fig8_SecIVA_coulomb_pseudopotential/data`. `<06src>` = `../06_Fig7_SecIVA_stripe_glass_annealing/src`. `<08src>` = `../08_Fig9_SecIVA-B_stripe_glass_densities/src`. Each cooling command is followed by the count of the moves of the set, `python3 <08src>/dos_moves.py --set output/<set> --cores 16 --tag <set> --out output/<set>` (for the sets without the wall term: `python3 src/stripes/coul_run.py dos_moves` with the same arguments).

| Set | Cooling command |
|---|---|
| WB1rc, WB1rc47, WB1p4, WB1nl, WT1, WT2 | step 1 of the README of folder 06 with the table and the schedule of the set |
| WB1m | `python3 <06src>/sw_cool.py --table <07>/tables_L200_switch.bin --out output/WB1m --mode 1 --nsweeps 26073 --T0 0.33 --T1 1e-4 --nsamp 128 --seed0 1 --cores 128` |
| WB1h66 | the same with `--mode 0 --nsweeps 28304 --T0 0.66` and `--out output/WB1h66` |
| WN1, WN1m | `python3 src/stripes/coul_cool.py --table <07>/tables_L200_switch.bin --out output/WN1 --mode 0 --nsweeps 26073 --T0 0.33 --T1 1e-4 --nsamp 128 --seed0 1 --cores 128`, and with `--mode 1` for WN1m |
| WT120, WT120s | `SW_LAM=0.37 python3 src/stripes/cool_lam.py --table <Thomas-Fermi table at 120 x 120> --out output/WT120 --mode 0 --nsweeps 20000 --T0 0.05 --T1 1e-4 --nsamp 1024 --seed0 1 --cores 128`, and with `SW_LAM=0.222` for WT120s |

The Thomas-Fermi table at 120 x 120 (md5 f687d37ea726acb8c8464d28803e58e5 in `data/stripes/set_WT120.json`) is not included. It is written by the table program of the loop-glass programs, which follow in a later release.

## Requirements

Python 3 with numpy and numba, and the programs of folders 06, 08 and 16.

## Status

The three programs of `src/stripes/` ran in the runs of 2026-11-26 from a folder that held copies of the programs of folders 06 and 08. For this release their path lines were changed so that they import these programs from folders 06, 08 and 16, and their header comments were shortened. They have not been executed in this form. The tables of `data/` are copies of files written by the programs of the original runs.

## Not included

- The sample files, move lists and logs of the control sets.
- The programs of the loop glass, which follow in a later release, and the move lists of the loop controls.
- Other programs of the control runs that give no number quoted here (pilots of the accepted share of moves, consistency checks, survey figures, recounts by second programs).
