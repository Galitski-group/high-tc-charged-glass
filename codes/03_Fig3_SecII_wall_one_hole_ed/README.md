# 03. One hole at an antiphase wall: drawings and exact diagonalization (Fig. 3, Sec. II)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:walldimer` is Fig. 3, `eq:HtJz` is Eq. (8)). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/` or `figures/`.

## Reproduces

"Measured" runtimes are wall times of the re-run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the log of the production job of 2026-10-23.

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Straight wall with a static hole and with the dimer | Fig. 3(a) (p. 3), file `fig_wall_dimer_20261024-184500` | drawing, no data | `src/fig_walldimer.py` (output `fig_walldimer_a`) | none | `python3 src/fig_walldimer.py` | 0.4 s for both panels (measured) |
| Wall with a one-column step | Fig. 3(b) (p. 3), file `fig_wall_step_20261024-190500` | drawing, no data. 7 frustrated bonds are drawn in panel (b) and 6 in panel (a) | `src/fig_walldimer.py` (output `fig_walldimer_b`) | none | as above | as above |
| "The energy of the ground state per spin E_0/N = -J", the wall adds J L/2, J/2 per frustrated bond | unnumbered, p. 3, Eq. (8) | none (analytic), see "Model and method" | none | none | none | none |
| The static hole costs 2J | unnumbered, p. 3, caption of Fig. 3 | analytic. Stored check: the energy of the seed state is 2.0 J in every task of the sector `bulk` | `src/wall_ed_driver.py` | `data/prod2_results.json.jsonl`, field `E_static` | none | none |
| The dimer has the energy 3J/2 +- t and lies lower than the static hole by J/2 + t | unnumbered, p. 3, caption of Fig. 3 | analytic. Stored check of the static part: the seed energy is 1.5 J in the sector `wall0`. The term +- t is the two-site hopping problem and is evaluated by no script | `src/wall_ed_driver.py` | `data/prod2_results.json.jsonl`, field `E_static` | none | none |
| The step adds one frustrated bond | caption of Fig. 3 | analytic. Stored check: the seed energy in the sector `comp` is 1.0 J counted from the stepped empty wall, which lies J/2 above the straight one | `src/wall_ed_driver.py` | `data/prod2_results.json.jsonl`, field `E_static` | none | none |
| Wall balance and nu_c = J/(J + 2t) for t far below J | Eq. (9), p. 3 | none (analytic), see "Model and method" | none | none | none | none |
| Parameters t_1 = 0.43 eV, t_2 = -0.17 t_1, t_3 = 0.10 t_1, J = 0.14 eV | unnumbered, p. 4 | `t` = [1.0, -0.17, 0.1], `J` = 0.3255813953 = 0.14/0.43 in 83 of the 1160 tasks | `src/wall_ed_driver.py` | `data/tasks_prod2.json` | `python3 src/wall_ed_driver.py --mode tasks --set prod2 --out output/tasks_prod2.json` | seconds |
| "find B = 0.56 t_1 on a straight wall" | unnumbered, p. 4 | `B_dim` = 0.557674 (units of t_1) | `src/binding_analysis.py` from the eigenvalues written by `src/wall_ed_driver.py` | `data/prod2_results.json.jsonl` (input), `data/binding_analysis_overnight_20261024.json`, section `prod`, entry `T123 t2=-0.17 t3=0.1 J=0.32558140` | `python3 src/binding_analysis.py --prod data/prod2_results.json.jsonl --tag check` | 0.8 s (measured) |
| "and 0.66 t_1 at a step" | unnumbered, p. 4 | `B_comp` = 0.663488 (units of t_1), counted from the straight empty wall | as above | same entry | as above | as above |
| "extrapolated in string length" | unnumbered, p. 4 | basis cutoffs D' = 11, 12, 13, 14. The bulk energy and the energy at the step are extrapolated geometrically. The energy on the straight wall is the value at D' = 14. See the table of stored values below | `src/binding_analysis.py`, function `a3` | same entry, flags `extrap` and `bound` | as above | as above |
| "critical hole density nu_c about 0.25 to 0.29" | unnumbered, p. 4 | nu_c = (J/2)/B with the two values of B: 0.2454 (step) and 0.2919 (straight wall). Hand evaluation below. No script prints this range | none | the two values of B above | none | none |
| The eigenvalues behind B (production run) | Sec. II | 1160 tasks on 8 bases, 83 of them at the parameters of the paper | `src/wall_ed_driver.py`, `src/gcl2.py`, `src/run_prod2.sh` | writes `data/prod2_results.json.jsonl` (stored: job of 2026-10-23) | steps 1 to 3 under "Production chain" | whole job 1 h 58 min on one node with 128 cores (recorded) |

Hand evaluation of nu_c. J/t_1 = 0.14/0.43 = 0.325581, so J/2 = 0.162791 t_1. Step: 0.162791/0.663488 = 0.2454. Straight wall: 0.162791/0.557674 = 0.2919. In eV: B = 0.557674 x 0.43 eV = 0.240 eV and 0.663488 x 0.43 eV = 0.285 eV.

## Model and method

Model, Eq. (8) of the paper at a fixed number of holes (the term with the chemical potential is then a constant): H_z = - sum_{ij, s} t_ij P c^+_{is} c_{js} P + J sum_<ij> (S^z_i S^z_j - n_i n_j/4). c_{is} removes an electron of spin s on site i of the square lattice. P forbids double occupancy. t_ij = t_1, t_2, t_3 for first, second and third neighbours. S^z_i is the z component of the spin and n_i the number of electrons on site i. J is the exchange constant. <ij> are nearest-neighbour bonds.

Bond energies. An antiparallel bond has the energy -J/2. A parallel (frustrated) bond, or a bond that touches a hole, has the energy 0. Neel state of N = L x L sites: 2N bonds, E_0 = -J L^2, so E_0/N = -J. Straight antiphase wall of length L (a line across which the Neel pattern changes sign): L frustrated bonds, energy J L/2. Static hole on a bulk site: four antiparallel bonds removed, energy 2J. Hole on a wall site: three antiparallel bonds and one frustrated bond removed, energy 3J/2. The hole and the spin across the frustrated bond exchange places with amplitude t and without change of the exchange energy. The two levels are 3J/2 - t and 3J/2 + t (the dimer of Fig. 3(a)), so the antibonding level lies 2t above the bonding one. Wall balance for t far below J, Eq. (9): Delta E = J L/2 - N_h (J/2 + t), negative for nu = N_h/L above nu_c = J/(J + 2t). N_h is the number of holes on the wall. For t of order J and larger the paper replaces J/2 + t by the binding energy B of one dressed hole to the wall, so nu_c = (J/2)/B.

Exact diagonalization. One hole on the infinite lattice. A basis state is the position of the hole and the set F of sites whose spin differs from a reference pattern R. Three patterns are used: the Neel state (sector `bulk`), a straight wall (sector `wall0`), a wall with a one-column step (sector `comp`). The seed is the hole on one site with F empty: any site for `bulk`, a wall site for `wall0`, the corner site of the step for `comp`. The basis is every state reached from the seed by hole hops with weighted hop distance at most D. A t_1 hop counts 1, a t_2 or t_3 hop counts 3. This distance is the "string length" of the paper. States that differ by a translation (along both axes for `bulk`, along the wall for the other two, the step moving with the hole in `comp`) are one basis state, and K is the momentum of that translation. H_K(target, source) = t_type exp(i K . d), with d the translation that brings the target to its standard position. The diagonal is the Ising energy relative to the seed. The lowest eigenvalue is found with the Lanczos method (ARPACK through scipy, tolerance 1e-10). The basis is generated once with D = 14 (model `T123`, hoppings t_1, t_2, t_3) and diagonalized on the subsets D' = 11, 12, 13, 14. Each subset gives a variational upper bound.

Convergence rule (function `a3` of `src/binding_analysis.py`). The series over D' is extrapolated as a geometric series only if its steps keep one sign, the last ratio of successive steps is below 0.5, and that ratio is not larger than the one before. Otherwise the value at the largest D' is kept. The output names the two cases `extrap` and `bound`. For the hole on the straight wall the step ratios are 0.523 and 0.522, above the limit, so the value at D' = 14 is used. It is a variational upper bound of the energy, hence a lower bound of B. B on the straight wall grows by 0.0006, 0.0003 and 0.0002 over the last three cutoffs. A geometric extrapolation with the last ratio would add 0.0002.

Binding energies, all eigenvalues E counted from the seed: B = (2J + E_sp) - (3J/2 + E_wall) = J/2 + E_sp - E_wall. E_sp is the lowest bulk energy over the four momenta K = (0,0), (pi/2,pi/2), (pi,0), (pi,pi). E_wall is the lowest energy of the hole on the straight wall (`B_dim`, minimum over the momentum along the wall, found at pi/2) or of the hole at the step (`B_comp`, momentum pi). Both wall energies are counted from the straight empty wall. The energy J/2 of the step itself is therefore inside `B_comp`.

Stored values at the parameters of the paper, in units of t_1:

| Cutoff D' | E_sp, K = (0,0) | E at the step | E on the straight wall | J/2 + E_sp - E (step) | J/2 + E_sp - E (straight) |
|---|---|---|---|---|---|
| 11 | -2.8185585 | -3.3192364 | -3.2123458 | 0.6635 | 0.5566 |
| 12 | -2.8185613 | -3.3192522 | -3.2129580 | 0.6635 | 0.5572 |
| 13 | -2.8185619 | -3.3192570 | -3.2132779 | 0.6635 | 0.5575 |
| 14 | -2.8185620 | -3.3192584 | -3.2134451 | 0.6635 | 0.5577 |
| used | -2.8185621 (`extrap`) | -3.3192590 (`extrap`) | -3.2134451 (`bound`) | 0.663488 | 0.557674 |

The task set also holds the model `NN` (t_1 only, D = 16), other parameter sets of `T123` and the sector `pair` (two holes). The paper does not quote them. The analysis output holds a second estimate of nu_c that the paper does not quote either: independent holes filling the one-hole bands of the wall (functions of `src/rigid_band.py`), 0.273 with the bulk hole as reference and 0.292 with the bound pair as reference (keys `nu2_pol`, `nu2_pair`).

## Production chain

| Step | Command | Reads | Writes | Runtime, memory (recorded) |
|---|---|---|---|---|
| 1 | `python3 src/wall_ed_driver.py --mode enum --name T123_bulk_D14`, and the same with `T123_comp_D14` and `T123_wall0_D14` | nothing | `output/bases/basis_<name>.npz`, `.json` | 1953 s, 1627 s, 2425 s, one process each. Memory 5.3, 3.9, 6.8 GB |
| 2 | `python3 src/wall_ed_driver.py --mode tasks --set prod2 --out output/tasks_prod2.json` | nothing | the task list (1160 tasks, 8 bases) | seconds |
| 3 | `python3 src/wall_ed_driver.py --mode lanczos --tasks output/tasks_prod2.json --cores 120 --out output/prod2_results.json` | task list, all 8 bases | `output/prod2_results.json`, `.jsonl` | 4626 s on one node with 128 cores (32 processes for the 180 tasks with matrix size above 1e7, then 120 processes). Largest memory of one process 28.9 GB. The 83 tasks at the parameters of the paper sum to 25764 s of process time, the longest 1975 s |
| 1 to 3 | `mkdir -p output/logs` and `sbatch src/run_prod2.sh` after setting the account in line 3 | nothing | as above, under `output/prod2/` or under `$SCRATCH_DIR/prod2` | whole job 1 h 58 min |
| 4 | `python3 src/binding_analysis.py --prod data/prod2_results.json.jsonl --tag check` | the result file | `output/binding_analysis_check.json`, printed tables | 0.8 s (measured 2026-12-05) |
| 5 | `python3 src/fig_walldimer.py` | nothing | `output/fig_walldimer_a.pdf`, `.png`, `output/fig_walldimer_b.pdf`, `.png` | 0.4 s (measured 2026-12-05) |

Step 3 needs all eight bases of the task set (also `NN_bulk_D16`, `NN_comp_D16`, `NN_wall0_D16`, `NN_pair_D14`, `T123_pair_D12`). To run only the parameters of the paper, keep in the task list the 83 tasks whose `t` is [1.0, -0.17, 0.1] and whose `J` is 0.3255813953488372, and drop the tasks of the basis `T123_pair_D12` if the pair is not wanted. Step 4 run without `--ring` leaves the section `ring` of its output empty.

## Files

| File | Content |
|---|---|
| `src/gcl2.py` | module: basis generation, Hamiltonian, Lanczos |
| `src/wall_ed_driver.py` | driver: enumerates a basis, writes the task list, runs the tasks in parallel |
| `src/run_prod2.sh` | job script (Slurm batch system) of the production run |
| `src/binding_analysis.py` | convergence in D', binding energies, band-filling estimate of nu_c |
| `src/rigid_band.py` | module: band-filling functions used by `binding_analysis.py`, after A. L. Chernyshev, S. R. White and A. H. Castro Neto, Phys. Rev. B 65, 214527 (2002), [doi:10.1103/PhysRevB.65.214527](https://doi.org/10.1103/PhysRevB.65.214527) |
| `src/fig_walldimer.py` | draws the two panels of Fig. 3 |
| `data/tasks_prod2.json` (208 kB) | the 1160 tasks of the production run. Fields: `basis`, `t`, `J`, `density`, `K`, `nev`, `D`, `label` |
| `data/prod2_results.json.jsonl` (492 kB) | one json line per finished task: the task fields and `E` (eigenvalues relative to the seed, units of t_1), `Z` (weight of the seed), `Z_partner`, `N` (matrix size), `E_static` (energy of the seed in units of J, without and with the density term), `converged`, `matvecs`, `seconds`, `maxrss_GB` |
| `data/binding_analysis_overnight_20261024.json` (220 kB) | output of the analysis of 2026-10-24. Section `prod`: one entry per model and parameter set. Section `ring`: closed walls on cylinders, from a second run that the paper does not use and that is not included. Key `inputs`: the names of the two input files. Undefined entries are written as `NaN` (read by the Python module `json`, not by strict json parsers) |
| `figures/fig_wall_dimer_20261024-184500.pdf`, `.png` | Fig. 3(a) as in the paper |
| `figures/fig_wall_step_20261024-190500.pdf`, `.png` | Fig. 3(b) as in the paper |

Names used in the data files. `T123`: hoppings t_1, t_2, t_3. `NN`: t_1 only. `bulk`, `wall0`, `comp`, `pair`: the sectors defined above (`comp` for the composite of a hole and a step). `prod2`: the production task set. `D`: the cutoff D'. `density`: 1 with the term - n_i n_j/4, 0 without. `K`: momentum, for the wall sectors (0, momentum along the wall). `q` in the labels of the sector `comp`: momentum pi (1 - q).

## Requirements

Python 3 with numpy and scipy for steps 1 to 4, matplotlib for step 5. Recorded in the log of the production job: Python 3.10.10, numpy 1.26.2. The scipy version of that job is not recorded. The figure files of the paper were written with Matplotlib 3.10.8. `src/rigid_band.py` calls `numpy.trapezoid` in one function that the analysis does not use (it needs numpy 2.0 or later). The job script needs the Slurm batch system and the account of the user's cluster in line 3 (placeholder `<account>`).

Caution. `gcl2.load` reads a basis file with pickling allowed and passes a string stored in the file to `eval`. Load only basis files that you generated yourself.

## Re-run record

On 2026-12-05 steps 4 and 5 were run in a copy of this folder with Python 3.13.6, numpy 2.3.2, scipy 1.16.1 and Matplotlib 3.10.5.

- Step 4: all 5393 entries of the section `prod` of the new output equal the stored file. `B_dim` = 0.557674, `B_comp` = 0.663488, `nu2_pol` = 0.2734, `nu2_pair` = 0.2916.
- Step 5: both new PNG files equal the stored PNG files in every pixel. The files differ in bytes because the stored ones carry the tag of Matplotlib 3.10.8.
- Steps 1 to 3 (the production chain) were not re-run. The eigenvalues are quoted from the stored results of the job of 2026-10-23.

## Not included

The eight basis files `basis_<name>.npz` of the production run are not included. The three one-hole bases at the parameters of the paper have 11.0, 14.6 and 19.3 million states. Step 1 regenerates them (1953 s, 1627 s and 2425 s, one process each, up to 6.8 GB of memory per process, as recorded). The results of the run with closed walls on cylinders (section `ring` of the analysis output) are not included, and the paper does not use them.
