# 04. Energy of a wall with several holes: DMRG on a 12 x 6 cluster (Fig. 4, Sec. II, and the wall parameters nu_0, lambda of Sec. IV A)

DMRG is the density-matrix renormalization group, a variational method for low-dimensional quantum lattices. Its accuracy parameter is the bond dimension chi (the matrix size of the state). The discarded weight is the truncation error of a sweep.

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:nuc` is Fig. 4, `eq:HtJz` is Eq. (8)). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/` or `figures/`.

## Reproduces

"Measured" runtimes are wall times of the re-run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the logs of the production jobs of 2026-10-23 and 2026-10-24. f is the wall energy per wall site in units of t_1.

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Wall energy per wall site against filling | Fig. 4 (p. 4), file `fig_f_Nh_tJ_vs_tJz_20261025-131000` | 14 points with error bars | `src/fig_nuc.py` | `data/wall_energy_tJ_tJz_12x6.csv` | `python3 src/fig_nuc.py` | 0.4 s (measured) |
| "12 x 6 cluster (L_x = 12) with the Neel pattern frozen on its edges in phase (no wall) or in antiphase (one wall)", parameters of the paper | caption of Fig. 4 | task fields `geom` box, `Lx` 12, `Ly` 6, `sector` in or anti, `t2` -0.17, `t3` 0.1, `J` 0.3255813953 = 0.14/0.43 | `src/make_tasks_tjz.py` (t-J_z list) | `data/tjz_tasks.json`, `data/tj_tasks.json` | `python3 src/make_tasks_tjz.py output 20261023-231500` | 0.04 s (measured) |
| t-J curve (red squares), N_h = 0 to 7 | Fig. 4 | f = +0.06107, +0.04295, +0.02478, +0.00804, -0.00212, -0.00547, -0.00303, +0.00449. Error bars 0, 0.00001, 0.00009, 0.00047, 0.0027, 0.0031, 0.0041, 0.007 | `src/analyze_tj.py` | `data/tj/` (input), `data/tj_analysis_20261025.txt` lines 22 to 29 (stored output) | `python3 src/analyze_tj.py` | 0.1 s (measured) |
| t-J_z curve (blue circles), "with N_h = 0 to 7 holes" | Fig. 4 and its caption | six points: f = +0.1086, +0.0656, +0.0274, +0.0032, -0.0066, -0.0004 at N_h = 1, 2, 3, 4, 5, 7. Error bars 0, 0, 0.0021, 0.0008, 0.0018, 0.005 | `src/analyze_tjz.py` | `data/tjz/` (input). The six values are stored in `data/wall_energy_tJ_tJz_12x6.csv` | `python3 src/analyze_tjz.py data/tjz` | 0.1 s (measured) |
| "The lowest energy over the spin sectors and three starting states is extrapolated in the discarded weight" | caption of Fig. 4 | rule of both analysis scripts, see "Model and method" | `src/analyze_tj.py`, `src/analyze_tjz.py` | `data/tj/`, `data/tjz/` | as above | as above |
| "nu_c = 0.36 (t-J_z)", "changes sign between nu = 1/3 and 5/12" | caption of Fig. 4, and unnumbered, p. 4 | f(4) = +0.0032, f(5) = -0.0066. First zero by linear interpolation: nu_c = 0.3605, printed by the script | `src/analyze_tjz.py` | `data/tjz/` | as above | as above |
| "nu_c = 0.32 (t-J)", "between nu = 1/4 and 1/3" | caption of Fig. 4, and unnumbered, p. 4 | f(3) = +0.00804, f(4) = -0.00212. First zero: nu_c = 0.3159 | `src/analyze_tj.py` | `data/tj_analysis_20261025.txt` line 30 | as above | as above |
| "wall becomes energetically favorable at a hole filling of about one third" | abstract and introduction (p. 1), p. 4 | nu_c = 0.3159 (t-J) and 0.3605 (t-J_z) | as above | as above | as above | as above |
| "This is consistent with Ref. [8]" (Chernyshev, White and Castro Neto, 2002) | unnumbered, p. 4 | none. A comparison with the cited work. This folder holds no computation of the comparison. The t-J_z task list contains a group (label prefix `cwcn11x8`) that repeats a calculation of that work on an 11 x 8 cylinder. Its results are not included and the paper does not quote them | none | none | none | none |
| "the three t-J points closest to the minimum give nu_0 = 0.42 and lambda = 0.37 eV" | unnumbered, p. 6 (Sec. IV A) | three-point parabola through the t-J points N_h = 4, 5, 6, evaluated by hand below. No script evaluates it. From the three values rounded to four decimals: nu_0 = 0.423, lambda = 0.365 eV. From the unrounded stored energies: nu_0 = 0.423, lambda = 0.358 eV | none | `data/tj_analysis_20261025.txt` lines 12 to 17 and 26 to 28 | none | none |
| The DMRG energies (production runs) | Sec. II | 68 t-J tasks and 64 t-J_z tasks at the parameters of the paper | `src/tj_dmrg_b2.py`, `src/tjz_dmrg_b2.py`, `src/run_tasks_tj.py`, `src/run_tasks_tjz.py`, `src/job_tj.sh`, `src/job_tjz.sh` | write the files of `data/tj/` and `data/tjz/` | steps 2 and 3 under "Production chain" | 4277 and 1122 core hours (recorded) |

Hand evaluations (spacing of the fillings h = 1/12, t_1 = 0.43 eV).

- nu_c, t-J: N = 3 + 0.00804/(0.00804 + 0.00212) = 3.7913, nu_c = 3.7913/12 = 0.3159.
- nu_c, t-J_z: N = 4 + 0.0032/(0.0032 + 0.0066) = 4.3265, nu_c = 4.3265/12 = 0.3605.
- Parabola f(nu) = f_0 + (lambda/2)(nu - nu_0)^2 through the t-J points N_h = 4, 5, 6 (nu = 1/3, 5/12, 1/2). Stored energy differences E_anti - E_in (lines 12 to 17 of the stored analysis output): -37.50977 + 37.48428 = -0.02549, -39.34881 + 39.28319 = -0.06562, -41.12372 + 41.08742 = -0.03630. Divided by 12: f_4 = -0.0021242, f_5 = -0.0054683, f_6 = -0.0030250.
- Second difference: f_4 - 2 f_5 + f_6 = 0.0057875. lambda = 0.0057875/h^2 = 0.8334 t_1 = 0.358 eV.
- nu_0 = 5/12 - h (f_6 - f_4)/[2 (f_4 - 2 f_5 + f_6)] = 0.41667 + 0.00649 = 0.4232.
- The same with the values rounded to four decimals (-0.0021, -0.0055, -0.0030): second difference 0.0059, lambda = 0.8496 t_1 = 0.365 eV, nu_0 = 0.4230. The glass programs of folders 06 and 10 use nu_0 = 0.42 and lambda = 0.37 eV as parameters.

## Model and method

t-J_z model, Eq. (8) of the paper at a fixed hole number: H_z = - sum_{ij, s} t_ij P c^+_{is} c_{js} P + J sum_<ij> (S^z_i S^z_j - n_i n_j/4) + sum_i (a_i S^z_i + b_i n_i).

t-J model, Eq. (B1) of the paper for one plane (no interlayer term): H = H_z + (J/2) sum_<ij> (S^+_i S^-_j + S^-_i S^+_j).

c_{is} removes an electron of spin s on site i. P forbids double occupancy. t_ij = t_1, t_2, t_3 for first, second and third neighbours. S_i is the spin-1/2 operator, n_i the electron number, J the exchange constant, <ij> nearest-neighbour bonds. The last sum of H_z is the coupling to the frozen spins described next. Units: t_1 = 1. Parameters: t_2 = -0.17, t_3 = 0.10, J = 0.14/0.43.

Cluster. L_x x L_y = 12 x 6 sites, open in both directions. On the sites just outside the four edges (the frame) sit frozen spins s_f = +-1/2 that are never removed. A frame spin next to site i adds J s_f to a_i and -J/4 to b_i (Ising coupling, also in the t-J runs). There is no hopping into the frame. Sector `in`: the frame carries one Neel pattern. No wall is forced. Sector `anti`: the frame below the line between rows 2 and 3 carries the Neel pattern and the frame above it the opposite pattern. One wall of length L_x = 12 is forced along x. For odd N_h the line on the right edge lies one row higher than on the left edge (a net step of one row, field `r_right` = 3 of the task). N_h is the number of holes.

Method. Ground state at fixed electron number and fixed total S^z (field `two_sz` = 2 S^z) with the library block2. Stages of increasing bond dimension chi: 250, 500, 1000, 2000 (t-J_z) and 250, 500, 1000, 2000, 3000 (t-J). At most 10 sweeps in the first stage and 8 in the later ones. A task stops early after at least three stages when the discarded weight is below 1e-7 and the energy changed by less than 1e-4 t_1. Starting states: two random states (seeds 1 and 2) and one state prepared by six sweeps with temporary on-site fields that are then removed (`bias`), in the main S^z sector (2 S^z = 0 for even N_h, 1 for odd N_h, and also -1 in the sector `anti`). One more random start in a neighbouring S^z sector (2 S^z = 2 or 3). t-J at N_h = 0: two random starts only. t-J_z at N_h = 0: no DMRG, the classical energy is exact (f = J/2 = 0.1628 t_1, not in the plotted table).

Analysis. For each task the energies of the last three stages (or two) are fitted linearly in the discarded weight. E_0 is the intercept. Its error is the larger of |E_0 - E(last stage)|/2 and the difference between the fits through two and through three stages. For each sector and N_h the lowest E_0 over the S^z sectors and starts is kept. Wall energy per wall site: f(N_h) = [E_anti(N_h) - E_in(N_h)]/L_x. Error bar of f: sqrt(err_anti^2 + err_in^2)/L_x. It is the extrapolation error. The spread between starts is printed in a separate column and is not added. nu = N_h/L_x. nu_c is the first zero of f by linear interpolation between neighbouring N_h.

The t-J_z point N_h = 6. Its results are stored in `data/tjz/` and step 5 prints them. The point is not in the plotted table. In the no-wall state at N_h = 6 the discarded weight does not decrease between the last two bond dimensions (5.5e-5 at chi = 1000, 5.6e-5 at chi = 2000, three starts), so the extrapolation in the discarded weight is not defined there.

## Production chain

| Step | Command | Reads | Writes | Runtime, memory |
|---|---|---|---|---|
| 1 | `python3 src/make_tasks_tjz.py output 20261023-231500` | nothing | `output/overnight_tasks_20261023-231500.json` (the list stored as `data/tjz_tasks.json`) | 0.04 s (measured 2026-12-05) |
| 2 | `mkdir -p output/logs` and `sbatch src/job_tjz.sh` after setting the account in line 3 | `data/tjz_tasks.json` | results under `output/tjz/results/overnight/` (or under `$SCRATCH_DIR/tjz`) | recorded: the 64 tasks of the paper took 1122 core hours in all, the longest task 2 h 48 min on 16 threads, largest memory of one task 8.3 GB. Array element 0 of the original job ran 6 h 40 min for its share of all 221 tasks |
| 3 | `mkdir -p output/logs` and `sbatch src/job_tj.sh` after setting the account in line 3 | `data/tj_tasks.json` | results under `output/tj/results/prod/` | recorded: 68 tasks, 4277 core hours in all, the longest task 6 h 41 min on 16 threads, largest memory of one task 17.5 GB. Array element 0 of the original job ran 11 h 4 min |
| 4 | `python3 src/analyze_tj.py` | `data/tj/` | prints (compare with `data/tj_analysis_20261025.txt`) | 0.1 s (measured 2026-12-05) |
| 5 | `python3 src/analyze_tjz.py data/tjz` | `data/tjz/` | prints | 0.1 s (measured 2026-12-05) |
| 6 | `python3 src/fig_nuc.py` | `data/wall_energy_tJ_tJz_12x6.csv` | `output/fig_nuc.pdf`, `.png` | 0.4 s (measured 2026-12-05) |

One task alone: `python3 src/tj_dmrg_b2.py "data/tj/<label>.task.json" --out output/<label>.json --scratch output/work_<label> --threads 16 --mem_gb 40`. Each array element of the original jobs used 64 cores (4 tasks x 16 threads) on AMD EPYC 7763 processors.

The original job scripts ran a self-test at the start of every array element (a check of the linear-algebra library and two small DMRG runs compared with exact diagonalization). The test chose the default engine in every production task (field `engine_choice` of the task files: engine `b2`, no preloaded library). The self-test is not included, and the job scripts of this folder start the runner with its default engine.

## Files

| File | Content |
|---|---|
| `src/tjz_lattice.py` | module: cluster geometry, frame, lists of hopping and exchange terms |
| `src/tjz_dmrg_b2.py` | DMRG of one t-J_z task (block2). Produced the t-J_z data |
| `src/tj_dmrg_b2.py` | DMRG of one t-J task (block2, field `heis` = 1). Produced the t-J data. It holds an optional Coulomb term that the tasks of the paper do not switch on |
| `src/run_tasks_tjz.py`, `src/run_tasks_tj.py` | run a task list, several tasks at a time, resumable. The entry `tp` of the runners names a driver for another library that was not used in production and is not included |
| `src/make_tasks_tjz.py` | writes the t-J_z task list |
| `src/job_tjz.sh`, `src/job_tj.sh` | job scripts (Slurm batch system, array of 8) |
| `src/analyze_tjz.py`, `src/analyze_tj.py` | extrapolation, f(N_h), nu_c. They print and write no file |
| `src/fig_nuc.py` | draws Fig. 4 |
| `data/tj/` (136 files, 2.4 MB) | t-J production: for each of the 68 tasks `<label>.json` (the task, a summary of the cluster, one entry per stage with `chi`, `E`, `dw_last` (discarded weight), sweeps, profiles `holes` and `sz` per site, times) and `<label>.task.json` (the task as run) |
| `data/tj_tasks.json` (52 kB) | the t-J task list (68 tasks). The program that wrote this list is not included. The list itself is complete |
| `data/tj_analysis_20261025.txt` (3.5 kB) | printed output of the t-J analysis of 2026-10-25 |
| `data/tjz/` (128 files, 1.7 MB) | t-J_z production at the parameters of the paper: 64 results and 64 task files |
| `data/tjz_tasks.json` (182 kB) | the full t-J_z task list (221 tasks) |
| `data/wall_energy_tJ_tJz_12x6.csv` (358 bytes) | the 14 plotted points. Columns: model, holes on the wall, wall energy per wall site in t_1, error |
| `figures/fig_f_Nh_tJ_vs_tJz_20261025-131000.pdf`, `.png` | Fig. 4 as in the paper |

Names used in the data files. Labels `tj_box12x6_<sector>_Nh<N>_s<2S^z>[_step<k>]_<start>` and `paper_box12x6_...` (the same for t-J_z, `paper` for the parameters of the paper). `step+1`: net step of the antiphase frame. `seed1`, `seed2`, `bias`: the starts. `cd` = 1: density term - n_i n_j/4 on. `heis` = 1: t-J. In `data/tjz_tasks.json` the other label prefixes are runs that the paper does not use: `nnJp`, `nnJ0.5`, `nnJ0.25` (t_1 only, three values of J), `ctrl_cd0` (density term off), `cwcn11x8` (an 11 x 8 cylinder that repeats a calculation of A. L. Chernyshev, S. R. White and A. H. Castro Neto, Phys. Rev. B 65, 214527 (2002), [doi:10.1103/PhysRevB.65.214527](https://doi.org/10.1103/PhysRevB.65.214527)).

The printed output of the t-J_z analysis of the original run was not kept. The six plotted t-J_z values are stored in the csv file, and step 5 prints them again from `data/tjz/`.

## Requirements

Python 3 with numpy. The DMRG library block2 with its Python layer pyblock2 for steps 2 and 3 (open source, repository [github.com/block-hczhai/block2-preview](https://github.com/block-hczhai/block2-preview), documentation [block2.readthedocs.io](https://block2.readthedocs.io/en/latest/), reference H. Zhai et al., J. Chem. Phys. 159, 234801 (2023), [doi:10.1063/5.0180424](https://doi.org/10.1063/5.0180424)). It is not included. matplotlib for step 6. The Slurm batch system and the account of the user's cluster for the job scripts (placeholder `<account>` in line 3). The job scripts keep the cluster commands `module purge` and `module load python` and a node-local scratch folder under `/tmp`. Versions of the cluster environment of the two production jobs: not recorded. A laptop environment kept beside the analysis holds block2 0.5.3 with numpy 1.26.4, scipy 1.17.1 and Python 3.12.12 (package list read on 2026-12-06, see `environment/README.md` at the top of the repository). It is not the environment of the production runs. The figure files of the paper were written with Matplotlib 3.10.8.

## Re-run record

On 2026-12-05 steps 1, 4, 5 and 6 were run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5.

- Step 1: the new task list is identical to `data/tjz_tasks.json` (221 tasks, same checksum).
- Step 4: `python3 src/analyze_tj.py | diff - data/tj_analysis_20261025.txt` gives no output.
- Step 5: f = +0.108588, +0.065591, +0.027356, +0.003177, -0.006562 at N_h = 1 to 5 and -0.000391 at N_h = 7, with errors 0.0021, 0.00079, 0.0018, 0.0047 at N_h = 3, 4, 5, 7, and the line "FIRST ZERO: nu_c = 0.3605". These round to the values of the csv file.
- Step 6: the new PNG equals the stored PNG in every pixel. The files differ in bytes because the stored one carries the tag of Matplotlib 3.10.8.
- Steps 2 and 3 (the DMRG production) were not re-run. The energies are quoted from the stored results of the jobs of 2026-10-23 and 2026-10-24.

## Not included

- The DMRG states (matrix-product states) of the two runs. The figure and the numbers do not need them. Steps 2 and 3 regenerate the energies (1122 and 4277 core hours as recorded).
- The results of the other task groups of the t-J_z run (314 files, 4.2 MB). The paper does not use them. Step 2 regenerates them.
