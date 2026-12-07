# Cluster runs

This folder holds a job-script template (`job_template.sh`) and the table of the production runs behind the results of the paper. The numbers of the table are taken from the job scripts and the job logs of the original runs. The logs themselves are not included in this release.

## Hardware

Zaratan cluster of the University of Maryland (https://hpcc.umd.edu): nodes with 128 AMD EPYC 7763 cores and 512 GiB of memory (as stated in the paper, pp. 13 to 14). Batch system: Slurm. A job that asks for `--mem=0` gets the whole memory of its node.

## Production runs

Labels are those of the paper. "Cores" is what the job asked for. "Wall time" is the measured time of the job from its log, with the time limit of the job in brackets where the job script or the submission line holds it. A time limit that is not in the records is not given. Dates are those of the logs (US Eastern time, year 2026).

| Result of the paper | Program (folder of `codes/`) | Nodes x cores | Memory | Wall time | Date |
|---|---|---|---|---|---|
| Sec. II: binding energy B = 0.56 t_1 and 0.66 t_1 of one hole on a wall, and the estimate nu_c = 0.25 to 0.29 | `03_Fig3_SecII_wall_one_hole_ed/src/wall_ed_driver.py`, job script `run_prod2.sh` | 1 x 128 | whole node. Largest process 28.9 GB | 1 h 58 min (limit 4 h): 40 min for the eight bases, 77 min for the 1160 diagonalizations | 10-23 |
| Fig. 4, t-J_z curve, nu_c = 0.36 | `04_Fig4_SecII_wall_energy_dmrg/src/tjz_dmrg_b2.py`, job script `job_tjz.sh` | array of 8 jobs, 1 x 64 each (4 tasks of 16 threads at a time) | 240 GB per job. Largest task 8.3 GB | array element 0: 6 h 40 min (limit 9 h 30 min). The 64 tasks at the parameters of the paper: 1122 core hours, longest task 2 h 48 min | 10-23 to 10-24 |
| Fig. 4, t-J curve, nu_c = 0.32. Sec. IV A: nu_0 and lambda | `04_Fig4_SecII_wall_energy_dmrg/src/tj_dmrg_b2.py`, job script `job_tj.sh` | array of 8 jobs, 1 x 64 each | 200 GB per job. Largest task 17.5 GB | array element 0: 11 h 4 min (limit 12 h). The 68 tasks: 4277 core hours, longest task 6 h 41 min | 10-24 to 10-25 |
| Fig. 7, Fig. 9 (a) circles, Fig. 9 (c): cooling of the stripe glass with the pseudopotential, 1024 realizations (sets WB1 and WB1x) | `06_Fig7_SecIVA_stripe_glass_annealing/src/sw_cool.py`, job scripts `cool_set.sh`, `cool_setx.sh` | 8 jobs, 1 x 128 each, one realization per core | whole node | 217 s for the first 128 realizations, 187 s per realization on one core. 207 s for the next block of 128 | 11-26 |
| Fig. 9 (b): cooling of the stripe glass with Thomas-Fermi, 1024 realizations (sets WT2 and WT2x) | the same, submission script `cool_submit_WT2.sh` | 8 jobs, 1 x 128 each | whole node | 431 s for 128 realizations (limit 11 min), 393 s per realization on one core | 11-26 |
| Fig. 9 (a): the four other forms of the interaction, 128 realizations each (sets WB1rc, WB1rc47, WB1p4, WB1nl) | the same | 4 jobs, 1 x 128 each | whole node | 223 s, 216 s, 210 s, 196 s | 11-26 |
| Fig. 9 (a) triangles: pair energies with nonlinear Thomas-Fermi screening | `07_Fig8_SecIVA_coulomb_pseudopotential/src/nltf_pair.py`, job script `nltf_pair_job.sh` | 1 x 128 | not recorded | 150 s (limit 11 min) | 11-26 |
| Fig. 9, all panels: one-hole moves and two-level systems of the stripe glass. Sec. IV A: lowest move of a typical realization 0.03 K and 0.2 K | `08_Fig9_SecIVA-B_stripe_glass_densities/src/dos_moves.py`, `dos_hw.py`, job script `dos_set.sh` | one job per set. 16 cores for a set of 128 realizations, 1 x 128 for a block of 896 | 16 GB asked for the 16-core jobs | 17 s and 20 s for 128 realizations on 16 cores. 43 s and 85 s for 896 realizations on 128 cores | 11-26 |
| Sec. IV B: two-level systems of two and three holes in the stripe glass (census on 1024 realizations for each potential) | `16_SecIVB-D_multihole_census/src/stripes/multi_quench.py`, `multi_moves.py`, job scripts `multi_quench.sh`, `multi_set.sh` | per block of 128 realizations: one quench job and two census jobs, 1 x 128 each. 16 blocks | whole node | quench 220 to 282 s (pseudopotential), 154 to 211 s (Thomas-Fermi). Each census job 164 to 228 s (pseudopotential), 235 to 322 s (Thomas-Fermi) | 11-26 |
| Fig. 10: the annealed straight-wall configurations of the example (7000 realizations of 120 x 120 sites) | `09_Fig10_SecIVB_stripe_one_hole_move/src/wallsea_v2.py`, job script `wallsea_prod.sh` | 1 x 128 | whole node | 23 min 51 s for the four steps of the job (limit 1 h). 429 s for the 7000 realizations of the figure | 11-15 |
| Fig. 11: cooling and quench of the loop glass with the pseudopotential, 128 realizations (set LB2) | loop-glass programs, not part of this release | 1 x 128, one realization per core | whole node | 7858 s for the job. Per realization (median): cooling 4643 s, second quench 1814 s | 11-26 |
| Fig. 12: classical one-hole moves and two-level systems of one, two and three holes of the loop glass, with the three rounds of the further quench | loop-glass programs, not part of this release | passes: 16 x 128. Quench rounds: 5 or 6 x 128 | whole nodes | pass 0: 1678 s. Quench rounds 1, 2, 3: 2083 s, 1692 s, 1534 s. Passes 1, 2, 3: 1694 s, 1683 s, 1586 s | 11-26 |
| Fig. 13: the realization of the example (set D1, seed 19) | loop-glass programs, not part of this release | 1 x 128, one realization per core, two jobs | whole node | for seed 19: cooling 20585 s, second quench 2032 s, path search 250 s | 11-24 to 11-25 |

## Runs on a laptop

These results need no cluster. Times are those of the records.

| Result of the paper | Program (folder of `codes/`) | Time | Date |
|---|---|---|---|
| Fig. 2, Sec. I, App. A: resistivity of the breathing lattice | `01_Fig1-2_SecI_AppA_breathing_lattice_transport/src/phonon_resistivity_nn.py` | 23 s, one process with 4 threads | 10-06 |
| App. B: checks of the powers and of the two-magnon amplitude | `02_AppB_spin_wave_transport/src/raman_transport.py`, `degenerate_raman.py` | 0.36 s and 0.13 s | 10-14, 10-15 |
| Sec. VII: check of the Lorentzian field distribution | `15_SecVII_universality/src/check_field_distribution.py` | 0.6 s, measured in a repeat run on 12-05. The time of the run of 12-03 that wrote the stored output is not recorded | 12-03 (stored output) |
| Sec. V and Sec. VII: spread of the tunnel splittings on the stored lists | `17_SecV_SecVII_tunnel_splitting_spread/src/tunnel_splitting_spread.py` | 8 s on one core | 12-06 |
| All figure scripts | `src/fig_*.py` of each folder | about 1 s each | |

The folders `18_SecIVA-C_glass_controls`, `22_SecV_tls_coulomb_scattering_slopes` and `23_AppB_spin_polaron_derivation_checks` hold stored outputs of further runs. Their recorded times, where a record exists, are in the `README.md` of each folder.

## The template

`job_template.sh` is a one-node Slurm script with the placeholders `<account>`, `<partition>`, `<name>`, `<hh:mm:ss>`, `<program>` and `<options>`. It was written for this release and has not been submitted in this form. The job scripts of the original runs are in the `src/` folders of `codes/`, with the account written as `<account>` and the paths made relative to the folder. Each `README.md` gives the `sbatch` line of its jobs.

The seeds of the random numbers are options of the programs (`--seed0`, the first seed of a block, and `--nsamp`, the number of realizations). The values of the production runs are in the "How to run" table of each folder.
