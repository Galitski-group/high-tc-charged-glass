# 23. Velocity of the spin polaron against the spin-wave velocity (Appendix B)

Labels (figure, equation and section numbers) are those printed in the paper. All commands are run from this folder. The scripts write into `output/` (created on demand) and never into `data/`. Units of the programs: t_1 = 1, a = 1, hbar = 1.

Appendix B states without a number that, for cuprate parameters, a hole near the minimum of its band moves slower than the spin waves, so that it cannot absorb or emit one magnon. This folder holds the calculation behind that statement: the band of one hole in the t-J model by the self-consistent Born approximation (SCBA), a standard approximation in which the hole emits and reabsorbs spin waves without crossing lines (Kane, Lee and Read, Phys. Rev. B 39, 6880 (1989), [doi:10.1103/PhysRevB.39.6880](https://doi.org/10.1103/PhysRevB.39.6880). Martinez and Horsch, Phys. Rev. B 44, 317 (1991), [doi:10.1103/PhysRevB.44.317](https://doi.org/10.1103/PhysRevB.44.317)).

## Reproduces

All values are quoted from the stored outputs of the run of 2026-10-15 in `data/`. No program of this folder was re-run for this release. Runtimes are those recorded in the stored outputs.

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| "For cuprate parameters polarons near the band minimum are slower than spin waves" | unnumbered, p. 14 | largest velocity among the states within 0.02, 0.05, 0.10 t_1 of the band minimum: 0.30, 0.47, 0.67 of the spin-wave velocity v_s. The velocity reaches v_s at 0.29 t_1 above the minimum | `src/polaron_scba.py`, then `src/polaron_band_analysis.py` | `data/numerics_scba_analysis_20261015-005500_lscoQMC_L24x4_ratios_vs_cQMC.json`, key `windows` (entries `v_over_c`), key `E_minus_Emin_lowest_with_v_gt_c_LSW` | see "Chain" | about 7 s per run, 115 s for the 16 runs (recorded) |
| "k the wave vector from a band minimum at (+-pi/2a, +-pi/2a)" | unnumbered, p. 14 | lowest quasiparticle energy at (pi/2, 3 pi/2), which is (pi/2, -pi/2): E_min = -2.534 t_1, quasiparticle weight 0.360 | as above | same file, keys `k_min`, `E_min`, `Z_root_at_min` | as above | as above |
| "one-magnon scattering is blocked" | unnumbered, p. 14 | on the momentum grid no state within 0.35 t_1 of the minimum can emit one magnon with energy and momentum conserved. The lowest state that can lies 0.374 t_1 above the minimum | as above | same file, key `windows` (entries `emission_on_grid`), key `E_minus_Emin_lowest_emitting_grid` | as above | as above |
| the same statements with the magnon energies of linear spin-wave theory | unnumbered, p. 14 | 0.36, 0.56, 0.74 of the spin-wave velocity of linear spin-wave theory at 0.02, 0.05, 0.10 t_1. The velocity reaches it at 0.224 t_1. One-magnon emission from 0.299 t_1 | an earlier version of `src/polaron_scba.py`, see "Files" | `data/numerics_scba_analysis_20261015-005500_lsco_L24x4.json` | see "Chain" | about 8 s per run, 124 s for the 16 runs (recorded) |

Parameters: t_2 = -0.17 t_1, t_3 = 0.10 t_1, J = 0.14/0.43 t_1 = 0.3256 t_1 (t_1 = 0.43 eV, J = 0.14 eV as in Sec. II). The spin-wave velocity of the first three rows is v_s = 1.6586 J a/hbar = 0.540 t_1 a/hbar, the value that the program header quotes from Jiang and Wiese, Phys. Rev. B 83, 155120 (2011), [doi:10.1103/PhysRevB.83.155120](https://doi.org/10.1103/PhysRevB.83.155120) (the number was not compared with that paper for this release). Linear spin-wave theory gives sqrt(2) J a/hbar = 0.460 t_1 a/hbar.

## Model and method

Hamiltonian: one plane of Eq. (B1), H = - sum t_ij P c^+_{is} c_{js} P + J sum_<ij> (S_i . S_j - n_i n_j/4), with t_ij = t_1, t_2, t_3 on first, second and third neighbours. P removes double occupancy, c_{is} removes an electron of spin s on site i, S_i is the spin-1/2 operator and n_i the electron number, J is the exchange between nearest neighbours <ij>.

Hole and spin waves. The electron operator is written as a spinless hole h_i and a spin boson. The spins of one sublattice are rotated by pi, the bosons are treated in linear spin-wave theory (Holstein-Primakoff bosons a_i, Bogoliubov transformation a_q = u_q alpha_q + v_q alpha^+_{-q}). This gives

H_eff = sum_k eps_0(k) h^+_k h_k + sum_q omega_q alpha^+_q alpha_q + N^(-1/2) sum_{k,q} [M(k,q) h^+_{k-q} h_k alpha^+_q + h.c.],

with the bare hole band eps_0(k) = 4 t_2 cos k_x cos k_y + 2 t_3 (cos 2k_x + cos 2k_y), the magnon energy omega_q = 2 J nu_q, nu_q = sqrt(1 - gamma_q^2), gamma_q = (cos q_x + cos q_y)/2, the coefficients u_q = sqrt((1 + nu_q)/(2 nu_q)), v_q = -sgn(gamma_q) sqrt((1 - nu_q)/(2 nu_q)), and the vertex M(k,q) = 4 t_1 (u_q gamma_{k-q} + v_q gamma_k). N is the number of sites. The points q = 0 and q = (pi, pi) are dropped.

SCBA at zero temperature for one hole. G(k, w) = 1/(w + i eta - eps_0(k) - Sigma(k, w)), Sigma(k, w) = (1/N) sum_q M(k,q)^2 G(k - q, w - omega_q). G is the Green function of the hole at the frequency w, Sigma its self-energy, eta a small broadening. Sigma at w needs G only at lower frequencies, so the equations are solved on a frequency grid by marching upward from the lowest frequency, without iteration. The quasiparticle energy E(k) is the lowest peak of the spectral function A(k, w) = -Im G/pi. It is checked against the lowest zero of w - eps_0(k) - Re Sigma(k, w). The quasiparticle weight is Z = 1/(d/dw)[w - eps_0 - Re Sigma] at E(k).

Momentum mesh. The hole momenta lie on an L x L grid shifted by (s_x, s_y) grid units, the magnon momenta on the unshifted grid. Each shift is an independent calculation. With L = 24 and the 16 shifts s_x, s_y = 0, 1/4, 1/2, 3/4 the band is known on a 96 x 96 mesh.

Velocity and emission test (`src/polaron_band_analysis.py`). v(k) = |grad E(k)| by central differences on the 96 x 96 mesh. For each energy window eps the script reports the largest v among the states with E - E_min <= eps, the fraction of the zone that these states fill (`x_enclosed`), and whether any of them can emit one magnon: min over q of [E(k - q) + omega_q] - E(k) < 0 on the grid. The reference velocity is sqrt(2) J for the value of J given on the command line. The stored file of the first three rows was made with 1.1728 J = 0.38184 t_1, so that its key `c_LSW` holds v_s = 0.540 t_1 a/hbar.

Magnon energies. In the runs of the first three rows the magnon energies are multiplied by 1.1728 = 1.6586/sqrt(2) (option `--wscale`), so that the spin waves have the velocity v_s above. The vertex is not changed. In the runs of the fourth row the magnon energies are those of linear spin-wave theory.

Parameters of the stored runs (`data/runs/*.json`): L = 24, eta = 0.01, frequency step 0.002, frequencies from -10 to -1.2 (4401 points), all in units of t_1.

## Chain

| Step | Command | Reads | Writes | Runtime (recorded) |
|---|---|---|---|---|
| 1 | for each of the 16 shifts: `python3 src/polaron_scba.py 24 0.3255813953488372 -0.17 0.1 0.01 0.002 -10 -1.2 <sx> <sy> lscoQMC_L24_s<sx>_<sy> --wscale 1.1728`, with `<sx>`, `<sy>` written as 0, 0.25, 0.5, 0.75 | nothing | `output/numerics_scba_20261015-016500_lscoQMC_L24_s<sx>_<sy>.json`, `.npz` | about 7 s per run, one process |
| 2 | `python3 src/polaron_band_analysis.py output/numerics_scba_20261015-016500_lscoQMC_L24 24 4 0.38184186046511626 lscoQMC_L24x4_ratios_vs_cQMC` | the 16 `.npz` files of step 1 | `output/numerics_scba_analysis_20261015-005500_lscoQMC_L24x4_ratios_vs_cQMC.json`, `.npz`, `.png` | not recorded |
| 1' and 2' | the same without `--wscale`, with the tag `lsco_L24_s<sx>_<sy>`, and the analysis with J = 0.3255813953488372 and the output tag `lsco_L24x4` | as above | as above | as above |

The names of the output files contain the date-time stamp that is fixed inside each script.

## Files

| File | Content |
|---|---|
| `src/polaron_scba.py` | SCBA for one hole on one shifted grid: band, weights, emission test, spectral function |
| `src/polaron_band_analysis.py` | assembles the band from the shifted grids, velocities, windows, emission test |
| `data/numerics_scba_analysis_20261015-005500_lscoQMC_L24x4_ratios_vs_cQMC.json` (16 kB), `.npz` (528 kB) | stored analysis for the runs with the spin-wave velocity v_s. The `.npz` holds the band on the 96 x 96 mesh: `k`, `v`, `coh`, `E_peak`, `E_root`, `Z_root`, `Z_lor`, `Gam`, `dem` |
| `data/numerics_scba_analysis_20261015-005500_lsco_L24x4.json` (16 kB), `.npz` (528 kB) | the same for the runs with the magnon energies of linear spin-wave theory |
| `data/runs/numerics_scba_20261015-016500_lscoQMC_L24_s*.json` (16 files, 0.7 kB each) | parameters, E_min, Z and run time of each of the 16 runs of step 1 |
| `data/runs/numerics_scba_20261015-004000_lsco_L24_s*.json` (16 files) | the same for the 16 runs of step 1' |

The runs of step 1' were made with the preceding version of the SCBA program (stamp 20261015-004000 in the file names). `src/polaron_scba.py` is that program with the two options `--wscale` and `--qcut` added. Without the options the two versions perform the same computation. They differ in the stamp of the output names and in three added keys of the json output (`wscale`, `qcut`, `n_q_dropped`).

No figure of the paper belongs to this folder.

## Requirements

Python 3 with numpy for step 1, numpy and matplotlib for step 2. The versions of the run of 2026-10-15 are not recorded.

## Not included

The 32 output files of the SCBA runs with the spectral functions (`.npz`, 1.9 MB each, 61 MB in all). Steps 1 and 1' write them again (about 2 minutes for each set of 16 runs by the recorded times).
