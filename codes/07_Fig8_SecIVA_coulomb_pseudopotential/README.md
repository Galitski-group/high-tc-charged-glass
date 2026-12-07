# 07. Coulomb interaction of the glasses: Thomas-Fermi table and the pseudopotential (Fig. 8, Sec. IV A, Eqs. (11) to (13))

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:coulomb` is Fig. 8, `eq:phi0` is Eq. (11), `eq:phiscr` is Eq. (12), `eq:phipp` is Eq. (13), `fig:dosstraight` is Fig. 9). All commands are run from this folder. The figure script writes into `output/` (created on demand). For the table programs give an output prefix in `output/`. No script writes into `data/` or `figures/`. Units are CGS-Gaussian with energies in eV and lengths in Angstrom or in units of the lattice constant a = 3.80 Angstrom.

## Reproduces

"Measured" runtimes are wall times of the runs of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the logs of the original runs.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Energy of two wall holes against their distance | Fig. 8 (p. 6), file `fig_coulomb_pseudopotential_20261126-141846` | three curves: bare Coulomb (dotted), Thomas-Fermi (dashed), pseudopotential (solid). kappa = 30. Vertical line at r_c | `src/fig_coulomb_pseudopotential.py` | `data/tables_L200_switch.npz` | `python3 src/fig_coulomb_pseudopotential.py` | 0.5 s (measured) |
| Bare Coulomb, phi_0(q, z) = 2 pi exp(-q\|z\|)/q | Eq. (11) | in real space 1/d: the terms `pref / r` and `pref / d` | `src/make_pseudopotential_tables.py` | none | step 2 of "How to run" | 0.1 s (measured) |
| Thomas-Fermi, phi_TF(q, z) = 2 pi exp(-q\|z\|)/(q + q_s), q_s = 2 pi e^2 N_F/(kappa a^2) | Eq. (12) | q_s = 0.939841 per Angstrom, q_s a = 3.5714, with N_F = 4.5 per eV per Cu. Real-space form on the periodic lattice: see "Model" | functions `u_h`, `u_s_quad`, `u_s_far` and the image sums of `src/check_pseudopotential_tables.py` (independent evaluation). The program that wrote the table file is not included, see "Not included" | `data/tables_L200_tf_D1.bin` (header and entries) | step 3 of "How to run" | 0.8 s per table (measured) |
| "z = 0 for phi_ij and z = 1.84 Angstrom for phi_il", "we shall adopt the value of 30" | unnumbered, p. 6 | header of every table file: a = 3.80 Angstrom, kappa = 30, N_F = 4.5, z = 1.84 Angstrom, q_s. e^2/(kappa a) = 14.3996/(30 x 3.80) eV = 126.31 meV | `src/check_pseudopotential_tables.py` (prints and tests the header) | the six files `data/tables_L200_*.bin` | step 3 | 0.8 s per table (measured) |
| Pseudopotential, phi = w phi_0 + (1 - w) phi_TF, w = exp(-d^2/r_c^2) | Eq. (13) | `nh = (1 - w(r)) * uh + w(r) * pref / r`, `ns = (1 - w(d)) * us + w(d) * pref / d`, `w = exp(-(x / rc) ** p)` with p = 2 | `src/make_pseudopotential_tables.py` | `data/tables_L200_switch.bin`, `.npz` | step 2 | 0.1 s (measured) |
| "r_c = 3.65 a is the mean distance between the itinerant holes" | unnumbered, p. 6 | default `--rc` = 1/sqrt(0.075) = 3.6515, the mean spacing at 0.075 itinerant holes per Cu. Stored as `rc` = 3.6514837167 | `src/make_pseudopotential_tables.py` | `data/tables_L200_switch.npz`, array `rc` | step 2 | as above |
| "explicitly verified using six different choices of Coulomb" | unnumbered, p. 6, and Fig. 9(a) (p. 7) | six table files, listed under "Model". The densities computed with them are in folder `08_Fig9_SecIVA-B_stripe_glass_densities` | `src/make_pseudopotential_tables.py`, `src/nltf_pair.py`, `src/nltf_table.py` | the six files `data/tables_L200_*.bin` | steps 2, 2', 4, 5 | step 4: 150 s on 128 cores (recorded) |
| Not printed: check that the tables agree with Eqs. (11) to (13) | check of Eqs. (11) to (13) | largest difference between the table and the closed forms: 2.4e-14 eV (two holes), 4.2e-15 eV (hole and Sr ion). Verdict line "table agrees with the definition" for the four pseudopotential tables | `src/check_pseudopotential_tables.py` | `data/tables_L200_switch.bin`, `_p4`, `_rc258`, `_rc471` | step 3 | 0.8 s per table (measured) |

Numbers of the tables that the paper does not quote: two holes one, two, three sites apart repel by 126.3, 63.2, 42.1 meV (bare Coulomb), 6.80, 1.08, 0.34 meV (Thomas-Fermi), 117.7, 47.1, 21.6 meV (pseudopotential).

## Model

All potentials multiply e^2/kappa. e is the electron charge, kappa = 30 the dielectric constant, a = 3.80 Angstrom the lattice constant, e^2 = 14.3996 eV Angstrom. q is the in-plane wave vector, r the in-plane distance of the two charges, z their height difference (0 for two holes, 1.84 Angstrom for a hole and a Sr ion), d = sqrt(r^2 + z^2).

Bare Coulomb, Eq. (11): phi_0(q, z) = 2 pi exp(-q|z|)/q. In real space phi_0(r, z) = 1/d.

Thomas-Fermi, Eq. (12): phi_TF(q, z) = 2 pi exp(-q|z|)/(q + q_s), q_s = 2 pi e^2 N_F/(kappa a^2). N_F = 4.5 per eV per Cu is the density of states of the itinerant holes used in the programs. q_s = 2 pi x 14.3996 x 4.5/(30 x 3.80^2) = 0.9398 per Angstrom, q_s a = 3.571. In real space, from 1/(q + q_s) = Int_0^inf ds exp(-(q + q_s) s):

phi_TF(r, z) = Int_0^inf ds exp(-q_s s) (|z| + s) / (r^2 + (|z| + s)^2)^(3/2).

For z = 0 this is phi_TF(r, 0) = 1/r - (pi q_s/2) [H_0(q_s r) - Y_0(q_s r)], with H_0 the Struve function of order zero and Y_0 the Bessel function of the second kind of order zero.

Pseudopotential, Eq. (13): phi = w phi_0 + (1 - w) phi_TF, w = exp(-(d/r_c)^p), with r_c = a/sqrt(0.075) = 3.6515 a and p = 2. In the file names of the tables this potential is called "switch".

Tables on the periodic lattice. L x L sites with L = 200. `Uh[dy, dx]` is the energy in eV of two holes displaced by (dx, dy), with `Uh[0, 0] = 0`. `Us[dy, dx]` is the energy of a hole at site (px + dx, py + dy) and a Sr ion over the plaquette centre (px + 1/2, py + 1/2), so its in-plane separation is (dx - 1/2, dy - 1/2).

- Thomas-Fermi table: the separation is folded to the nearest periodic image. The real-space form above is summed over the 7 x 7 images of the folded separation (shifts by m L and n L with m, n = -3 .. 3). The images of a hole itself are left out (a constant).
- Pseudopotential tables (`make_pseudopotential_tables.py`): entry by entry U = [1 - w(x)] U_TF + w(x) e^2/(kappa x), with x = r for two holes and x = d for a hole and a Sr ion, both from the nearest image. U_TF is the periodic Thomas-Fermi table. The bare term is not summed over images.
- Nonlinear Thomas-Fermi table (`nltf_pair.py`, `nltf_table.py`): itinerant carriers of density n(r) >= 0 with mean n_0 = 0.075 per Cu, kinetic energy density n^2/(2 N_F), the unscreened law e^2/(kappa r) between all charges, a uniform neutralizing background. For fixed external charges the functional F[n] = Int d^2r (n - n_0)^2/(2 N_F) + (Coulomb energy of n - n_0 with itself and with the external charges) is minimized with the bound n >= 0. Pair energy of two holes U_h(d) = e^2/(kappa d) + F[two holes] - 2 F[one hole], and likewise for a hole and a Sr ion. The table is U = g U_TF with g = (nonlinear pair energy)/(linear Thomas-Fermi pair energy) at every lattice displacement up to 14 a, and a constant g beyond (8.8245 for two holes, 2.9847 for a hole and a Sr ion). It is a pair approximation: the nonlinear energy of many charges is not a sum over pairs.

Fig. 8 draws the closed forms of the infinite plane. The markers sit on the closed forms at r = 1 .. 10 a. The table enters the figure through a test only: the script stops if a closed form differs from the tabulated value by 5e-3 meV or more at these ten points.

Six tables (the six choices of Coulomb of the paper) and the sets of folders 06 and 08 that use them:

| Table file in `data/` | Interaction | md5 | Sets |
|---|---|---|---|
| `tables_L200_tf_D1.bin` | Thomas-Fermi | eac7979dde24fd0e8f5625376684f7a1 | WT2, WT2x, WT1, WT1x |
| `tables_L200_switch.bin` | pseudopotential, r_c = 3.65 a, p = 2 | 47c76fe94c761c3051ce803f00e4422f | WB1, WB1x |
| `tables_L200_switch_rc258.bin` | pseudopotential, r_c = 2.581989 a | fb9288ec8ce609e4d48db1487e47f245 | WB1rc |
| `tables_L200_switch_rc471.bin` | pseudopotential, r_c = 4.714045 a | 02a8693f28c70ca003214a2ad3e33224 | WB1rc47 |
| `tables_L200_switch_p4.bin` | pseudopotential, r_c = 3.65 a, p = 4 | 91de5e2524c1562515b3f15eefb0b107 | WB1p4 |
| `tables_L200_nltf.bin` | nonlinear Thomas-Fermi pair energies | 163f7110fbb3490f9c97fc74a83d8218 | WB1nl |

The md5 sums equal the entries `table_md5` of the options files of the sets. r_c = 2.58 a and 4.71 a are a/sqrt(0.15) and a/sqrt(0.045). The same Thomas-Fermi and pseudopotential tables are used by the loop glass of folders 10 to 12. "D1" in the name of the Thomas-Fermi table is the name of the loop-glass set for which the file was first written.

## Files

| File | Content |
|---|---|
| `src/make_pseudopotential_tables.py` | pseudopotential tables from the Thomas-Fermi table |
| `src/check_pseudopotential_tables.py` | independent check of a table against the closed forms. No table enters the reference. It evaluates the periodic Thomas-Fermi table itself and then applies the weight w |
| `src/nltf_pair.py`, `src/nltf_pair_job.sh` | pair energies with nonlinear Thomas-Fermi screening, and the Slurm job script (Slurm: the batch system of the cluster) |
| `src/nltf_table.py` | the nonlinear Thomas-Fermi table from those pair energies and the Thomas-Fermi table |
| `src/fig_coulomb_pseudopotential.py` | draws Fig. 8 |
| `data/tables_L200_*.bin` (six files, 640 kB each) | the six tables, binary format PWTB, little-endian: 4 bytes `PWTB`, int32 L, five doubles (a in Angstrom, kappa, N_F per eV per Cu, z in Angstrom, q_s per Angstrom), then L*L doubles `Uh`, then L*L doubles `Us`, index `dy*L + dx`, eV |
| `data/tables_L200_switch.npz` (746 kB) | numpy archive with the plain arrays `Uh`, `Us` (pseudopotential), `Uh_tf`, `Us_tf` (Thomas-Fermi), `rc`, `p`, `L`. Read by the figure script |
| `data/nltf_table_L128_N1024.json` (226 kB) | output of `nltf_pair.py` for the table of the paper: `constants`, and under `grids` the pair energies (linear and nonlinear, meV) of two holes (`pairs`) and of a hole and a Sr ion (`ions`) on a box of 128 a with 1024 x 1024 nodes |
| `figures/fig_coulomb_pseudopotential_20261126-141846.pdf`, `.png` | Fig. 8 as in the paper |

## How to run

Replace `<account>` and `<partition>` by the allocation and the partition of your cluster.

| Step | Command | Reads | Writes | Runtime, memory |
|---|---|---|---|---|
| 1 | `python3 src/fig_coulomb_pseudopotential.py` | `data/tables_L200_switch.npz` | `output/fig_coulomb_pseudopotential.pdf`, `.png` | 0.5 s (measured) |
| 2 | `mkdir -p output` and `python3 src/make_pseudopotential_tables.py data/tables_L200_tf_D1.bin output/tables_L200_switch` | the Thomas-Fermi table | `output/tables_L200_switch.bin`, `.npz`, prints the md5 | 0.1 s (measured) |
| 2' | the same with `--p 4` (prefix `output/tables_L200_switch_p4`), `--rc 2.581989` (`..._rc258`), `--rc 4.714045` (`..._rc471`) | the same | the three other pseudopotential tables | 0.1 s each (measured) |
| 3 | `python3 src/check_pseudopotential_tables.py data/tables_L200_switch.bin xf 2 data/tables_L200_switch.npz`. For the other tables: `tables_L200_switch_p4.bin xf 4`, `tables_L200_switch_rc258.bin 2.581989 2`, `tables_L200_switch_rc471.bin 4.714045 2` | the table | prints the comparison and a verdict line | 0.8 s per table (measured) |
| 4 | `sbatch --account=<account> -p <partition> src/nltf_pair_job.sh` | nothing | `output/nltf_table_L128_N1024.json` | 150 s on 128 cores (recorded). Memory not recorded |
| 5 | `python3 src/nltf_table.py data/nltf_table_L128_N1024.json data/tables_L200_tf_D1.bin output/tables_L200_nltf` | the two files | `output/tables_L200_nltf.bin`, `.npz`, prints the md5 | 0.1 s (measured) |

## Requirements

Python 3 with numpy and scipy, matplotlib for the figure. Versions in the records: numpy 2.2.6 and scipy 1.15.3 on the cluster. The figure files of the paper were written with Matplotlib 3.10.5.

## Re-run record

On 2026-12-05 these commands were run in a copy of this folder with Python 3.13.6, numpy 2.3.2, scipy 1.16.1 and Matplotlib 3.10.5.

- Step 1: no assertion error. The new PNG equals the stored PNG byte for byte. The new PDF differs in the line of the creation date only. Since that run only comment lines of the script were changed (folder names). It was not run again after that change.
- Steps 2 and 2': the four new pseudopotential tables have the md5 sums of the stored files (47c76fe9.., 91de5e25.., fb9288ec.., 02a8693f..). Since that run one comment line of `make_pseudopotential_tables.py` was changed. It was not run again after that change.
- Step 3 for the four pseudopotential tables: verdict line "table agrees with the definition". Largest differences 2.4e-14 eV (two holes) and 4.2e-15 eV (hole and Sr ion). "npz arrays equal the bin arrays bit for bit: True". Because the reference of this check contains its own periodic Thomas-Fermi sum with the weight 1 - w, the agreement also tests the entries of the Thomas-Fermi table. Since that run one comment line of `check_pseudopotential_tables.py` was changed. It was not run again after that change.
- Step 5: the new table has the md5 of the stored file (163f7110..). `nltf_table.py` has not been changed since.
- Step 4 was not re-run. `data/nltf_table_L128_N1024.json` is the output of the run of 2026-11-26.

## Not included

- The program that wrote `data/tables_L200_tf_D1.bin`. It is the table program of the loop-glass programs, which follow in a later release. The table is included as data. Its definition is given under "Model", and `src/check_pseudopotential_tables.py` evaluates the same periodic table independently in Python.
- The folder `output/nltf_table_L128_N1024_parts/` of step 4 (finished solves of the nonlinear problem). Step 4 writes it again.
- Programs that give no number of the paper: a screening by the polarization of the hole pockets that was not used, a transform of the tables to wave-vector space, and the convergence studies of the nonlinear pair energies.
