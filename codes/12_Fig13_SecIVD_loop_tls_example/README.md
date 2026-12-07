# 12. One two-level system of the loop glass: a localized hole moved between two classical minima (Fig. 13, Sec. IV D, Eq. (16))

Labels (figure, equation and section numbers) are those printed in the paper. The header of the script names the figure by its LaTeX label in the LaTeX source of the paper (`fig:looptls` is Fig. 13. `eq:Eloop` is Eq. (15), `eq:phiscr` is Eq. (12), `eq:HTLS` is Eq. (16)). The command is run from this folder. The script writes into `output/` (created on demand) and never into `data/` or `figures/`. Units are CGS-Gaussian with energies in eV, k_B = 1, 1 K = 8.617333e-5 eV.

This folder holds the data of the figure, the script that redraws the figure from these data, and the model and the method in equations. The programs that generate the loop-glass states follow in a later release.

## Reproduces

"Measured" runtimes are wall times of the run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the records of the original run of realization 19 on one core.

| Printed in the paper (item or quotation) | Label | Stored value or statement | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| One localized hole of the loop glass moved between two classical minima A and B | Fig. 13 (p. 10), file `fig_loop_tls_example_move_L200_20261125-235527` | realization 19, hole number 902 of the set D1 described under "Model" | `src/fig_looptls.py` | `data/loops_thomas_fermi_long_cooling_example_move.json` | `python3 src/fig_looptls.py` | 0.3 s (measured) |
| "on 200 x 200 sites with Thomas-Fermi, Eq. (12)" | caption of Fig. 13 | `L` = 200. Table of the set: `tables_L200_tf_D1.bin` of folder `07_Fig8_SecIVA_coulomb_pseudopotential` | figure script | same file, key `L` | as above | as above |
| "(a) The move (arrow) ... numbers: hop index" | caption of Fig. 13 | `A` = (63, 63), `B` = (65, 62), `steps` (hop index, site), `region` (patch of the lattice) | figure script | same file | as above | as above |
| (b) Classical energy along the "two hops from A to B" and "two further hops at each end" | caption of Fig. 13 | `hops` = 2. The panel shows hop indices -2 to 4. The file stores -4 to 6 | figure script | same file, entries `E_K` of `steps` | as above | as above |
| "B lies 1.2 K above A" | caption of Fig. 13 | `E_K` at hop index 2 = 1.1637 K (1.0027687551e-04 eV in the program output) | figure script | same file. Program output: `data/paths_output_D1_seed19_hole902.txt` | as above | as above |
| "behind a barrier of 14.5 meV" | caption of Fig. 13 | `E_K` at hop index 1 = 168.295 K = 14.5025 meV (1.4502535839e-02 eV in the program output) | figure script | same two files | as above | as above |
| Tunneling model of a two-level system with the two classical positions A and B of the hole | Eq. (16) | analytic: eigenvalues +-E/2, E = sqrt(epsilon^2 + d_0^2). For this hole the stored record gives, for a hop t_w = 1 meV between the sites of its classical moves (definition A of folder 11): bias 1.378 K, tunnel splitting d_0 = 0.131 K, splitting E = 1.384 K, and the two lowest states are the pair A, B | none | `data/well_data_D1_s0019c22_20261125-114519.json`, key `site_model_TW1` | none | none |
| Not printed: states of the example | Eq. (15), Eq. (12) | cooling, two quenches and path search of realization 19 | not in this release | not included | none | cooling 20585 s, first quench 278 s, second quench 2032 s, path search 250 s (recorded) |

## Model

Energy of a configuration, Eq. (15), with e^2 = 14.3996 eV Angstrom:

E_loop = sum_{pairs of holes i<j} U_h(r_i - r_j) - sum_{holes i, ions l} U_s(r_i - R_l) + sum_w (lambda/(2 P_w)) (N_w - nu_0 P_w)^2.

r_i is the site of localized hole i, R_l the position of Sr ion l, w runs over the walls, P_w is the number of sites of wall w (frustrated bonds and holes), N_w the number of its holes, nu_0 = 0.42, lambda = 0.37 eV. Every site holds an Ising spin or a localized hole. The Neel label of a spin is 0 or 1 for the two antiferromagnetic patterns. A domain is a connected set of spin sites of one label. A frustrated bond is a nearest-neighbour bond between two spins of different label. A wall is the boundary between two neighbouring domains. A hole is on a wall when its spin neighbours include both labels. A hole that lies on k walls counts 1/k on each. Every localized hole must be on a wall: a change that leaves a hole off a wall is refused.

Thomas-Fermi screened energy of two unit charges at in-plane distance rho and height difference z, Eq. (12): U(rho, z) = (e^2/kappa) Int_0^infinity dq q J_0(q rho) exp(-q|z|)/(q + q_s) = (e^2/kappa) Int_0^infinity ds exp(-q_s s) (|z| + s)/(rho^2 + (|z| + s)^2)^(3/2), with q_s = 2 pi e^2 N_F/(kappa a^2) = 0.9398 per Angstrom, kappa = 30 the dielectric constant, N_F = 4.5 per eV per Cu the density of states of the itinerant holes, a = 3.80 Angstrom the lattice constant. J_0 is the Bessel function. U_h is U at z = 0, U_s is U at z = 1.84 Angstrom, each summed over 7 x 7 periodic copies of the lattice. The interaction of a hole with its own copies is a constant and is left out.

Lattice: L x L = 200 x 200 Cu sites, periodic. 6000 Sr ions (x = 0.15) over random plaquette centres, above or below the plane. 3000 localized holes (half of the doped holes), their number fixed.

Set D1, the set of this figure: 128 realizations (seeds 1 to 128) with Thomas-Fermi screening, cooled from 0.15 eV to 1e-4 eV in 100000 sweeps. The example is seed 19, hole number 902. This set has a longer cooling than the sets of Figs. 11 and 12 (from 0.30 eV in 21896 sweeps).

## Method

Cooling: sweep s of n = 100000 at T(s) = T_hi (T_lo/T_hi)^(s/n), T_hi = 0.15 eV, T_lo = 1e-4 eV. One sweep is one attempt per site. An attempt changes one label (probability 0.4), two neighbouring labels (0.2), moves a hole to a spin site within 2 or within 10 sites along each axis (0.3), or moves a hole to any site of the lattice (0.1). Metropolis acceptance. After the last sweep: a quench against single changes of the same four kinds until a round applies nothing.

Second quench: for each hole, the set of configurations reached by moving that hole with the spins around it following is searched (energy cap 0.25 eV, at most 20000 configurations). The lowest one below the present state is applied. Passes through all holes alternate with the quench against single changes until neither applies anything.

Path search, on the state after the second quench: one hole moves by hops, all other holes fixed, the spins within distance 5 of its site free. A hop goes to a nearest neighbour (the spin takes the vacated site and the other Neel label), to a diagonal neighbour or to a second neighbour along an axis (the label is kept). Configurations are taken lowest barrier first. A candidate is a move from A to B with energy between 0 and 1 meV above A, a barrier of at least 5 meV and at least 2 hops. For a candidate the program writes the energy above A after every hop from A to B, and 4 further hops beyond B and beyond A. Each further hop is the hop of lowest energy to a site the hole has not visited.

The example. The first of the two hops from A to B moves the hole by two sites along x, from (63, 63) to (65, 63). The second is a nearest-neighbour hop to (65, 62). Hop index: 0 at A, 1 to 2 on the way to B, negative before A, above 2 after B. The panel (b) is cut at hop indices -2.6 and 4.4. `E_K` is the program output in eV divided by 8.617333e-5.

Two-level system, Eq. (16): H_TLS = (epsilon/2)(|B><B| - |A><A|) - (d_0/2)(|A><B| + |B><A|), eigenvalues +-E/2 with E = sqrt(epsilon^2 + d_0^2). epsilon is the energy of B above A, d_0 the tunnel splitting.

## Files

| File | Content |
|---|---|
| `src/fig_looptls.py` | draws Fig. 13 from the json file |
| `data/loops_thomas_fermi_long_cooling_example_move.json` (3.8 kB) | read by the figure script: `L`, `A`, `B`, `hops`, `steps` (hop index, site x and y, `E_K` = energy above A in K), `region` (patch of 13 x 13 sites: labels 0 and 1 the two Neel patterns, 2 a hole, 3 the moved hole, and the Sr ions near it) |
| `data/well_data_D1_s0019c22_20261125-114519.json` (8.3 kB) | the full stored record of the example, from which the file above was cut: also `eps_K`, `barrier_meV`, the labels of the 81 free sites at A and at B, and the two lowest levels of the hole at hops of 1 and 3 meV (keys `site_model_TW1`, `site_model_TW3`: splitting `E_K`, tunnel splitting `d0_K`, bias `bias_K`). Not read by the script |
| `data/paths_output_D1_seed19_hole902.txt` (1.4 kB) | the lines of the output of the path search for this hole. First line: the meaning of the columns. Energies in eV above A. Not read by the script |
| `data/s0019.pt.paths` (147 kB) | the complete output of the path search on realization 19: 76 candidates, each with one line `CAND` (hole number, site, displacement, energy of B above A, barrier, number of hops) and one line `X` per hop. The lines of hole 902 are the file above |
| `data/s0019.dq.state` (97 kB) | realization 19 of the set D1 after the second quench, the state on which the path search ran. Format: README of folder 10 |
| `data/s0019.params`, `data/s0019.summary` | lines `key value`: the options of the cooling of realization 19 (seed, 100000 sweeps, T_hi 0.15 eV, T_lo 1e-4 eV) and its summary (energies in eV, numbers of walls and holes, seconds, checks) |
| `figures/fig_loop_tls_example_move_L200_20261125-235527.pdf`, `.png` | Fig. 13 as in the paper |

## Requirements

Python 3 with numpy and matplotlib, and the Arial font (without it Matplotlib uses its default font and the lettering changes). The figure files of the paper were written with Matplotlib 3.10.5.

## Re-run record

On 2026-12-05 `python3 src/fig_looptls.py` was run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5, with the Arial font installed. The new PNG equals the stored PNG byte for byte. The script has not been changed since.

## Not included

- The programs that cool and quench the loop glass and search the paths. They follow in a later release.
- The other result files of the set D1 (128 realizations, about 10000 files). Of realization 19 the state after the second quench, the options, the summary and the output of the path search are in `data/`.
- The table file of the Thomas-Fermi potential: it is `data/tables_L200_tf_D1.bin` of folder 07.
