# 22. Slope of the scattering rate from Coulomb scattering off the two-level systems of the model glasses (Sec. V)

Labels (figure, equation and section numbers) are those printed in the paper. k_B = 1. The slope alpha is the pure number defined by hbar/tau_tr = hbar/tau_0 + alpha T, Eq. (24).

This folder backs one sentence of Sec. V that the paper states without a number: with the parameters of the model glasses the slopes come out far below one. The programs evaluate Eq. (20) system by system for the stored two-level systems of the stripe glass and of the loop glass, with the Coulomb coupling of each system.

## Reproduces

All values are quoted from the stored outputs of the run of 2026-11-26 in `data/`. No program of this folder was re-run for this release. Runtimes are those recorded in the stored outputs.

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| "for a limited class of TLSs they come out too small compared to experiment" | unnumbered, p. 11 | stripe glass with the pseudopotential, two-level systems of Eq. (14), 1024 realizations: alpha at 1 K = 0.0194, 0.0060, 0.0023, 0.0017, 0.0008, 0.0005 for t_w = 0.3, 1, 3, 10, 30, 61 meV | `src/rt_set_v6.py` with the table of `src/rt_tmatrix.py` | `data/stripes/rt_WB1pool_stls_<t_w>_20261126-032123.json`, key `quantities`, entry `alpha_at_TQ_exclswitch_tr_all`, value at T = 1 K | see "Chain" | 12 to 16 s per list (recorded) |
| the same sentence | unnumbered, p. 11 | loop glass with the pseudopotential, one-hole two-level systems, 128 realizations: alpha at 1 K = 0.0048, 0.0033, 0.0019, 0.0014, 0.0048, 0.0058 for the same six values of t_w | `src/tls_transport_loop_set.py` with the same table | `data/loops/tls_transport_LB2_20261126-152316.json`, key `hops`, entry `alpha_exact_sum_at_0.1_1_10_K` (second number) | see "Chain" | 0.5 s (recorded, after the lists are read) |
| the same sentence, Thomas-Fermi for comparison | unnumbered, p. 11 | stripe glass with Thomas-Fermi, Eq. (12): alpha at 1 K = 0.0405, 0.0036, 0.0035, 0.0048, 0.0004, 0.00002 | `src/rt_set_v6.py` | `data/stripes/rt_WT1pool_stls_<t_w>_20261126-032123.json`, entry `alpha_at_TQ_excltf_tr_all` | see "Chain" | 16 to 19 s per list (recorded) |
| "the coupling g_s does depend on the splitting for Coulombic forces, through the factor d_0s/E_s" | unnumbered, p. 11 | the coupling of each system is formed from the transition weight of its two lowest states, which carries the factor d_0/E. Mean of (d_0/E)^2 over the loop systems between 0.1 K and 10 K: 0.31, 0.067, 0.098, 0.062, 0.084, 0.092 for the six values of t_w | `src/tls_transport_loop_set.py` | `data/loops/tls_transport_LB2_20261126-152316.json`, entry `mean_(Delta/E)^2_in_window` | see "Chain" | as above |

The comparison is with the measured slope of order one cited in the paper: J. A. N. Bruin et al., Science 339, 804 (2013), [doi:10.1126/science.1227612](https://doi.org/10.1126/science.1227612), and A. Legros et al., Nat. Phys. 15, 142 (2019), [doi:10.1038/s41567-018-0334-2](https://doi.org/10.1038/s41567-018-0334-2). Every computed slope above is 0.041 or smaller.

Errors at 1 K (standard deviation over resampling of the realizations): 0.0002 to 0.0003 for the stripe glass with the pseudopotential (key `std` of the same entries), 0.0004 to 0.0010 for the loop glass (entry `alpha_1K_error`). At t_w of 30 and 61 meV the stripe values rest on 82 and 33 systems between 0.1 K and 10 K.

## Model and method

Rate, Eq. (20) of the paper averaged over the energy of the carrier with the weight -df/d xi (folder 13, check (iii)):

hbar/tau_tr - hbar/tau_0 = 2 pi N_F (1/N) sum_s g_s^2 F(E_s/T), F(x) = x/sinh x.

s runs over the stored two-level systems of one set of glass realizations. N is the number of Cu sites of all realizations of the set. N_F = 4.5 per eV per Cu is the density of states of the itinerant holes used in the programs. E_s is the splitting of system s. alpha(T) is the derivative of the right-hand side with respect to T, evaluated term by term.

Coupling. A two-level system is one localized hole with the two lowest states psi_0 and psi_1 on the sites r_i of its move. An itinerant hole scatters off the localized hole with the amplitude tau(k, k'). A localized hole displaced by R scatters with the amplitude exp(-i q . R) tau(k, k'), q = k' - k. The squared matrix element for a flip of the system, averaged over the Fermi line, is

g_s^2 = sum_ij rho_i rho_j K(r_i - r_j), rho_i = psi_1(i) psi_0(i), K(R) = << |tau(k, k')|^2 cos(q . R) >>.

The double brackets are the average over pairs of points of the Fermi line with the transport weight (column `tr_all`). For a system with two sites a distance R apart this is g_s^2 = (d_0/E)^2 [K(0) - K(R)]/2, which is the factor (d_0s/2E_s)^2 <|u_Bs - u_As|^2> of the paper. d_0 is the tunnel splitting and E the splitting of the system.

Scattering amplitude (`src/rt_tmatrix.py`). An itinerant hole cannot enter the site of a localized hole. The potential of one localized hole is u(R) = U_0 at R = 0 (U_0 = 1e4 eV stands for infinity) and u(R) = U_h(R) on the other sites within 12 lattice constants. U_h(R) is the energy of two holes at the distance R in the glass: the pseudopotential of Eq. (13) (name `switch` in the files) or Thomas-Fermi, Eq. (12) (name `tf`), read from the table of folder 07. The amplitude is computed to all orders: T = (1 - u G_0)^(-1) u, with G_0(R, R') = (1/N) sum_k exp(i k . (R - R'))/(E_F - E_h(k) + i eta), the band E_h(k) of the itinerant holes of Fig. 6, and the Fermi level for 0.075 itinerant holes per Cu (the default of the program). tau(k, k') = sum_{R, R'} exp(-i k' . R) T(R, R') exp(i k . R'). The program prints two checks: Im G_0(0, 0) against -pi N_F of the band (stored: N_F of the band 4.507 per eV per Cu), and the optical theorem.

Two-level systems that enter.

- Stripe glass: the two lowest levels of each wall hole of H_w, Eq. (14), at the hop t_w, from the lists written by `dos_hw.py` of folder 08. Systems with a splitting below 100 K enter with their exact site weights rho_i, the others with the two-site form.
- Loop glass: the two lowest levels of each localized hole hopping among the sites of its classical moves with its spins following, at the hop t. A system is counted when the charge of the hole moves by more than one half between the two states. The lists were written by the loop-glass programs.

Names of the sets in the data files. `WB1`, `WB1x`: stripe glass with the pseudopotential, realizations 1 to 128 and 129 to 1024. `WT1`, `WT1x`: the same with Thomas-Fermi. `WB1pool`, `WT1pool`: the pooled 1024 realizations. `LB2`: loop glass with the pseudopotential and the wall term of Eq. (15), 128 realizations. All sets have 200 x 200 Cu sites and x = 0.15. Coupling columns: `exclswitch` is the excluded site with the pseudopotential, `excltf` the excluded site with Thomas-Fermi, `excl` the excluded site alone.

Other quantities in the stored files. `n0` and `counted_density_0.1_to_10_K` (two-level systems per eV per Cu), `g_rms_meV` (root-mean-square coupling between 0.1 K and 10 K), the rate and alpha on ten temperatures from 0.01 K to 10 K (`T_K`), and for the loop set the value (pi^3/2) N_F n_0 g_rms^2 of Eq. (24) beside the sum (entry `alpha_phenomenological_(pi^3/2)N_F_n0_g2`). The key `status` is a fixed string that the programs write into every output. These numbers come from one program each. No second, independent program computed them.

## Chain

| Step | Command | Reads | Writes | Runtime (recorded) |
|---|---|---|---|---|
| 1 | `python3 src/rt_tmatrix.py ../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_switch.npz output --M 1000 --stamp M1000_new` | the potential table of folder 07 (arrays `Uh`, `Uh_tf`) | `output/ktable_T_M1000_new.npz` (tables K(R)) and `.json` | 96 s |
| 2 | `python3 src/rt_set_v6.py <WB1 folder>,<WB1x folder> WB1pool stls:3 output --ktables output/ktable_T_M1000_new.npz --nproc <cores>` (and the same with `stls:0.3`, `stls:1`, `stls:10`, `stls:30`, `stls:61`). This is the form of the command of the run. For the stripe lists the program takes all realizations of the list files | the lists `tls_list_*.npz` of the two blocks of realizations | `output/rt_WB1pool_stls_3_<date-time>.json`, `.npz` | 12 to 16 s per list |
| 3 | `python3 src/tls_transport_loop_set.py <LB2 folder> output/ktable_T_M1000_new.npz output` | the lists of the loop set | `output/tls_transport_LB2_<date-time>.json`, `.npz` | 0.5 s after reading |

Step 1 can be run from this release. The table of the run is stored as `data/coupling_table/ktable_T_M1000_20261126-013522.npz`, and its parameters are in the `.json` file beside it (parameters M = 1000 and MG = 4000 of the two momentum grids, eta = 0.4 meV, 441 sites of the potential, 10816 points on the Fermi line). Steps 2 and 3 can read the stored table in place of the output of step 1. They need lists that are not included, see "Not included".

## Files

| File | Content |
|---|---|
| `src/rt_tmatrix.py` | scattering amplitude of one localized hole to all orders, tables K(R) |
| `src/rt_set_v6.py` | rate and slope of one list of two-level systems of one set. Produced the stripe values. It also reads other list formats (loop lists, lists of moves of several holes). That code is kept unchanged and is not used here |
| `src/tls_transport_loop_set.py` | rate and slope of the loop set, system by system. Produced the loop values |
| `data/stripes/rt_WB1pool_stls_<t_w>_20261126-032123.json` (6 files, 63 kB each) | stored outputs for the stripe glass with the pseudopotential, t_w in meV |
| `data/stripes/rt_WT1pool_stls_<t_w>_20261126-032123.json` (6 files) | the same for Thomas-Fermi |
| `data/loops/tls_transport_LB2_20261126-152316.json` (4.9 kB) | stored output for the loop glass, one entry per hop (key in eV) |
| `data/coupling_table/ktable_T_M1000_20261126-013522.npz` (5.9 MB) | the coupling table of the run, a byte copy. Scalars `window` (100), `M` (1000), `xf` (0.075 itinerant holes per Cu). 28 arrays `K_<name>_<variant>` of shape [201, 201] in eV^2, index [R_y + window, R_x + window]. `<name>`: `excl` (excluded site alone), `exclswitch` and `excltf` (excluded site with the pseudopotential or with Thomas-Fermi, all orders), `switchT` and `tfT` (the potential alone to all orders, the site R = 0 open), `switchB` and `tfB` (first order with the same sites). `<variant>`: `tr_all` (transport weight, all pairs of points of the Fermi line), `tr_in` (pairs within one pocket), `plain_all`, `plain_in` (no transport weight). The slopes above use `K_exclswitch_tr_all` and `K_excltf_tr_all` |
| `data/coupling_table/ktable_T_M1000_20261126-013522.json` (28 kB) | parameters and checks of the stored coupling table: local Green function, amplitude of the excluded site alone (48.2 meV), couplings for a move by one site |

In the stored json files the keys `folder`, `list_file`, `tables` and `ktable` name the inputs of the run. The leading part of each path (the folder of the run on the cluster or on the workstation) was removed. No number was changed. The table named by the key `tables` (`tables_L200_switch.npz`) is the file `data/tables_L200_switch.npz` of folder 07.

## Requirements

Python 3 with numpy. `src/rt_set_v6.py` and `src/tls_transport_loop_set.py` start one process per realization. The versions of the run of 2026-11-26 are not recorded here.

## Not included

- The lists of two-level systems of the stripe glass (`tls_list_*.npz`, about 0.2 GB per set). They are written by `dos_hw.py` of folder 08 from the annealed states of folder 06.
- The lists of the loop glass. The programs that generate the loop-glass states follow in a later release.
- The curves and histograms of the run (`.npz` files beside each stored json, 1.1 MB each). Steps 2 and 3 write them again.
