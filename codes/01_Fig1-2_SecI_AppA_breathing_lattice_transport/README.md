# 01. Electron transport in the breathing lattice (Figs. 1 and 2, Sec. I, Appendix A)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name figures and equations by their LaTeX labels in the LaTeX source of the paper (`fig:breathing` is Fig. 1, `fig:rho_lowT` is Fig. 2, `eq:rho` is Eq. (6)). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/` or `figures/`. k_B = 1.

## Reproduces

"Measured" runtimes are wall times of the re-run of 2026-12-05 described under "Re-run record". "Recorded" runtimes are taken from the record of the original run.

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Snapshot of the breathing lattice | Fig. 1 (p. 2), file `fig_breathing_lattice_20261006-114000` | drawing of one thermal snapshot, 10 x 10 sites | `src/fig_breathing_lattice_from_data.py` (from the stored snapshot), `src/fig_breathing_lattice.py` (from the random seed 3) | `data/breathing_lattice_snapshot.npz` | `python3 src/fig_breathing_lattice_from_data.py` or `python3 src/fig_breathing_lattice.py` | 0.4 s each (measured) |
| Low-temperature resistivity | Fig. 2 (p. 3), file `fig_rho_lowT_zoom_20261006-180029` | frozen-lattice line, quantum-phonon curve, cutoff line at 76 K (computed by the figure script from the stored curve and printed on the figure) | `src/fig_rho_lowT.py` | `data/phonon_resistivity_nn_p0.15_xi0.543_K4.56_20261006-170556.npz` | `python3 src/fig_rho_lowT.py` | 0.4 s (measured) |
| Data of Fig. 2 and all numbers below | Eqs. (A1), (A5), Sec. I, Appendix A | Boltzmann equation on the Fermi surface, frozen lattice and quantum phonons, 100 temperatures from 3 K to 1000 K | `src/phonon_resistivity_nn.py` | writes the `.npz` and `.json` files of `data/` (stored: run of 2026-10-06) | `python3 src/phonon_resistivity_nn.py` | 22.8 s (measured), 23 s (recorded 2026-10-06) |
| Closed form of the sheet resistance | Eq. (6), Eq. (A4) | the numerical slope of rho(T) for the frozen lattice divided by the closed form is 0.9999903 | `src/phonon_resistivity_nn.py` | `.json` file, keys `slope_cl_numeric_h_e2_per_K`, `slope_cl_closed_form`, `ratio` | as above | as above |
| "we set the filling 0.85 electrons per site, eps_F about -0.30 t" | unnumbered, p. 2 | eps_F = -0.12760 eV = -0.2967 t | `src/phonon_resistivity_nn.py` | `.json` file, keys `ne`, `EF_eV`, `t` | as above | as above |
| Coefficient 5/4 | Eq. (7) | 1/(4F) = 1.266 with F = 0.19748 | `src/phonon_resistivity_nn.py` | `.json` file, key `F` | as above | as above |
| Coefficient 6.4 | Eq. (7) | hbar/(tau_tr T) = 2.0392 at 300 K, divided by t/(K xi^2) = 0.3203, gives 6.37 | `src/phonon_resistivity_nn.py` | `.json` file, key `hbar_over_tau_tr_300K_over_T` | as above | as above |
| "the resistivity bends over near T ~ hbar sqrt(K/M)/2, about 100 K" | unnumbered, p. 2 | 2 hbar sqrt(K/M) = 34.62 meV, so hbar sqrt(K/M)/2 = 8.66 meV = 100.4 K | `src/phonon_resistivity_nn.py` | `.json` file, key `hbar_omega_max_meV` | as above | as above |
| "falls as a power law (T^3 in this model) below" | unnumbered, p. 2 | local exponent d ln rho/d ln T = 2.73, 2.99, 3.40, 3.47 at 5, 10, 20, 50 K | `src/phonon_resistivity_nn.py` | `.json` file, key `logslope_at` | as above | as above |
| Parameters t = 0.43 eV, xi = a/7 = 0.54 Angstrom, K = 7.3e4 dyn/cm, Cu mass, 0.85 electrons per site, planes 6.6 Angstrom apart | caption of Fig. 2 (p. 3) | constants of the script: `t`, `a` = 3.80 Angstrom, `xi` = a/7 = 0.543 Angstrom, `K`, `M`, `ne`, `d_c` | `src/phonon_resistivity_nn.py` | `.json` file, keys `t`, `xi`, `K_dyn_cm`, `M_amu`, `ne` | as above | as above |
| Spring constant K = 7.3e4 dyn/cm | caption of Fig. 2 (p. 3) | `k1_eff` = 4.5439 eV/Angstrom^2 = 7.28e4 dyn/cm, the effective nearest-neighbour Cu-Cu spring of a spring model of the CuO2 plane. Constant of the transport script: `K` = 7.3e4 dyn/cm | `src/cuo2_springs.py` | `data/cuo2_springs_20260910-201512.json`, key `k1_eff` | `python3 src/cuo2_springs.py` | not recorded (estimate: under one minute) |
| Born kernel of the frozen lattice, rate, densities, closed form | Eqs. (A1) to (A4) | none (formulas of the script): implemented with s = 1 (kernel) and with the complete elliptic integrals (closed form) | `src/phonon_resistivity_nn.py` | none | as above | as above |
| "At eps_F = -2t we find F = 0.1995 and hbar/tau_tr = 4.29 w_t^2/t" | unnumbered, p. 14 | none stored. Hand evaluation of the closed form, Eq. (A4), below: 0.1995 and 4.288. No script of this folder evaluates it at eps_F = -2t | none | none | none | none |
| Kernel with quantum phonons | Eq. (A5) | none (formula of the script): weight s(z) = z^2/sinh^2 z, function `sfun` | `src/phonon_resistivity_nn.py` | none | as above | as above |
| "numerically on 1440 points of the Fermi surface" | unnumbered, p. 14 | `NPHI` = 1440 | `src/phonon_resistivity_nn.py` | `.json` file, key `NPHI` | as above | as above |
| "With s = 1 the solution reproduces Eq. (6) to 1e-5" | unnumbered, p. 14 | `ratio` = 0.9999903 | `src/phonon_resistivity_nn.py` | `.json` file, key `ratio` | as above | as above |
| "equals 0.30, 0.50 and 0.90 of the linear law at 76, 106 and 289 K" | unnumbered, p. 14 | 106.05 K and 288.76 K are stored. 76 K is computed by the figure script by linear interpolation of the stored curve and printed on the figure | `src/phonon_resistivity_nn.py`, `src/fig_rho_lowT.py` | `.json` file, keys `T_ratio_0p5_K`, `T_ratio_0p9_K` | as above | as above |
| "local exponent d ln rho/d ln T lies between 2.7 and 3.5 from 5 to 50 K" | unnumbered, p. 14 | 2.73 (5 K), 2.99 (10 K), 3.40 (20 K), 3.47 (50 K) | `src/phonon_resistivity_nn.py` | `.json` file, key `logslope_at` | as above | as above |

Eqs. (1) to (5) define the model and the variance of the bond stretch. They are analytic and are stated under "Model and method".

Hand evaluation of F and of the rate at eps_F = -2t. The modulus is kappa^2 = 1 - eps_F^2/(16 t^2) = 0.75. The complete elliptic integrals are K(kappa) = 2.1565 and E(kappa) = 1.2111. F = [E - (1 - kappa^2) K]/(K + E) = (1.2111 - 0.5391)/3.3676 = 0.1995. hbar/tau_tr = (4/pi)(K + E) w_t^2/t = 4.288 w_t^2/t. Near the band bottom kappa goes to 0, K + E goes to pi, and hbar/tau_tr = 4 w_t^2/t.

## Model and method

Electrons, Eq. (1): H_e = - t sum_{ij, sigma} exp(-dl_ij/xi) c^+_{i sigma} c_{j sigma} - mu sum_{i sigma} n_{i sigma}. c_{i sigma} removes an electron of spin sigma on site i of the square lattice, n_{i sigma} is the electron number, t the hopping of the undistorted bond, dl_ij the stretch of bond ij (Eq. (2)), xi the decay length of the overlap, mu the chemical potential.

Lattice, Eq. (3): H_ph = sum_i p_i^2/(2M) + (K/2) sum_<ij> [(u_i - u_j) . e_ij]^2. u_i is the displacement of ion i, p_i its momentum, M the ion mass, K the spring constant of a nearest-neighbour bond <ij>, e_ij the unit vector along the bond.

Frozen lattice (T above the phonon energies). Equipartition gives independent Gaussian bond stretches of variance T/K, Eq. (5). The hoppings then have the variance w_t^2 = t^2 T/(K xi^2).

Born kernel between Fermi-surface states k and k', Eqs. (A1) and (A5): N <|V_k'k|^2> = (t^2/xi^2)(T/K) sum_{mu = x, y} [2 + 2 cos((k_mu + k'_mu) a)] s(z_mu), with z_mu = hbar omega_mu(k' - k)/(2T) and omega_mu(q) = 2 sqrt(K/M) |sin(q_mu a/2)|. N is the number of sites, a the lattice constant. s = 1 for the frozen lattice. s(z) = z^2/sinh^2 z for quantum phonons (the one-phonon weight).

Linearized Boltzmann equation for the vector mean free path Lambda_k: v_k = sum_k' W_kk' (Lambda_k - Lambda_k'), with W_kk' = (2 pi/hbar) <|V_k'k|^2> delta(eps_k - eps_k'), the band eps_k = -2t (cos k_x a + cos k_y a) and the velocity v_x = (2ta/hbar) sin k_x a. The script discretizes the Fermi surface into `NPHI` points and solves the linear system by least squares. The conductivity per plane is sigma = (e^2/h)(1/pi) sum over the Fermi surface of dl v_x Lambda_x/|v|, with dl the arc length of a point.

Closed form for the frozen lattice, Eq. (6): rho = (h/e^2) T/(4 K xi^2 F), F = [E(kappa) - (1 - kappa^2) K(kappa)]/[K(kappa) + E(kappa)], kappa^2 = 1 - eps_F^2/(16 t^2). K(kappa) and E(kappa) are the complete elliptic integrals of the first and second kind. eps_F is the Fermi energy.

Parameters of the run: t = 0.43 eV, a = 3.80 Angstrom, xi = a/7 = 0.543 Angstrom, K = 7.3e4 dyn/cm = 4.556 eV/Angstrom^2, M = 63.546 atomic mass units (Cu), 0.85 electrons per site, 100 temperatures from 3 K to 1000 K on a logarithmic grid. The Fermi energy is found on a grid of 1600 x 1600 momenta. The vertical axis of Fig. 2 is the bulk resistivity for planes 6.6 Angstrom apart in micro-ohm cm, as printed in the paper: 1 h/e^2 per plane corresponds to 1.8956e-15 s in Gaussian units, which is 1703.645 micro-ohm cm.

Spring constant (`src/cuo2_springs.py`). A classical spring-mass model of the CuO2 plane with Cu, two O atoms and a rigid La2O2 block per cell. Five springs are fixed by five mode energies: 70 meV and 75 meV (Cu-O bond-stretching modes at the zone boundary), 41.2 meV, 19.7 meV and 11.4 meV. The last three are the values 332, 159 and 92 cm^-1 of Table A1 of N. J. Jabusch, P. Dayal and A. F. Kemper, [arXiv:2010.10553](https://arxiv.org/abs/2010.10553) (density-functional phonon frequencies of La2CuO4). The source of the values 70 meV and 75 meV is not recorded in the script (unverified). The O atoms and the block are then eliminated statically, which leaves effective springs between Cu sites. The nearest-neighbour one is `k1_eff` = 4.544 eV/Angstrom^2 = 7.28e4 dyn/cm. The spring model uses a = 3.807 Angstrom. Its effective next-nearest-neighbour spring is `k2_eff` = 0.469 eV/Angstrom^2. The transport calculation keeps the nearest-neighbour spring only, as in Eq. (3).

Snapshot of Fig. 1. A 10 x 10 periodic square lattice. The displacements are drawn from the classical thermal distribution of the normal modes of a lattice with nearest-neighbour springs K and next-nearest-neighbour springs K/4 (module `src/lattice_rmt.py`). The temperature is chosen so that the root-mean-square bond stretch is about 5 percent of the bond length, with a/xi = 7. Random seed 3 of `numpy.random.default_rng`. The figure is an illustration. The next-nearest-neighbour springs enter the snapshot only. The transport calculation has nearest-neighbour springs only.

## Files

| File | Content |
|---|---|
| `src/phonon_resistivity_nn.py` | solves the Boltzmann equation for the frozen lattice and for quantum phonons, writes the `.npz` and `.json` files and one diagnostic plot |
| `src/fig_rho_lowT.py` | draws Fig. 2 from the stored `.npz` file |
| `src/fig_breathing_lattice.py` | generates the snapshot from the seed and draws Fig. 1 |
| `src/fig_breathing_lattice_from_data.py` | draws Fig. 1 from the stored snapshot |
| `src/lattice_rmt.py` | module: lattices, dynamical matrix, normal modes, thermal snapshot. The paper uses the square lattice only. The other functions are kept unchanged |
| `src/cuo2_springs.py` | spring-mass model of the CuO2 plane, effective Cu-Cu spring constants |
| `data/phonon_resistivity_nn_p0.15_xi0.543_K4.56_20261006-170556.npz` (33 kB) | output of the run of 2026-10-06. Arrays of 100 entries: `Ts` (temperatures, K), `rho_cl` (frozen lattice) and `rho_q` (quantum phonons), both sheet resistances per plane in units of h/e^2, `inv_tau_tr_q` (eV). Arrays of 1440 entries: `kx`, `ky` (points of the Fermi surface, 1/Angstrom). `params`: the text of the json file |
| `data/phonon_resistivity_nn_p0.15_xi0.543_K4.56_20261006-170556.json` (1.5 kB) | the numbers of the same run that the table above quotes |
| `data/breathing_lattice_snapshot.npz` (10 kB) | the snapshot of Fig. 1. `L` (10, the lattice is 10 x 10). `equilibrium_positions`, `positions`, `displacements`: [100, 2], x and y of each site in units of the lattice constant. `bond_i`, `bond_j`: [200], the two sites of each nearest-neighbour bond. `bond_inside`: [200], true when the bond does not cross the periodic boundary. `rms_bond_stretch`: 0.0527 |
| `data/cuo2_springs_20260910-201512.json` (15 kB) | output of the spring-model run of 2026-09-10: fitted springs, `k1_eff`, `k1_perp`, `k2_eff` (eV/Angstrom^2), statistics of bond lengths |
| `figures/fig_breathing_lattice_20261006-114000.pdf`, `.png` | Fig. 1 as in the paper |
| `figures/fig_rho_lowT_zoom_20261006-180029.pdf`, `.png` | Fig. 2 as in the paper |

`src/phonon_resistivity_nn.py` also writes a diagnostic plot with two panels. It is not a figure of the paper. Its annotation "rho proportional to T^2 below" is a fixed label of the script. The computed local exponents are those of the key `logslope_at` (2.7 to 3.5 between 5 K and 50 K).

To draw Fig. 2 from a new run, give `src/fig_rho_lowT.py` the new `.npz` file under the stored name in a copy of this folder, or change the file name in the script.

## Requirements

Python 3 with numpy, scipy and matplotlib. `src/phonon_resistivity_nn.py` sets `OMP_NUM_THREADS` to 4 unless the variable is set. The environment variable `NPHI` changes the number of points on the Fermi surface (default 1440, the value of the paper). Versions: the figure files of the paper were written with Matplotlib 3.10.8. The Python and numpy versions of the run of 2026-10-06 are not recorded.

## Re-run record

On 2026-12-05 these commands were run in a copy of this folder with Python 3.13.6, numpy 2.3.2, scipy 1.16.1 and Matplotlib 3.10.5.

- `python3 src/phonon_resistivity_nn.py`: all 57 numbers of the new `.json` file equal the stored ones to the last digit, and the arrays `Ts`, `rho_cl`, `rho_q`, `inv_tau_tr_q`, `kx`, `ky` equal the stored ones bit for bit.
- `python3 src/fig_rho_lowT.py`, `python3 src/fig_breathing_lattice.py`, `python3 src/fig_breathing_lattice_from_data.py`: each new PNG equals the stored PNG in every pixel. The files differ in bytes because the stored ones carry the tag of Matplotlib 3.10.8.
- `python3 src/cuo2_springs.py` was not re-run. The value `k1_eff` is quoted from the stored output of 2026-09-10.

## Not included

Nothing that the figures or the quoted numbers need is left out. The `.npz` file and the three plots of the spring-model run of 2026-09-10 are not included. `python3 src/cuo2_springs.py` writes them again.
