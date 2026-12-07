# 15. Universality of the Planckian coefficient: derivation and a numerical check of the field distribution (Sec. VII)

Labels (figure, equation and section numbers) are those printed in the paper. All commands are run from this folder. The script writes into `output/` (created on demand) and never into `data/`. k_B = 1.

Sec. VII is analytic. No number that the paper prints comes from a program of this folder. The folder holds the derivation of Eqs. (35) to (41) step by step and one numerical check of the Lorentzian form of Eq. (37). The spread of the tunnel splittings in the model glasses is in folder `17_SecV_SecVII_tunnel_splitting_spread`.

## Reproduces

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Interaction between two two-level systems through the itinerant holes | Eq. (35) | none (analytic). Step 1 below | none | none | none | none |
| Effective Hamiltonian of one two-level system | Eq. (36) | none (analytic). Step 2 below | none | none | none | none |
| Distribution of the field h, Lorentzian with half width eta_h = (n_s/8) N_F du^2 | Eq. (37) | none (analytic). Step 3 below | none | none | none | none |
| "Note that it is not a Gaussian, but a Lorentzian" | unnumbered, p. 12 | numerical check for couplings sin(theta)/(pi r^2) at unit density, for which the half width is 1. Median of abs(h): 1.012 (Lorentzian: 1). Fraction with abs(h) < 1/4: 0.1554 against (2/pi) arctan(1/4) = 0.1560. Boxes of 144 systems, 240 boxes | `src/check_field_distribution.py` | `data/verification_20261203.json`, key `quench_sampling`, entries `independent_signs` | `python3 src/check_field_distribution.py` | not measured for the present file (estimate: seconds) |
| "the probability that one of them produces a field above h falls only as 1/h", "specific to an interaction that falls as r^-d in d dimensions" | unnumbered, p. 12 | none (analytic). Step 4 below | none | none | none | none |
| Density of two-level systems at small asymmetry, n_max = 8/(pi N_F du^2) | Eq. (38) | none (analytic). Step 5 below | none | none | none | none |
| "the sum over the TLSs in Eq. (20) gives n_0 gbar^2 = n_max du^2/(4 L_d)" | unnumbered, p. 13 | none (analytic). Step 6 below | none | none | none | none |
| alpha = pi^2/L_d | Eq. (39) | none for the formula (analytic, step 7 below). Stored example value for L_d = ln(1e4): 1.0716 | `src/check_field_distribution.py` | `data/verification_20261203.json`, key `alpha_four_decades_one_species` | as above | as above |
| "The same holds for the logarithm in the specific heat, lambda = 4/(pi L_d)" | unnumbered, p. 13 | none (analytic). Step 7 below | none | none | none | none |
| Transport time and specific heat in the universal regime | Eqs. (40), (41) | none (analytic). Steps 7 and 8 below | none | none | none | none |
| "n(E) = (n_max/L_d) ln(2E/d_min) for d_min << E << d_max" | unnumbered, p. 13 | none (analytic). Step 8 below | none | none | none | none |

Here du stands for the coupling difference delta u of the paper.

## Model and derivation

Transport Hamiltonian of the paper, Eq. (17): H = sum_k xi_k c^+_k c_k + sum_s [(eps_s/2) tau^z_s - (d_0s/2) tau^x_s] + H_dis + (1/N) sum_{s k k'} [u_As |A><A|_s + u_Bs |B><B|_s] c^+_k' c_k. c_k removes an itinerant hole with the energy xi_k from the chemical potential. tau^z_s, tau^x_s are the Pauli matrices of the two-level system s with asymmetry eps_s and tunnel splitting d_0s. u_As, u_Bs are the potentials a hole feels with the system in A or B. N is the number of Cu sites. H_dis is the static disorder. N_F is the density of states of the holes per unit energy per Cu site, a the lattice constant, k_F the Fermi wave vector, n_s the number of two-level systems per Cu site.

1. Eq. (35). Write the coupling as ubar_s + (1/2) du_s tau^z_s with du_s = u_Bs - u_As. System j is then a static potential (du_j/2) tau_j on its site. To second order two such potentials at the distance r have the cross energy (du_i/2)(du_j/2) tau_i tau_j chi(r), with chi(r) the static density response of the holes between two sites. For a circular Fermi surface the response in wave-vector space is -N_F [1 - theta(q - 2k_F) sqrt(1 - (2k_F/q)^2)] per site. Its square-root singularity at q = 2k_F gives at k_F r >> 1 the Friedel oscillation chi(r) = -(N_F a^2/(2 pi)) sin(2 k_F r)/r^2. With H_J = - sum_{i<j} J_ij tau^z_i tau^z_j this is J_ij = -(du_i du_j/4) chi(r_ij) = (N_F a^2/(8 pi)) du_i du_j sin(2 k_F r_ij)/r_ij^2.
2. Eq. (36). The terms of H_J that contain tau^z_i are -tau^z_i sum_j J_ij tau^z_j. Added to (eps_i/2) tau^z_i they give (1/2)(eps_i - 2 h_i) tau^z_i with the field h_i = sum_j J_ij tau^z_j.
3. Eq. (37). The systems sit at random positions with the density n_s/a^2 per area and have independent states tau_j = +-1. The characteristic function of h is exp{-(n_s/a^2) int d^2r <1 - cos[k J(r)]>}. Write J(r) = A s/r^2 with A = N_F a^2 du^2/(8 pi) and s = sin(2 k_F r) tau, and average over the phase of the oscillation. With u = r^2: int d^2r <1 - cos(k A s/u)> = pi abs(k) A <abs(s)> int_0^inf dw (1 - cos w)/w^2 = pi abs(k) A (2/pi)(pi/2) = pi A abs(k). The characteristic function is exp(-eta_h abs(k)) with eta_h = pi (n_s/a^2) A = (n_s/8) N_F du^2. Its Fourier transform is the Lorentzian P(h) = (1/pi) eta_h/(h^2 + eta_h^2).
4. One system at the distance r gives a field of size A/r^2. The number of systems that give more than h is the number within r^2 < A/h, which is (n_s/a^2) pi A/h. It falls as 1/h, so the second moment of one contribution diverges and the central limit theorem does not apply. In d dimensions an interaction A/r^d gives a number proportional to r^d = A/h in the same way.
5. Eq. (38). With the bare asymmetries neglected, the asymmetry is -2 h_i. The density of h at zero is 1/(pi eta_h) per system, so the density of the asymmetry at zero is 1/(2 pi eta_h) per system, and per unit of its absolute value (both signs) 1/(pi eta_h). Per Cu site: n_max = n_s/(pi eta_h) = 8/(pi N_F du^2). It does not depend on n_s.
6. The tunnel splittings are spread evenly in ln d_0 over L_d = ln(d_max/d_min), and the asymmetries have the flat density n_max. The joint density is (n_max/L_d) d(asymmetry) d(ln d_0). The splitting is E = sqrt(asymmetry^2 + d_0^2). At fixed d_0 the density of E is (n_max/L_d) E/sqrt(E^2 - d_0^2) per unit ln d_0. With v = d_0/E (d ln d_0 = dv/v at fixed E) the number of systems per unit E is (n_max/L_d) int dv/[v sqrt(1 - v^2)]. The coupling of Eq. (18) is g_s^2 = (d_0/2E)^2 du^2 = (v^2/4) du^2. The sum of g_s^2 per unit E is therefore (n_max du^2/(4 L_d)) int_0^1 v dv/sqrt(1 - v^2) = n_max du^2/(4 L_d) for d_min << E << d_max, where the limits of v are 0 and 1. This is the product n_0 gbar^2 of Eq. (21).
7. Eq. (39). Eq. (24), alpha = (pi^3/2) N_F n_0 gbar^2, gives alpha = (pi^3/2) N_F [8/(pi N_F du^2)] du^2/(4 L_d) = pi^2/L_d. N_F and du cancel. The same product in lambda = 2 N_F n_0 gbar^2 of Eq. (32) gives lambda = 4/(pi L_d). Eq. (40) is Eq. (24) with this alpha, and the resistivity is rho = a^2/(e^2 N_F <v_x^2> tau_tr) by Eq. (23).
8. Eq. (41). The number of systems per unit E from step 6 is n(E) = (n_max/L_d) int_{d_min/E}^{1} dv/[v sqrt(1 - v^2)] = (n_max/L_d) ln[(1 + sqrt(1 - v_min^2))/v_min] with v_min = d_min/E, which is (n_max/L_d) ln(2E/d_min) for d_min << E << d_max. In Eq. (29) the logarithm varies slowly and is taken at E of order T: C_a/T = (pi^2/6)(n_max/L_d) ln(T/d_min) = [4 pi/(3 N_F du^2)] ln(T/d_min)/L_d. This is the last term of Eq. (41), to logarithmic accuracy. The first term is Eq. (34) with lambda = 4/(pi L_d).

Numerical check (`src/check_field_distribution.py`). N systems at random positions in a periodic square box of area N (unit density). Couplings J_ij = sin(theta_ij)/(pi r_ij^2) with theta_ij uniform in (0, 2 pi) and fixed, minimum-image distances, tau_j = +-1 drawn independently. The prefactor 1/pi makes the half width 1 in the infinite plane (step 3 with unit density and A = 1/pi). The script samples the median of abs(h) and the fraction with abs(h) < 1/4 over 240 boxes for N = 64 and N = 144, with fixed random seeds. It uses random phases in place of sin(2 k_F r) and unit couplings. It checks the Lorentzian form and its half width in these units. It does not check the prefactor of Eq. (35).

The script evaluates three more quantities that the paper does not print:

- The approach to Eq. (39) when the distribution of the asymmetry is a Lorentzian of finite half width eta (eta = 2 eta_h for Eq. (37)): the fraction of the slope pi^2/L_d reached at eta/T = 1, 3, 5, 10 is 0.434, 0.761, 0.874, 0.958, and 90 percent needs eta >= 5.88 T (keys `crossover`, `threshold_w_over_kBT`).
- The field distribution after the states tau_j are relaxed until tau_i h_i >= 0 for all i (stability against every single flip). Eq. (37) is the average over independent states. In the relaxed states the fraction with abs(h) < 1/4 is 0.0908 for N = 144 and 0.0904 for N = 64 (entries `one_flip_stable`).
- The entry `AG_Tc_ratio_alpha_1` = exp[psi(1/2) - psi(1/2 + 1/(4 pi))] = 0.707, with psi the digamma function. The paper does not use it.

## Files

| File | Content |
|---|---|
| `src/check_field_distribution.py` | the numerical check described above |
| `data/verification_20261203.json` (1.6 kB) | stored output of the run of 2026-12-03 |

No figure of the paper belongs to this folder.

## Requirements

Python 3 with numpy and scipy. The versions of the run of 2026-12-03 are not recorded.

## Status of the stored output

`data/verification_20261203.json` is the output of the run of 2026-12-03. Since that run the header comment and the output path of the script were changed (the output now goes to `output/verification.json`). The random seeds are fixed in the script, so a run is expected to give the stored numbers. No re-run of the present file is claimed here.

## Not included

Nothing that the script needs is left out.
