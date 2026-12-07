# 02. Electron transport in a quantum antiferromagnet: scattering off spin waves (Appendix B)

Labels (figure, equation and section numbers) are those printed in the paper. All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `data/`. k_B = 1.

Appendix B is analytic and prints no computed number. The two scripts of this folder check the amplitude and the powers of temperature of its result, Eq. (B2), in the low-energy effective theory. They do not simulate the Hamiltonian of Eq. (B1), and they do not evaluate a resistivity in physical units.

## Reproduces

"Measured" runtimes are wall times of the re-run of 2026-12-05 described under "Re-run record".

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| "The standard theory of hole-magnon scattering ... gives a very high power, rho(T) proportional to T^5" | unnumbered, p. 3 (Sec. II), and Eq. (B2) | analytic. Checked in two steps. Friction of a non-degenerate hole on two-dimensional magnons: logarithmic slope 4.00008. Degenerate gas: the kinetic coefficient S tends to a constant, S = 2 - (5 pi^2/6)(T/E_F)^2, which adds one power of T | `src/raman_transport.py`, `src/degenerate_raman.py` | `data/raman_transport_20261014-234858.json`, key `endpoint_log_slopes` (second entry). `data/degenerate_raman_20261015-001450.json`, keys `rows`, `slopes` | `OPENBLAS_NUM_THREADS=1 python3 src/raman_transport.py --out output/raman_transport` and `python3 src/degenerate_raman.py` | 0.7 s and 0.3 s (measured) |
| "Its amplitude stays finite at small q" (absorption of a magnon q and emission of a magnon q' of the same energy) | unnumbered, p. 14 | the two orderings of the virtual one-magnon steps and the contact term sum to +- i sigma_z/(4 chi) [1 - b u v]. Difference between the explicit spin matrices and this form: 1.7e-16 | `src/raman_transport.py`, function `matrix_check` | `data/raman_transport_20261014-234858.json`, key `matrix_absolute_error` | as above | as above |
| Sheet resistance for hbar omega_perp << T << E_F | Eq. (B2) | stored slope 4.00008 for the non-degenerate hole and a constant S for the degenerate gas, as in the first row. The prefactor of Eq. (B2) is a proportionality and is not evaluated | as in the first row | as in the first row | as above | as above |
| "For T << hbar omega_perp the magnons are three-dimensional, and the power becomes T^7" | unnumbered, p. 15 | non-degenerate hole on three-dimensional magnons: logarithmic slope 6.00001. The degenerate gas adds one power of T as in the first row | `src/raman_transport.py`, `src/degenerate_raman.py` | `data/raman_transport_20261014-234858.json`, key `endpoint_log_slopes` (first entry) | as above | as above |

In `src/degenerate_raman.py` the resistance is formed as T^(2d+1)/S(T), with d = 2 or 3 the dimension of the magnons. The power 2d + 1 is typed into the script. Its stored slopes 5.00011 and 7.00011 therefore confirm that S is constant at low temperature. The independent checks of the powers are the slopes 4 and 6 of `src/raman_transport.py`.

The relation hbar omega_perp = S sqrt(8 J J_perp) of p. 14 is analytic. Hand derivation in linear spin-wave theory for the layered antiferromagnet with 4 neighbours in the plane and 2 across: hbar omega = S sqrt[(4J + 2 J_perp)^2 - (4J gamma_q + 2 J_perp cos q_z d)^2], with gamma_q = (cos q_x a + cos q_y a)/2. At q = 0 in the plane this is S sqrt[2 J_perp (1 - cos q_z d)(8J + 2 J_perp (1 + cos q_z d))], which for J_perp << J equals 2 S sqrt(8 J J_perp) abs(sin(q_z d/2)). Comparison with the dispersion of the paper, 2 hbar omega_perp abs(sin(q_z d/2)) at q = 0, gives hbar omega_perp = S sqrt(8 J J_perp).

Not backed by this folder: the statement of p. 14 that polarons near the band minimum are slower than spin waves for cuprate parameters. It is in folder `23_AppB_spin_polaron_derivation_checks`.

## Model and method

Hamiltonian of the paper, Eq. (B1): H = - sum_{ij, sigma} t_ij P c^+_{i sigma} c_{j sigma} P - mu sum_i n_i + J sum_<ij> (S_i . S_j - n_i n_j/4) + J_perp sum_<ij>perp (S_i . S_j - n_i n_j/4). t_ij = t_1, t_2, t_3 on first, second and third neighbours in a plane. P removes double occupancy. c_{i sigma} removes an electron of spin sigma on site i, n_i is the electron number, S_i the spin-1/2 operator, J the in-plane exchange between nearest neighbours <ij>, J_perp the exchange between sites stacked in adjacent planes, mu the chemical potential.

The scripts work with the low-energy effective theory that Appendix B states and uses:

- Hole: a spin polaron with energy eps(k) = hbar^2 k^2/(2m) around a band minimum. m is the polaron mass, k the wave vector from the minimum.
- Spin waves: (hbar omega_q)^2 = (hbar v_s q)^2 + 4 (hbar omega_perp)^2 sin^2(q_z d/2). v_s is the spin-wave velocity, q the in-plane wave vector, q_z the wave vector across the planes, d the interlayer spacing, omega_perp the interlayer magnon frequency.
- One-magnon vertex of strength g and transverse spin susceptibility chi per unit area. In the scripts c stands for v_s and b = (g/c)^2.
- Two-magnon amplitude (absorb q, emit q' of the same energy omega): A = (emit)(absorb)/omega + (absorb)(emit)/(-omega) + contact. The contact term +- i sigma_z/(4 chi) comes from the Berry phase of the spin 1/2. sigma_z is the Pauli matrix of the hole spin, and the one-magnon vertices of the two transverse magnon polarizations carry -sigma_y and sigma_x. Result: A = +- i sigma_z/(4 chi) [1 - b u v] when the two magnons have different polarizations (the sign changes when they are exchanged) and A = 0 when they have the same polarization. u and v are the direction cosines of q and q' along the current. The amplitude is finite at small q.
- Friction of a non-degenerate hole: proportional to T^4 F(T), F(T) = int_0^inf dx x^4 n(x) [1 + n(x)] I(T x), with n(x) = 1/(e^x - 1) the Bose function and I the angular average of |A|^2 times the squared momentum transfer. Limits: F -> 4! zeta(4) (1 + b + 3b^2/8, 1 + b^2/8) for T >> hbar omega_perp (two-dimensional magnons, the two entries are the directions along and across the current), and F -> T^2 6! zeta(6)/pi^2 (2/3 + 4b/9 + 2b^2/15, 2/3 + 2b^2/45) for T << hbar omega_perp (three-dimensional magnons). zeta is the Riemann zeta function. The friction therefore scales as T^4 and T^6. The script evaluates F by quadrature in units hbar omega_perp = 1 and compares it with both limits.
- Degenerate gas (T << E_F, E_F the hole Fermi energy from the band minimum, Fermi velocity below v_s): the holes diffuse in momentum. `src/degenerate_raman.py` solves the kinetic equation -d_e(2 e w d_e A) + w A/(2 e) = sqrt(2 e) w for the response A(e), with e the energy and w = f(1 - f) the thermal window of the Fermi function f. It uses a Galerkin expansion in Legendre polynomials and an independent finite-volume solution. The coefficient S = (1/2) int de w sqrt(2e) A tends to 2 E_F^2 in the units of the script (mass = E_F = 1). The resistance is proportional to T^(2d+1)/S, which gives T^5 and T^7.

Both scripts stop with an assertion error if a check fails, and both refuse to replace an existing output file.

## Files

| File | Content |
|---|---|
| `src/raman_transport.py` | amplitude check with explicit spin matrices, angular averages, thermal integral F(T), its two limits and the logarithmic slopes at the two ends |
| `src/degenerate_raman.py` | kinetic equation of the degenerate gas, convergence checks, slopes |
| `data/raman_transport_20261014-234858.json` (1.7 kB) | stored output of the run of 2026-10-14: errors of the checks, limits, slopes |
| `data/raman_transport_20261014-234858.npz` (4.5 kB) | arrays of the same run on 81 temperatures: `temp` (T from 0.001 to 100 in units of hbar omega_perp), `F` ([81, 2], the directions along and across the current), `friction_scaled` (temp^4 times the harmonic mean of the two columns of F), `log_slope` (its logarithmic derivative), `b` (1.0) |
| `data/degenerate_raman_20261015-001450.json` (2.4 kB) | stored output of the run of 2026-10-15: S at four temperatures, convergence errors, slopes, finite-volume comparison |

No figure of the paper belongs to this folder.

## Requirements

Python 3 with numpy and scipy. The versions of the runs of 2026-10-14 and 2026-10-15 are not recorded.

## Re-run record

On 2026-12-05 both commands of the table were run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and scipy 1.16.1. The new `raman_transport.json` differs from the stored file in the line `elapsed_seconds` only, and the five arrays of the `.npz` file are equal. The new `degenerate_raman.json` differs from the stored file in the line `runtime_seconds` only.

## Not included

Appendix B states the effective theory (polaron band, spin-wave dispersion, two-magnon process) and does not derive it from Eq. (B1). No program of this folder derives it either. Nothing that the scripts need is left out.
