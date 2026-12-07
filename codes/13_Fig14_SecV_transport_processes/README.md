# 13. Scattering of itinerant holes off two-level systems: the drawing of the two processes and the derivation of the rates (Fig. 14, Sec. V)

Labels (figure, equation and section numbers) are those printed in the paper. The header of the script names the figure by its LaTeX label in the LaTeX source of the paper (`fig:processes` is Fig. 14). All commands are run from this folder. The script writes into `output/` (created on demand). k_B = 1.

Eqs. (17) to (26) of Sec. V are analytic. This folder holds the script of Fig. 14 and the derivation of the printed formulas step by step. The numerical statement of Sec. V on the size of the slopes for the model glasses is in folder `22_SecV_tls_coulomb_scattering_slopes`.

## Reproduces

"Measured" runtimes are wall times of the re-run of 2026-12-05 described under "Re-run record".

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| The two processes that take a two-level system from A to B | Fig. 14 (p. 10), file `fig_transport_processes_20261126-215344` | drawing, no data | `src/fig_transport_processes.py` | none | `python3 src/fig_transport_processes.py` | 0.3 s (measured) |
| Transport Hamiltonian | Eq. (17) | none (analytic). Stated under "Model" | none | none | none | none |
| Golden-rule rates out of and into the state k | Eqs. (18), (19) | none (analytic). Derived in step 0 below | none | none | none | none |
| Sum of the two rates | Eq. (20) | none (analytic). Derived in check (i) below | none | none | none | none |
| Rate for a density n(E), and for a flat density | Eqs. (21), (22) | none (analytic). Derived in check (ii) below: int_0^inf dE [1 + cosh(xi/T)]/[cosh(xi/T) + cosh(E/T)] = xi coth(xi/2T) | none | none | none | none |
| Conductivity and the coefficient alpha = (pi^3/2) N_F n_0 gbar^2 | Eqs. (23), (24) | none stored (analytic). Derived in check (iii) below. The thermal average of xi coth(xi/2T) is (pi^2/4) T, and 2 pi x pi^2/4 = pi^3/2. The one-line command prints 2.4674011 for the integral, against pi^2/4 = 2.4674011 | none (one command) | none | the `python3 -c` line given in check (iii) | 0.1 s (measured) |
| Hop between the wall and the band, second-order amplitude | Eqs. (25), (26) | none (analytic). Hand derivation in check (iv) below, not checked against an independent calculation | none | none | none | none |
| "whose transverse exchange to second order is 2 g~_s" | unnumbered, p. 11 | none (analytic). Hand derivation in check (iv) below | none | none | none | none |
| "To lowest order this process gives a rate linear in T for the flat density of the classical moves" | unnumbered, p. 11 | none (analytic). Check (iv) below (hand derivation, not checked against an independent calculation): the thermal factors of checks (i) and (ii) with g_s replaced by g~_s and E_s by eps_s. The prefactor is not derived | none | none | none | none |

## Model

Transport Hamiltonian, Eq. (17):

H = sum_k xi_k c^+_k c_k + sum_s [(eps_s/2) tau^z_s - (d_0s/2) tau^x_s] + H_dis + (1/N) sum_{s,k,k'} [u_As |A><A|_s + u_Bs |B><B|_s] c^+_k' c_k.

c_k removes an itinerant hole of wave vector k and energy xi_k counted from the chemical potential. s labels the two-level systems. |A>_s and |B>_s are the two classical positions of the localized hole of system s. tau^z_s = |B><B| - |A><A| and tau^x_s = |A><B| + |B><A|, Eq. (16). eps_s is the classical energy of B above A, d_0s the tunnel splitting. u_As and u_Bs are the matrix elements, between k and k', of the potential that an itinerant hole feels when system s is in A or in B. N is the number of Cu sites. H_dis is the static disorder of the Sr ions. N_F is the density of states of the itinerant holes at the Fermi level per unit energy per Cu site (Sec. VI). In the golden rule below it is the density of the final states that the potential reaches.

## Derivations

Step 0, the rates. The levels of system s are -E_s/2 (ground state |g>) and +E_s/2 (excited state |e>), with E_s = sqrt(eps_s^2 + d_0s^2). With cos(theta) = eps_s/E_s and sin(theta) = d_0s/E_s: |g> = cos(theta/2)|A> + sin(theta/2)|B>, |e> = -sin(theta/2)|A> + cos(theta/2)|B>. The coupling term flips the system with the matrix element <e| u_A|A><A| + u_B|B><B| |g> = (u_B - u_A) sin(theta)/2 = (d_0s/(2E_s)) (u_B - u_A). Its square averaged over the Fermi surface is g_s^2 of the paper. Fermi's golden rule with sum_k' -> N N_F int d xi' gives the prefactor (2 pi/hbar)(1/N^2) N N_F g_s^2 = (2 pi N_F/(hbar N)) g_s^2. A hole in state k of energy xi leaves it by exciting the system (probability p_- that the system is in |g>, the final state of energy xi - E must be empty) or by de-exciting it (probability p_+, final energy xi + E). This is Eq. (18). The reverse processes fill the state k: Eq. (19). p_+- = exp(-+E/2T)/(2 cosh(E/2T)), f(xi) = 1/(exp(xi/T) + 1).

Check (i): Eq. (18) plus Eq. (19) gives Eq. (20). Claim: S = p_-[1 - f(xi - E)] + p_+[1 - f(xi + E)] + p_- f(xi + E) + p_+ f(xi - E) = [1 + cosh(xi/T)]/[cosh(xi/T) + cosh(E/T)].

1. Collect the terms: S = (p_- + p_+) - (p_- - p_+)[f(xi - E) - f(xi + E)].
2. p_- + p_+ = 1 and p_- - p_+ = [exp(E/2T) - exp(-E/2T)]/(2 cosh(E/2T)) = tanh(E/2T).
3. f(xi - E) - f(xi + E) = [exp((xi + E)/T) - exp((xi - E)/T)]/{[exp((xi - E)/T) + 1][exp((xi + E)/T) + 1]}. Numerator: 2 exp(xi/T) sinh(E/T). Denominator: exp(2 xi/T) + 2 exp(xi/T) cosh(E/T) + 1 = 2 exp(xi/T)[cosh(xi/T) + cosh(E/T)]. So f(xi - E) - f(xi + E) = sinh(E/T)/[cosh(xi/T) + cosh(E/T)].
4. tanh(E/2T) sinh(E/T) = 2 sinh^2(E/2T) = cosh(E/T) - 1.
5. S = 1 - [cosh(E/T) - 1]/[cosh(xi/T) + cosh(E/T)] = [1 + cosh(xi/T)]/[cosh(xi/T) + cosh(E/T)].

Result: Eq. (20) follows.

Check (ii): for a flat density n(E) = n_0, int_0^inf dE [1 + cosh(xi/T)]/[cosh(xi/T) + cosh(E/T)] = xi coth(xi/2T).

1. Put y = E/T and u = xi/T. The integral is T (1 + cosh u) I(u), with I(u) = int_0^inf dy/(cosh u + cosh y).
2. With t = exp(y): I(u) = int_1^inf 2 dt/(t^2 + 2 t cosh u + 1) = int_1^inf 2 dt/[(t + exp(u))(t + exp(-u))] = [1/sinh u] ln[(t + exp(-u))/(t + exp(u))] taken from 1 to infinity = [1/sinh u] ln[(1 + exp(u))/(1 + exp(-u))] = u/sinh u.
3. (1 + cosh u)/sinh u = 2 cosh^2(u/2)/[2 sinh(u/2) cosh(u/2)] = coth(u/2).
4. The integral is T u coth(u/2) = xi coth(xi/2T).

Result: hbar/tau(xi) = 2 pi N_F n_0 gbar^2 xi coth(xi/2T), Eq. (22). It equals 2T at xi = 0 and |xi| for |xi| >> T.

Check (iii): the coefficient alpha of Eq. (24).

1. Eq. (23): sigma = (e^2 N_F/a^2) <v_x^2> int d xi (-df/d xi)/[1/tau_0 + 1/tau(xi)]. For 1/tau << 1/tau_0: 1/[1/tau_0 + 1/tau] = tau_0 [1 - tau_0/tau + ...]. With int d xi (-df/d xi) = 1: sigma = (e^2 N_F/a^2) <v_x^2> tau_0 [1 - tau_0 <1/tau>], where <1/tau> = int d xi (-df/d xi)/tau(xi). To this order sigma = (e^2 N_F/a^2) <v_x^2> tau_tr with 1/tau_tr = 1/tau_0 + <1/tau>.
2. -df/d xi = 1/[4T cosh^2(xi/2T)]. With x = xi/T: <xi coth(xi/2T)> = T J, with J = int_{-inf}^{inf} dx x coth(x/2)/[4 cosh^2(x/2)].
3. x coth(x/2)/[4 cosh^2(x/2)] = x/[4 sinh(x/2) cosh(x/2)] = x/(2 sinh x). So J = int_{-inf}^{inf} dx x/(2 sinh x) = int_0^inf dx x/sinh x.
4. x/sinh x = 2x sum_{n >= 0} exp(-(2n + 1)x), and int_0^inf x exp(-(2n + 1)x) dx = 1/(2n + 1)^2. So J = 2 sum_{n >= 0} 1/(2n + 1)^2 = 2 (pi^2/8) = pi^2/4 = 2.4674.
5. hbar <1/tau> = 2 pi N_F n_0 gbar^2 (pi^2/4) T = (pi^3/2) N_F n_0 gbar^2 T. So alpha = (pi^3/2) N_F n_0 gbar^2 = 15.503 N_F n_0 gbar^2.

Result: Eq. (24) follows. It is the first order in tau_0/tau, the condition "1/tau << 1/tau_0" of the paper.

Numerical value of J: `python3 -c "import numpy as np; x=np.linspace(-60,60,2400001); x=x[np.abs(x)>1e-9]; print(np.trapezoid(x/np.tanh(x/2)/(4*np.cosh(x/2)**2),x), np.pi**2/4)"`. It prints 2.467401100272329 and 2.4674011002723395. `np.trapezoid` needs numpy 2.0 or later.

The same number in the other order: the average of the factor of Eq. (20) over xi with the weight -df/d xi is (E/T)/sinh(E/T) for one system (by I(u) of check (ii) with the roles of xi and E exchanged), and int_0^inf dE (E/T)/sinh(E/T) = (pi^2/4) T.

Check (iv): absorption and emission, Eqs. (25) and (26). This check is a hand derivation written for this folder. No program and no stored record stands behind it, and it was not checked against an independent calculation. H_t of Eq. (25) moves a hole between the band and the wall sites A and B of system s with amplitudes t_As/sqrt(N) and t_Bs/sqrt(N). Initial state: the wall hole on A and an itinerant hole k. Final state: the wall hole on B and an itinerant hole k'. Two sequences connect them in second order. In the first, the hole k is absorbed at B, the intermediate state has holes on both A and B at the energy cost D_1s, and the hole of A is then emitted as k'. In the second, the hole of A is emitted first, the intermediate state has no hole on A or B at the cost D_2s, and the hole k is then absorbed at B. Each sequence contributes t_As t_Bs/(N D), and the two add, as the two virtual states of the Anderson impurity model add in its exchange constant. The amplitude is g~_s/N with g~_s = t_As t_Bs (1/D_1s + 1/D_2s), Eq. (26). It connects the classical states A and B directly, so it carries no factor d_0s/E_s. When A and B are on different sublattices the carrier changes its sublattice index together with the position of the wall hole. In the language of the Anderson model this is a flip of the impurity spin with a flip of the carrier spin. Let S be the spin-1/2 operator of the impurity (the position A or B of the wall hole) and s the spin-1/2 operator of the carriers at the impurity (their sublattice index). With the transverse exchange written as J_xy (S^x s^x + S^y s^y) = (J_xy/2)(S^+ s^- + S^- s^+), the flip amplitude is J_xy/2, so J_xy = 2 g~_s. It is positive (antiferromagnetic) for D_1s, D_2s > 0. J_xy is a symbol of this paragraph only. The paper names the quantity in words.

The rate of this process to lowest order is the golden rule of step 0 with the matrix element g~_s/N and with the energy eps_s of the classical move in place of E_s. The thermal factors are those of step 0, so the algebra of checks (i) and (ii) gives the same dependence on energy and temperature: for a flat density of the classical moves the rate is proportional to xi coth(xi/2T), and its thermal average is linear in T. This is the statement of p. 11. The numerical prefactor is not derived here: it depends on how the final states of the carrier are counted on the two sublattices, which this paragraph does not treat. The paper does not go beyond the lowest order (the Kondo problem is not solved), and no program of this release does.

## Files

| File | Content |
|---|---|
| `src/fig_transport_processes.py` | draws Fig. 14: dashed line for the wall, discs for the holes, (a) an itinerant hole goes from k to k' while the wall hole goes from A to B, (b) the hole k is absorbed at B and the hole of A is emitted as k' |
| `data/` | no data file. The figure is a drawing and the formulas are analytic |
| `figures/fig_transport_processes_20261126-215344.pdf`, `.png` | Fig. 14 as in the paper |

## Requirements

Python 3 with numpy and matplotlib. The figure files of the paper were written with Matplotlib 3.10.8.

## Re-run record

On 2026-12-05 the script and the one-line command of check (iii) were run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5. The new PNG equals the stored PNG in every pixel (the files differ in bytes because the stored one carries the tag of Matplotlib 3.10.8). The command printed 2.467401100272329 and 2.4674011002723395.

## Not included

Nothing is left out. The figure is generated by the script without input.
