# 14. Specific heat of the charged glass and of the itinerant holes (Sec. VI)

Labels (figure, equation and section numbers) are those printed in the paper. k_B = 1.

Sec. VI is analytic. It prints Eqs. (27) to (34) and no computed number. This folder holds no program and no data. It gives the derivation of each printed formula step by step, so that every step can be checked by hand.

## Reproduces

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Partition function and specific heat of one two-level system | Eqs. (27), (28) | none (analytic). Step 1 below | none | none | none | none |
| Specific heat of the two-level systems, C_a = (pi^2/6) n_0 T for a flat density | Eq. (29) | none (analytic). Step 2 below | none | none | none | none |
| Specific heat of the itinerant holes, gamma_n = (pi^2/3) N_F | Eq. (30) | none (analytic). The Sommerfeld result for a Fermi gas with the density of states N_F | none | none | none | none |
| Ratio gamma_a/gamma_n = n_0/(2 N_F) | Eq. (31) | none (analytic). Step 3 below | none | none | none | none |
| Imaginary part of the self-energy, lambda = 2 N_F n_0 gbar^2 | Eq. (32) | none (analytic). Step 4 below, from Eq. (22) | none | none | none | none |
| Real part of the self-energy | Eq. (33) | none (analytic). Step 5 below | none | none | none | none |
| C/T = gamma_n [1 + lambda ln(W/T)] + gamma_a | Eq. (34) | none (analytic). Step 6 below | none | none | none | none |
| "The same lambda sets the slope of the resistivity: alpha = (pi^3/4) lambda" | unnumbered, p. 12 | none (analytic). Step 7 below | none | none | none | none |

## Model and derivation

A two-level system has the levels -E/2 and +E/2, with the splitting E = sqrt(eps^2 + d_0^2). eps is the energy bias of its two states and d_0 the tunnel splitting. n(E) is the number of two-level systems per unit energy per Cu site, and n_0 its value when it is flat. N_F is the density of states of the itinerant holes per unit energy per Cu site at the Fermi level. gbar^2 is the mean squared coupling of Sec. V. gamma_a and gamma_n are the coefficients of the linear specific heat of the two-level systems and of the itinerant holes, per Cu site. Sigma(omega) is the retarded self-energy of an itinerant hole at the energy omega from the Fermi level. W is the upper edge of the flat density.

1. Eqs. (27), (28). Z = exp(E/2T) + exp(-E/2T) = 2 cosh(E/2T). Mean energy: -(d/d beta) ln Z with beta = 1/T, which is -(E/2) tanh(E/2T). Its derivative with respect to T is (E/2) (E/2T^2)/cosh^2(E/2T) = (E/2T)^2/cosh^2(E/2T). This is C_1.
2. Eq. (29). With x = E/2T and a flat density: C_a = 2T n_0 int_0^inf dx x^2/cosh^2 x. The integral is pi^2/12. So C_a = (pi^2/6) n_0 T.
3. Eq. (31). gamma_a/gamma_n = (pi^2/6) n_0/[(pi^2/3) N_F] = n_0/(2 N_F).
4. Eq. (32). At T = 0 the rate of Eq. (22) is hbar/tau(omega) = 2 pi N_F n_0 gbar^2 |omega|, because xi coth(xi/2T) tends to |xi|. Im Sigma = -hbar/(2 tau) = -pi N_F n_0 gbar^2 |omega| = -(pi/2) lambda |omega| with lambda = 2 N_F n_0 gbar^2. It holds for |omega| < W.
5. Eq. (33). The dispersion relation gives Re Sigma(omega) = (1/pi) P int_{-W}^{W} d omega' Im Sigma(omega')/(omega' - omega) = -(lambda/2) [int_0^W s ds/(s - omega) - int_0^W s ds/(s + omega)]. Each integral is W plus a logarithm: int_0^W s ds/(s - omega) = W + omega ln|(W - omega)/omega| and int_0^W s ds/(s + omega) = W - omega ln|(W + omega)/omega|. The difference is omega ln[(W^2 - omega^2)/omega^2]. So Re Sigma(omega) = -(lambda/2) omega ln[(W^2 - omega^2)/omega^2], which is -lambda omega ln(W/|omega|) for |omega| << W.
6. Eq. (34). The mass enhancement is m*/m = 1 - d Re Sigma/d omega = 1 + lambda ln(W/|omega|) to logarithmic accuracy. At the temperature T the relevant energy is |omega| of order T, so the specific heat of the itinerant holes is gamma_n T [1 + lambda ln(W/T)]. Adding the two-level systems of Eq. (29): C/T = gamma_n [1 + lambda ln(W/T)] + gamma_a for T << W.
7. Eq. (24) gives alpha = (pi^3/2) N_F n_0 gbar^2. With lambda = 2 N_F n_0 gbar^2 this is alpha = (pi^3/4) lambda = 7.75 lambda.

## Files

| File | Content |
|---|---|
| `README.md` | this file |
| `src/` | no program. The section is analytic |
| `data/` | no data file |

## Requirements

None.

## Not included

The paper prints no value of C/T computed for the model glasses, and this folder holds no such computation. The densities n(E) of the two glasses are in folders 08 and 11.
