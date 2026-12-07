# 05. Doped antiferromagnet: schematic of the plane and the hole pockets (Figs. 5 and 6, Sec. III)

Labels (figure, equation and section numbers) are those printed in the paper. The headers of the scripts name the figures by their LaTeX labels in the LaTeX source of the paper (`fig:dopedaf` is Fig. 5, `fig:fs` is Fig. 6). All commands are run from this folder. Scripts write into `output/` (created on demand) and never into `figures/`. Neither script reads a file.

## Reproduces

"Measured" runtimes are wall times of the re-run of 2026-12-05 described under "Re-run record".

| Item of the paper | Label | Stored value | Script | Data file | Command | Runtime |
|---|---|---|---|---|---|---|
| Schematic of a doped CuO2 plane | Fig. 5 (p. 4), file `fig_doped_af_20261024-214900` | drawing with the fixed random seed 12, no data | `src/fig_dopedaf.py` | none | `python3 src/fig_dopedaf.py` | 0.8 s (measured) |
| "about nu_c per wall site on the walls and a smaller density of itinerant holes" | caption of Fig. 5 | drawn: 5 holes on each of 4 walls of 16 sites (5/16 = 0.31 per wall site, 20 wall holes) and 12 itinerant holes on 30 x 16 sites | `src/fig_dopedaf.py` | none | as above | as above |
| Fermi surface of the itinerant holes | Fig. 6 (p. 5), file `fig_fs_pockets_20261024-220500` | computed in the script, no data | `src/fig_fs.py` | none | `python3 src/fig_fs.py` | 0.5 s (measured) |
| Band E_h(k) = 4 t_2 cos k_x a cos k_y a + 2 t_3 (cos 2k_x a + cos 2k_y a), t_2 = -0.17 t_1, t_3 = 0.10 t_1, t_1 = 0.43 eV | caption of Fig. 6 | constants `t1, t2, t3 = 0.43, -0.17, 0.10` and the line that defines `E` | `src/fig_fs.py` | none | as above | as above |
| "the x - nu_c/4 = 0.067 itinerant holes per Cu (nu_c = 1/3, walls four lattice constants apart)" at x = 0.15 | caption of Fig. 6, and Sec. III (p. 4) | `x, nu_c = 0.15, 1/3`, `xf = x - nu_c/4` = 0.0667 (printed by the script) | `src/fig_fs.py` | none | as above | as above |
| "the occupied area over the full zone is (x - nu_c/4)(2 pi/a)^2" | caption of Fig. 6 | the Fermi level is the energy below which the fraction x_f of all grid points of the full zone lies: mu_f = -0.3602 t_1 (printed) | `src/fig_fs.py` | none | as above | as above |
| Dashed contour: the same band holding all x holes | caption of Fig. 6 | the same rule with the fraction x = 0.15 | `src/fig_fs.py` | none | as above | as above |
| Dotted line: boundary of the magnetic zone | caption of Fig. 6 | the square with corners (pi, 0), (0, pi), (-pi, 0), (0, -pi) | `src/fig_fs.py` | none | as above | as above |
| "The band at the antinode (pi, 0) lies 1.44 t_1 = 0.62 eV from the Fermi level" | caption of Fig. 6 | E_h(pi, 0) - mu_f = 1.440 t_1 = 0.619 eV (printed by the script, stored in no file). Hand estimate below: 1.436 t_1 | `src/fig_fs.py` | none | as above | as above |

Hand estimate of the last row. E_h(pi, 0) = -4 t_2 + 4 t_3 = 0.68 + 0.40 = 1.08 t_1. Band bottom at (pi/2, pi/2): -4 t_3 = -0.40 t_1. Near the bottom, with p and q the deviations of k_x a and k_y a from pi/2: E_h = -4 t_3 + 4 t_3 (p^2 + q^2) + 4 t_2 p q. The two curvatures are 4 t_3 + 2 t_2 = 0.06 t_1 and 4 t_3 - 2 t_2 = 0.74 t_1. A pocket filled up to the energy eps above the bottom has the area pi eps/sqrt(0.06 x 0.74) = pi eps/0.2107 (units of t_1 and of 1/a^2). Four pockets hold the fraction 4 pi eps/(0.2107 x 4 pi^2) = eps/(0.2107 pi) of the zone. Setting it equal to x_f = 0.0667 gives eps = 0.0441 t_1 = 19 meV. Distance from the antinode: 1.08 + 0.40 - 0.044 = 1.436 t_1 = 0.617 eV. The script, which uses the full band, prints 1.440 t_1 = 0.619 eV.

## Model and method

Itinerant holes in the Neel background: H = sum_k E_h(k) h^+_k h_k, with E_h(k) = 4 t_2 cos k_x a cos k_y a + 2 t_3 (cos 2k_x a + cos 2k_y a). h_k removes a hole of momentum k. t_2 and t_3 are the hoppings between second and third neighbours, which join sites of the same sublattice. a is the lattice constant. The nearest-neighbour hopping t_1 is left out: it is blocked by the Neel order (Sec. III). The amplitude of a hole hop is +t_ij for the electron Hamiltonian - sum t_ij c^+_i c_j of Eq. (8). The caption calls the resulting distance of the antinode a bare value.

Counting of states. A hole has no free spin index: the sublattice fixes the removed spin. E_h(k) is periodic in the magnetic zone, and the two sublattices give the two copies of each level in the full zone. N x_f holes on N sites fill the fraction x_f of the N momenta of the full zone. The Fermi level mu_f is defined by (area with E_h < mu_f) = x_f (2 pi/a)^2.

Counting of the holes. Walls at the spacing d = 4 lattice constants with nu_c holes per wall site hold nu_c/4 holes per Cu. Itinerant holes: x_f = x - nu_c/4 = 0.15 - 1/12 = 0.0667 for nu_c = 1/3.

Method of `src/fig_fs.py`. E_h is evaluated on a grid of 1201 x 1201 momenta of the full zone (shifted by half a step) and sorted. mu_f is the entry number round(x_f x 1201^2) of the sorted list. The pockets are the contour E_h = mu_f.

Schematic of `src/fig_dopedaf.py`. A 30 x 16 lattice of Ising spins, four antiphase walls 7 columns apart with two or three one-column steps each, 5 holes on each wall on rows drawn at random (on either of the two columns next to the wall), and 12 itinerant holes placed at random at least two columns from every wall. Random seed 12 of the Python module `random`. The caption calls the figure a schematic. The drawing has the walls 7 columns apart and 32 holes on 480 sites. The densest packing of the text is 4 lattice constants, and the doping of Fig. 6 is x = 0.15.

## Files

| File | Content |
|---|---|
| `src/fig_dopedaf.py` | draws Fig. 5 |
| `src/fig_fs.py` | computes the Fermi levels, draws Fig. 6, prints the numbers of the caption |
| `data/` | no data file. Neither script reads a file |
| `figures/fig_doped_af_20261024-214900.pdf`, `.png` | Fig. 5 as in the paper |
| `figures/fig_fs_pockets_20261024-220500.pdf`, `.png` | Fig. 6 as in the paper |

## Requirements

Python 3 with numpy and matplotlib. The figure files of the paper were written with Matplotlib 3.10.8. The positions of the holes of the schematic depend on the sequence of the Python module `random` for seed 12.

## Re-run record

On 2026-12-05 both scripts were run in a copy of this folder with Python 3.13.6, numpy 2.3.2 and Matplotlib 3.10.5.

- `python3 src/fig_fs.py` printed x_f = 0.0667, mu_f = -0.3602 t_1, band bottom -0.4000 t_1, E(pi,0) - mu_f = 1.440 t_1 = 0.619 eV, E(0,0) = -0.280 t_1. The new PNG equals the stored PNG in every pixel.
- `python3 src/fig_dopedaf.py` printed 20 wall holes and 12 itinerant holes. The new PNG equals the stored PNG in every pixel.
- The PNG files differ from the stored ones in bytes because the stored ones carry the tag of Matplotlib 3.10.8.

## Not included

Nothing is left out. Both figures are generated by the scripts without input.
