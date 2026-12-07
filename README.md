# Charged Glass Mechanism of Strange Metallicity in High-Temperature Superconductors: programs and data

Author: Victor Galitski, Joint Quantum Institute, Department of Physics, University of Maryland, College Park, MD 20742, USA.

This repository holds the programs behind the paper of that title, together with the stored data that they read and the figures that they draw. Figure, equation and section numbers are those printed in the paper.

## Abstract of the paper

> A theory of strange metals in high-temperature superconducting cuprates is presented. Its central ingredient is the charge disorder of the dopants, which pins charged Néel domain walls into a glass. The glass rearrangements are shown to behave as two-level systems with approximately flat density of states. First, we demonstrate that a hole strongly binds to a domain wall and calculate the wall energy as a function of the linear density of interacting holes. The wall becomes energetically favorable at about 1/3 linear filling. As more carriers are added, the density of holes on the walls saturates. Further doping produces itinerant carriers between the walls. The naïve Luttinger theorem is violated for them, since some holes are "eaten up" by the walls. The nearest-neighbor hops are suppressed by the short-range Néel order, which leads to a pseudogap at the antinodes. We then examine the energetics of the walls in a random potential of the dopants using classical Monte-Carlo annealing to find the local glassy minima and low-energy hole moves. A central result of the paper is that the density-of-states of the wall moves is remarkably flat down to very low temperatures (cut off only by the system size). The flatness appears largely independent of the model (we varied constraints on the wall shapes and screening properties). We then requantize the holes to examine their low-energy glassy moves, which leads to the standard picture of two-level systems (TLSs). This naturally leads to linear-in-T heat capacity and resistivity - the strange metal. Mass renormalization of the pseudogapped holes gives rise to an additional logarithmic correction to the specific heat - the "marginal Fermi liquid." Finally, we show that interactions between the TLSs mediated by the itinerant holes result in a Lorentzian distribution of TLS asymmetries [Galitski and Larkin, Phys. Rev. B 66, 064526 (2002)], whose low-energy density of states does not depend on the TLS number. When these interactions dominate, this leads to the Planckian coefficient universally of order one by the same mechanism that was proposed to explain the universality of glasses [Yu and Leggett, Comments Condens. Matter Phys. 14, 231 (1988)].

Links for the two works named in the abstract: V. M. Galitski and A. I. Larkin, Phys. Rev. B 66, 064526 (2002), https://doi.org/10.1103/PhysRevB.66.064526. C. C. Yu and A. J. Leggett, Comments Condens. Matter Phys. 14, 231 (1988), https://webapps.ps.uci.edu/~cyu/publications/TLS_AJL.pdf (a PDF copy on a university web site, the link given in the bibliography of the paper).

## What is where

| Path | Content |
|---|---|
| `codes/` | one folder per figure or group of results, in the order of the paper. Each has a `README.md` (what it reproduces, the model, the files, how to run), `src/` (programs), `data/` (stored data) and, when it makes a figure of the paper, `figures/` (the figure as printed) |
| `environment/` | software requirements with the versions of the records (`README.md`, `requirements.txt`) |
| `cluster/` | the hardware and the table of the production runs with cores, memory and wall times (`README.md`), and a job-script template (`job_template.sh`) |
| `LICENSE`, `CITATION.cff` | licence of the programs and citation data |

## Folders of `codes/` against the labels of the paper

Sec. is a section of the paper, App. an appendix, Fig. a figure, Eq. an equation.

| Folder | Labels | Content |
|---|---|---|
| `01_Fig1-2_SecI_AppA_breathing_lattice_transport` | Figs. 1, 2. Sec. I. App. A. Eqs. (1) to (7), (A1) to (A5) | resistivity of electrons on a lattice whose bonds are stretched by thermal phonons, from the Boltzmann equation |
| `02_AppB_spin_wave_transport` | App. B. Eqs. (B1), (B2) | powers of T of the resistivity from scattering off spin waves |
| `03_Fig3_SecII_wall_one_hole_ed` | Fig. 3. Sec. II. Eqs. (8), (9) | one hole at a wall between two antiferromagnetic domains: drawings and exact diagonalization |
| `04_Fig4_SecII_wall_energy_dmrg` | Fig. 4. Sec. II | energy of a wall against its hole filling, by the density-matrix renormalization group (DMRG) on a 12 x 6 cluster |
| `05_Fig5-6_SecIII_doped_af_pockets` | Figs. 5, 6. Sec. III | schematic of the doped plane, Fermi surface of the itinerant holes |
| `06_Fig7_SecIVA_stripe_glass_annealing` | Fig. 7. Sec. IV A. Eq. (10) | annealing of the stripe glass (parallel walls with holes in the random potential of the Sr ions) |
| `07_Fig8_SecIVA_coulomb_pseudopotential` | Fig. 8. Sec. IV A. Eqs. (11) to (13) | tables of the Coulomb interaction: bare, Thomas-Fermi, pseudopotential |
| `08_Fig9_SecIVA-B_stripe_glass_densities` | Fig. 9. Sec. IV A, IV B. Eq. (14) | densities of one-hole moves and of quantum two-level systems of the stripe glass |
| `09_Fig10_SecIVB_stripe_one_hole_move` | Fig. 10. Sec. IV B | one hole moved between two minima on a straight wall |
| `10_Fig11_SecIVC_loop_glass_annealing` | Fig. 11. Sec. IV C. Eq. (15) | one cooling run of the loop glass (walls free to form loops) |
| `11_Fig12_SecIVC-D_loop_glass_densities` | Fig. 12. Sec. IV C, IV D | densities of moves and of two-level systems of the loop glass |
| `12_Fig13_SecIVD_loop_tls_example` | Fig. 13. Sec. IV D. Eq. (16) | one two-level system of the loop glass |
| `13_Fig14_SecV_transport_processes` | Fig. 14. Sec. V. Eqs. (17) to (26) | drawing of the two scattering processes, derivation of the rates |
| `14_SecVI_specific_heat` | Sec. VI. Eqs. (27) to (34) | derivation of the specific heat |
| `15_SecVII_universality` | Sec. VII. Eqs. (35) to (41) | derivation of the universal slope, numerical check of the distribution of fields |
| `16_SecIVB-D_multihole_census` | Sec. IV B, IV D, curves of Fig. 12 | census of moves and two-level systems of one, two and three holes in the two glasses |
| `17_SecV_SecVII_tunnel_splitting_spread` | Sec. V, Sec. VII | spread of the tunnel splittings of the two-level systems in the stored glasses |
| `18_SecIVA-C_glass_controls` | Sec. IV A, IV C | controls of the two glasses |
| `22_SecV_tls_coulomb_scattering_slopes` | Sec. V | slope of the transport rate from Coulomb scattering off the stored two-level systems |
| `23_AppB_spin_polaron_derivation_checks` | App. B | band and velocity of a hole dressed by spin waves, by the self-consistent Born approximation |

## Quick start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r environment/requirements.txt

cd codes/01_Fig1-2_SecI_AppA_breathing_lattice_transport
python3 src/fig_rho_lowT.py          # Fig. 2, written to output/
```

1. Find the figure or the result in the table above and change into its folder under `codes/`.
2. Run the command given in the table "Reproduces" of the `README.md` of that folder. Every command is run from the top of its folder.
3. Results are written into `output/` in that folder (ignored by git). The stored files in `data/` and `figures/` are never overwritten. The file to compare with is in `figures/`.

The `README.md` of each folder also gives the chain of commands of the production run that wrote the data, with the recorded cores, memory and wall time. The two DMRG drivers of folder 04 need, in addition, the block2 library (`environment/README.md`).

## What was re-run and what was not

The figure and analysis scripts (27 commands, each runs in seconds) were run again on 2026-12-05 and on 2026-12-06 in a clean environment from `environment/requirements.txt`. Every figure they redraw is pixel-identical to the stored one. The production runs (annealing of the glasses, searches for moves, exact diagonalizations, DMRG) were not repeated: they ran on the Zaratan cluster of the University of Maryland (`cluster/README.md`), and their output is stored in `data/`.

The programs that generate the loop-glass states follow in a later release. Folders 10, 11, 12 and the loop part of folder 16 hold the data of the figures, the scripts that redraw them, and the model and the method in equations.

## Conventions

Units are CGS-Gaussian. Energies are in eV, meV or K, with k_B = 1. A two-level system (TLS) is the pair of the two lowest levels of a local object, with splitting E and tunnel splitting d_0. Densities of moves and of two-level systems are per eV per Cu site. x is the Sr content per Cu. The slope alpha of the transport rate is defined by hbar/tau_tr = hbar/tau_0 + alpha T and is a pure number.

## Licence

The programs are released under the MIT licence, see `LICENSE`.

## How to cite

V. Galitski, "Charged Glass Mechanism of Strange Metallicity in High-Temperature Superconductors" (2026).

The paper will appear first on PubPhys and then on arXiv. Links and identifiers will be added here when it is posted.

Citation data in machine-readable form: `CITATION.cff`.
