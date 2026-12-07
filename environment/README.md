# Software environment

This folder lists the software that the programs of `codes/` need, with the versions that the run records show. A version that no record holds is written as "version not recorded". No installer is provided. The figure and analysis scripts were run in a clean environment built from `requirements.txt` on 2026-12-06 (last row of the table below). `requirements.txt` holds the Python packages. Its version numbers are those of the package list of the cluster environment as copied on 2026-11-15. Of these, only the numpy version is also printed by a job log of the production runs.

## Versions in the records

| Software | Version in the records | Where the version is recorded |
|---|---|---|
| Python, cluster runs | 3.10.10 | log of the exact-diagonalization job of 2026-10-23 (folder 03). Configuration file of the Python environment of the cluster as copied on 2026-11-15 |
| numpy, cluster runs of October 2026 (folder 03) | 1.26.2 | log of the exact-diagonalization job of 2026-10-23 |
| numpy, cluster runs of November 2026 (folders 06 to 09, 16) | 2.2.6 | logs of the cooling jobs of 2026-11-26. Package list of the environment copy of 2026-11-15 |
| scipy, cluster runs of November 2026 | 1.15.3 | package list of the environment copy of 2026-11-15 |
| scipy, exact-diagonalization job of 2026-10-23 (folder 03) | version not recorded | |
| numba, cluster runs of November 2026 | 0.68.0, with llvmlite 0.50.0 | package list of the environment copy of 2026-11-15. The job logs of 2026-11-26 do not print the numba version |
| block2 with its Python layer pyblock2 (folder 04), cluster runs | version not recorded | |
| block2, environment kept beside the analysis of folder 04 (a laptop environment, not the one of the production runs) | 0.5.3, with numpy 1.26.4, scipy 1.17.1, Python 3.12.12 | configuration file and package list of that environment, read on 2026-12-06 |
| numpy and scipy of the cluster environment of the DMRG runs (folder 04) | numpy 1.26.2, scipy 1.10.1 | log of a test job of that environment of 2026-10-23. The production logs print no versions |
| Matplotlib, figure files of the paper | 3.10.8 for Figs. 1 to 6, 10 and 14. 3.10.5 for Figs. 7, 8, 9, 11, 12 and 13 | metadata of the figure files in `codes/*/figures/` |
| Python, numpy, scipy, Matplotlib of the run of the figure scripts on 2026-12-05 | Python 3.13.6, numpy 2.3.2, scipy 1.16.1, Matplotlib 3.10.5 | record of that run (laptop) |
| Python, numpy, scipy, Matplotlib, numba of the check of 2026-12-06 | Python 3.12, numpy 2.2.6, scipy 1.18.1, Matplotlib 3.10.5, numba 0.68.1 | the 27 figure and analysis scripts of the "Reproduces" tables ran without error; every redrawn figure is pixel-identical to the PNG stored in `figures/` or `data/` (macOS laptop) |
| C++ compiler of the loop-glass programs (not part of this release) | g++ (GCC) 11.3.0, flags `-O2 -std=c++17 -Wall -Wextra -ffp-contract=off` | job log of the loop-glass set of 2026-11-26 (compiler), build file of the programs (flags) |
| Slurm (batch system of the cluster) | version not recorded | |
| Operating system of the cluster | Linux. The module tree of the interpreter is named for Red Hat Enterprise Linux 8 | configuration file of the environment copy |

DMRG is the density-matrix renormalization group. block2 is an open-source DMRG library: repository https://github.com/block-hczhai/block2-preview, documentation https://block2.readthedocs.io/en/latest/, reference H. Zhai, H. R. Larsson, S. Lee and co-authors, "Block2: A comprehensive open source framework to develop and apply state-of-the-art DMRG algorithms in electronic structure and beyond", J. Chem. Phys. 159, 234801 (2023), https://doi.org/10.1063/5.0180424. It is not included in this release and is installed by the user under its own licence (the repository shows the licence files GPL-3.0 and LGPL-3.0, and the install line `pip install block2`). By the header of the DMRG driver of folder 04, the binary package of block2 bundles the Intel Math Kernel Library 2021.4.

Home pages of the other packages: numpy https://numpy.org, scipy https://scipy.org, Matplotlib https://matplotlib.org, numba https://numba.pydata.org, GCC https://gcc.gnu.org, Slurm https://slurm.schedmd.com.

## What each folder of `codes/` needs

| Folder | Python packages | Other |
|---|---|---|
| 01, 05, 13 | numpy, scipy (01), matplotlib | |
| 02, 15 | numpy, scipy | |
| 03 | numpy, scipy, matplotlib (figure script) | Slurm for the job script. About 30 GB of memory per process for the three largest bases |
| 04 | numpy, matplotlib (figure script), block2 for the two DMRG drivers | Slurm for the two job scripts |
| 06, 08, 09, 16 (stripe glass) | numpy, numba, matplotlib. scipy for 09 | Slurm for the job scripts |
| 07 | numpy, scipy, matplotlib | Slurm for the job script of the nonlinear pair energies |
| 10, 11, 12 (loop glass) | numpy, matplotlib for the figure scripts | the C++ programs that generate the loop-glass states are not part of this release |
| 14 | none (hand derivation) | |
| 17 | numpy, matplotlib | |
| 18 and higher | named in the `README.md` of each folder | |

The `README.md` of each folder is the reference for its own requirements. Where it differs from this table, the folder is right.

## Hardware of the cluster runs

The production runs used the Zaratan cluster of the University of Maryland: nodes with 128 AMD EPYC 7763 cores and 512 GiB of memory (as stated in the paper, pp. 13 to 14. The job logs print the processor name "AMD EPYC 7763 64-Core Processor"). The table of the runs with cores, memory and wall times is in `../cluster/README.md`.

## What depends on the versions

- Random numbers. The stripe-glass programs of folders 06, 09 and 16 draw their random numbers inside functions compiled by numba, with the seeds given in the job scripts. A stored state is expected to be reproduced bit for bit with the same versions of numpy and numba. With other versions this is not verified.
- Compiler. The table of the Thomas-Fermi potential (`codes/07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_tf_D1.bin`) was written by the table program of the loop-glass code, built with GCC 11.3.0. That program is not part of this release. A build of it with Apple clang 21.0.0 on arm64 on 2026-12-05 gave a table that differs from it in the last bit of some entries (largest relative difference 1.3e-15). The four pseudopotential tables and the nonlinear table, rebuilt on the same day from the stored Thomas-Fermi table by the Python programs of folder 07, were equal to the stored files byte for byte.
- Matplotlib. A figure file redrawn with another Matplotlib version differs from the stored file in its bytes (the version is written into the file). On 2026-12-05 the figure scripts of Figs. 1 to 11, 13 and 14, in the form they had on that day, were run with Matplotlib 3.10.5 and gave images equal to the stored ones in every pixel. The scripts of this release carry later edits of their headers and paths and were not run again after these edits. The script of Fig. 12 was written after that date.
- numpy 2. `numpy.trapezoid` is called in one unused function of folder 03 and in a one-line check of folder 13. It needs numpy 2.0 or later.
