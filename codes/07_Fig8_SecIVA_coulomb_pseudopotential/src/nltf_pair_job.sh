#!/bin/bash
#SBATCH --job-name=nltf_pair
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --time=00:11:00
#SBATCH --output=output/nltf_pair_%j.out
#SBATCH --error=output/nltf_pair_%j.err
# nltf_pair_job.sh: Slurm job script of src/nltf_pair.py for the table of the paper.
# Purpose: pair energies from nonlinear Thomas-Fermi screening at every lattice displacement up to 14 a (two holes)
# and every shell up to 14 a (hole and Sr ion), box 128 a, 1024 x 1024 nodes: input of the table tables_L200_nltf.
# Inputs: none. Outputs: output/nltf_table_L128_N1024.json, the marker .done and the folder
# output/nltf_table_L128_N1024_parts/ (finished solves, skipped when the job is started again).
# Usage: from the folder 07_Fig8_SecIVA_coulomb_pseudopotential, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> src/nltf_pair_job.sh
# Authors: see the paper.
PY=${PY:-python3}   # activate your Python environment (numpy, scipy) before submitting, or set PY
$PY -c "import numpy, scipy; print('python ok', numpy.__version__, scipy.__version__)" || { echo "PYTHON DID NOT START"; exit 2; }
cd ${SLURM_SUBMIT_DIR:-$PWD} || exit 3   # the folder 07_Fig8_SecIVA_coulomb_pseudopotential
mkdir -p output
OUT=output/nltf_table_L128_N1024
if [ -e $OUT.json ]; then echo "result exists, nothing to do"; exit 0; fi
$PY src/nltf_pair.py $OUT --grids 128:1024 --rmax 14 --extra --procs 128 --tol 1e-8 && touch $OUT.done
