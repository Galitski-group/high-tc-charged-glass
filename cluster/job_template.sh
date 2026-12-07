#!/bin/bash
#SBATCH --job-name=<name>
#SBATCH --account=<account>
#SBATCH --partition=<partition>
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH --time=<hh:mm:ss>
#SBATCH --output=output/logs/%x_%j.out
#SBATCH --error=output/logs/%x_%j.err
# job_template.sh: template of a one-node job for a program of codes/ (Slurm batch system).
# Purpose: runs one program that starts one process per realization on the cores of one node, the layout of
#   the production runs listed in cluster/README.md (128 cores, the whole memory of the node).
# Before submitting:
#   1. Replace <name>, <account>, <partition> and <hh:mm:ss> above. The time limits of the original runs are in
#      cluster/README.md.
#   2. Replace <program> and <options> below by the command of the "How to run" table of the folder,
#      for example: src/sw_cool.py --table <table file> --out output/WB1 --mode 0 --nsweeps 26073 --T0 0.33
#      --T1 1e-4 --nsamp 128 --seed0 1
#   3. Activate a Python environment with the packages of environment/requirements.txt, or set PY.
# Usage: from the folder of codes/ that holds src/, run "mkdir -p output/logs" and then
#   "sbatch <path to this file>". The folder output/logs must exist before sbatch, because Slurm opens the log
#   files before the script starts.
# Inputs and outputs: those of the program. The programs of codes/ write into output/ and never into data/.
# This template was written for this release and has not been submitted in this form. The job scripts in the
# src/ folders of codes/ are the scripts of the original runs with the account and the paths made neutral.
# Authors: see the paper.
set -u
cd "${SLURM_SUBMIT_DIR:-$PWD}" || exit 1
# one thread per process: the programs start one process per core
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=${PY:-python3}
CORES=${SLURM_CPUS_PER_TASK:-1}
echo "start $(date)  cores $CORES"
"$PY" <program> <options> --cores "$CORES"
rc=$?
echo "exit $rc  end $(date)"
exit $rc
