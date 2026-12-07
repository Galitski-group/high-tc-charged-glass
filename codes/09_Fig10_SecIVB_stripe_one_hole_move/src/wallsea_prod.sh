#!/bin/bash
#SBATCH --job-name=wallsea_prod
#SBATCH --account=<account>
#SBATCH --partition=standard
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH -t 01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# Purpose: production run of wallsea_v2.py on one node of 128 cores under the Slurm scheduler.
# First 256 Sr arrangements of both modes as a check (tag check), then 7000 arrangements per mode (tag prod).
# The figure of this folder uses the file of mode walls, tag prod.
# Inputs: none. Outputs: output/dos_<mode>_..._<tag>_c128_<date-time>.npz (four files), logs/<job name>_<job id>.out.
# Usage: from the folder that holds this script and wallsea_v2.py: mkdir -p logs; sbatch wallsea_prod.sh
# Recorded wall time of the four steps on 128 cores: 23 min 51 s in all (mode walls, 7000 arrangements: 429 s
# after 61 s of compilation).
# Authors: see the paper.
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
module purge >/dev/null 2>&1; module load python >/dev/null 2>&1
# activate your Python environment (numpy, scipy, numba) here
PY=python3
echo "node $(hostname) start $(date)"
$PY wallsea_v2.py --mode walls --nsamp 256  --cores 128 --tag check || exit 1
$PY wallsea_v2.py --mode sea   --nsamp 256  --cores 128 --tag check || exit 1
$PY wallsea_v2.py --mode walls --nsamp 7000 --cores 128 --tag prod  || exit 1
$PY wallsea_v2.py --mode sea   --nsamp 7000 --cores 128 --tag prod  || exit 1
echo "end $(date)"
