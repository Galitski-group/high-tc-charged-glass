#!/bin/bash
#SBATCH --job-name=tjwall_dmrg_prod
#SBATCH --account=<account>
#SBATCH --partition=standard
#SBATCH --array=0-7
#SBATCH --ntasks=1 --cpus-per-task=64 --mem=200G
#SBATCH -t 12:00:00
#SBATCH --output=output/logs/%x_%A_%a.out
#SBATCH --error=output/logs/%x_%A_%a.err
# Purpose: production job of the t-J DMRG (task field heis = 1; Slurm array of 8 elements): 12x6 box with frozen
# frames, parameters of the paper, N_h = 0..7, in/anti sectors, three starts, chi ladder 250..3000 with early stop.
# 8 shards x 4 processes x 16 threads. Core-hour cap 8 x 64 x 12 = 6144.
# Engine: block2 with its bundled linear-algebra library, no preload (the choice made by the start-up self-test
# of the original job in every array element; the self-test and its helper files are not included).
# Inputs: data/tj_tasks.json. Outputs: $SCRP/results/prod/*.json, $SCRP/mps/prod/, logs under output/logs.
# Usage: from the folder that holds src/, "mkdir -p output/logs" and then "sbatch src/job_tj.sh".
#        Set the account above and, if wanted, the variable SCRATCH_DIR to a scratch folder.
# Authors: see the paper.
set -u
SCRP=${SCRATCH_DIR:-$PWD/output}/tj
mkdir -p output/logs/tasks/prod "$SCRP/results/prod" "$SCRP/mps/prod"
module purge; module load python
PY=python3          # activate your Python environment (block2, numpy) before submitting
K=${SLURM_ARRAY_TASK_ID:-0}; NS=${SLURM_ARRAY_TASK_COUNT:-1}
SCR=/tmp/tjwall_${SLURM_ARRAY_JOB_ID}_$K; mkdir -p "$SCR"
echo "shard $K of $NS  node: $(hostname)  cpu: $(grep -m1 'model name' /proc/cpuinfo)  start: $(date)"
"$PY" src/run_tasks_tj.py --tasks data/tj_tasks.json --shard "$K" --nshards "$NS" \
    --procs 4 --threads 16 --mem_gb 40 --resdir "$SCRP/results/prod" --logdir output/logs/tasks/prod --scratch "$SCR" \
    --persist_root "$SCRP/mps/prod" --deadline $(( $(date +%s) + 42600 )) --min_start 1800
rm -rf "$SCR"
echo "end: $(date)"
