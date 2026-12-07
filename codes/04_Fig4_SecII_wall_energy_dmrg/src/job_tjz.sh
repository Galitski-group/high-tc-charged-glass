#!/bin/bash
#SBATCH -J wallnc_prod1
#SBATCH --account=<account>
#SBATCH -p standard
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=240G
#SBATCH -t 09:30:00
#SBATCH --array=0-7
#SBATCH --output=output/logs/%x_%A_%a.out
#SBATCH --error=output/logs/%x_%A_%a.err
# Purpose: production job of the t-J_z DMRG (Slurm array of 8 elements).
# Each array element = one shard (64 cores: 4 tasks x 16 threads) of data/tjz_tasks.json (221 tasks), taken in
# (priority, N_h, start, sector) order round-robin over the shards: 10 paper point core (3 starts each, anti next
# to its in-sector partner), 11 paper secondary 2S^z, 20-21 NN t/J = 3.07, 2, 4 core (2 starts), 25 NN secondary,
# 30 density-term-off control, 40 cylinder benchmark. The wall limit cuts the tail, never the paper point.
# Core-hour cap = (array size) x 64 x (wall hours) = 8 x 64 x 9.5 = 4864.
# Engine: block2 with its bundled linear-algebra library, no preload (the choice made by the start-up self-test
# of the original job in every array element; the self-test and its helper files are not included).
# Resumable: resubmitting skips done tasks and resumes partial tasks from their last chi stage.
# Inputs: data/tjz_tasks.json. Outputs: $SCRP/results/overnight/*.json (one per task, rewritten after every chi
# stage), $SCRP/mps/overnight/, logs under output/logs. /tmp scratch removed at end.
# Usage: from the folder that holds src/, "mkdir -p output/logs" and then "sbatch src/job_tjz.sh".
#        Set the account above and, if wanted, the variable SCRATCH_DIR to a scratch folder.
# Authors: see the paper.
SCRP=${SCRATCH_DIR:-$PWD/output}/tjz
mkdir -p output/logs/tasks/overnight "$SCRP/results/overnight" "$SCRP/mps/overnight"
module purge
module load python
PY=python3          # activate your Python environment (block2, numpy) before submitting
SCR=/tmp/wallnc_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; mkdir -p "$SCR"
K=${SLURM_ARRAY_TASK_ID:-0}; NS=${SLURM_ARRAY_TASK_COUNT:-1}
echo "shard $K of $NS  node: $(hostname)  cpu: $(grep -m1 'model name' /proc/cpuinfo)  start: $(date)"
LOGD=output/logs/tasks/overnight
LEFT=$(squeue -h -j "${SLURM_ARRAY_JOB_ID}_${K}" -o %L)
DEADLINE=$("$PY" -c "import time
try:
    s='$LEFT'.strip();d,_,h=s.rpartition('-');p=[int(x) for x in h.split(':')];p=[0]*(3-len(p))+p
    left=int(d or 0)*86400+p[0]*3600+p[1]*60+p[2]
except Exception:
    left=34200
print(int(time.time()+left-600))")
echo "time left $LEFT, runner deadline $(date -d @$DEADLINE)"
"$PY" src/run_tasks_tjz.py --tasks data/tjz_tasks.json --shard "$K" --nshards "$NS" \
    --procs 4 --threads 16 --mem_gb 40 --resdir "$SCRP/results/overnight" --logdir "$LOGD" --scratch "$SCR" \
    --persist_root "$SCRP/mps/overnight" --deadline "$DEADLINE" --min_start 1800
rm -rf "$SCR"
echo "end: $(date)"
