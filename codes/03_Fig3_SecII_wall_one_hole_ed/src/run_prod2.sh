#!/bin/bash
#SBATCH -J lfs_prod2
#SBATCH --account=<account>
#SBATCH -p standard
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=128
#SBATCH --mem=0
#SBATCH -t 04:00:00
#SBATCH --output=output/logs/%x_%j.out
#SBATCH --error=output/logs/%x_%j.err
# Purpose: the production job of the one-hole exact diagonalization (task set prod2 of wall_ed_driver.py).
# Inputs: none. Outputs: basis files, the task list and the result files under $SCR, logs under output/logs.
# Usage: from the folder that holds src/, run "mkdir -p output/logs" and then "sbatch src/run_prod2.sh"
#        (Slurm batch system; one node with 128 cores and about 500 GB of memory was used).
#        Set the account above and, if wanted, the variable SCRATCH_DIR to a scratch folder.
# Authors: see the paper.
# Stage A: eight parameter-free bases in parallel processes (NN one-hole Dmax 16: bulk, comp, wall0; NN pair Dmax 14;
#          T123 one-hole Dmax 14: bulk, comp, wall0; T123 pair Dmax 12), saved atomically; finished bases not redone.
# Stage B: 1160 Lanczos tasks: NN J/t = 4, 2, 1, 2/3, 0.5, 0.4, 0.35, 1/3, 0.14/0.43, 1/4, 1/6, 1/10 at D' = 10, 12, 14
#          (and 16 for J/t <= 0.5), pair D' = 8..14 both density conventions; T123 at (t2, t3, J) = (-0.17, 0.10, 0.14/0.43),
#          (-0.17, 0.10, 0.30), (-0.17, 0.08, 0.30), (-0.30, 0.20, 0.40), D' = 11..14, pair D' = 9..12.
#          Memory-aware: tasks with N >= 1e7 on 32 workers first, then the rest on 120; results appended per task.
module purge
module load python
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
PY=python3          # activate your Python environment (numpy, scipy) before submitting
DRV=src/wall_ed_driver.py
SCR=${SCRATCH_DIR:-$PWD/output}/prod2
export BASIS_DIR=$SCR/bases
mkdir -p $SCR/bases $SCR/results
echo "node $(hostname) cores $SLURM_CPUS_PER_TASK start $(date)"
for n in T123_wall0_D14 T123_bulk_D14 NN_wall0_D16 T123_comp_D14 NN_bulk_D16 NN_comp_D16 T123_pair_D12 NN_pair_D14; do
  if [ ! -f $BASIS_DIR/basis_$n.npz ]; then
    "$PY" $DRV --mode enum --name $n > output/logs/prod2_enum_${n}_${SLURM_JOB_ID}.log 2>&1 &
  fi
done
wait
echo "enum done $(date)"; tail -n 1 output/logs/prod2_enum_*_${SLURM_JOB_ID}.log
"$PY" $DRV --mode tasks --set prod2 --out $SCR/results/tasks_prod2.json
"$PY" $DRV --mode lanczos --tasks $SCR/results/tasks_prod2.json --cores 120 --out $SCR/results/prod2_results.json
echo "end $(date)"
