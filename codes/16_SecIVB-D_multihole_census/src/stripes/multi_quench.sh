#!/bin/bash
#SBATCH --job-name=multi_quench
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH --output=output/%x_%j.out
#SBATCH --error=output/%x_%j.err
# multi_quench.sh: Slurm job script. Further quench of one set of the stripe glass against moves of one, two and three
# holes (src/stripes/multi_quench.py), one sample per core.
# Inputs: SET (name of the source set) and its folder DIR written by sw_cool.py (default:
# ../06_Fig7_SecIVA_stripe_glass_annealing/output/$SET, with tables.bin and sNNNN.npz). OUT (name of the new set, default ${SET}q3),
# R2, R3 (ranges of the listed moves in lattice constants, as in multi_set.sh), LAM (lambda of the parabola term in eV;
# 0 for sets without it), NSAMP, SEED0.
# Outputs: the new set folder output/stripes/$OUT (same file names and keys as the source set, plus the record of the
# applied moves). Finished samples are skipped when the job is started again.
# Usage: from the folder 16_SecIVB-D_multihole_census, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> -t <minutes> --export=ALL,SET=WB1 src/stripes/multi_quench.sh
# Partition, time limit and account go on the sbatch command line.
# Authors: see the paper.
C=${SLURM_SUBMIT_DIR:-$PWD}   # the folder 16_SecIVB-D_multihole_census
cd $C || exit 1
SET=${SET:?}; OUT=${OUT:-${SET}q3}; R2=${R2:-99}; R3=${R3:-12}; LAM=${LAM:-0.37}; NSAMP=${NSAMP:-128}; SEED0=${SEED0:-1}
PY=${PY:-python3}   # activate your Python environment (numpy, numba) before submitting, or set PY
$PY -c "import numba" || { echo "python environment not available on $(hostname)"; exit 1; }
D=${DIR:-../06_Fig7_SecIVA_stripe_glass_annealing/output/$SET}
[ -f $D/tables.bin ] || { echo "no tables.bin in $D"; exit 1; }
echo "multi_quench $SET -> $OUT R2 $R2 R3 $R3 lam $LAM samples $NSAMP first seed $SEED0 cores $SLURM_CPUS_PER_TASK host $(hostname) $(date)"
t0=$(date +%s)
$PY src/stripes/multi_quench.py --set $D --out output/stripes/$OUT --nsamp $NSAMP --seed0 $SEED0 --cores "$SLURM_CPUS_PER_TASK" --R2 $R2 --R3 $R3 --lam $LAM
rc=$?
echo "quench exit $rc wall $(( $(date +%s) - t0 ))s $(date)"
[ -f output/stripes/$OUT/set.done ] || exit 1
exit $rc
