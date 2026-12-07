#!/bin/bash
#SBATCH --job-name=sw_cool_x
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH --output=output/%x_%j.out
#SBATCH --error=output/%x_%j.err
# cool_setx.sh: Slurm job script for one block of 128 seeds of an extended set of the stripe cooling (src/sw_cool.py):
# 128 cores, one sample per core.
# Inputs: variables as in cool_set.sh (SET, TABLE, MODE, NSWEEPS, T0, T1, NSAMP, SEED0). All blocks of a set share one
# folder output/$SET.
# Outputs: the sample files of the block in output/$SET/. A block that ended leaves the marker
# block_b<first seed>_<samples>.done and its summary as summary_b<first seed>_<samples>.npz.
# Usage: from the folder 06_Fig7_SecIVA_stripe_glass_annealing, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> -t 11 --export=ALL,SET=WB1x,TABLE=<table>,MODE=0,NSWEEPS=26073,T0=0.33,T1=1e-4,NSAMP=128,SEED0=129 src/cool_setx.sh
# Partition, time limit and account go on the sbatch command line.
# Authors: see the paper.
C=${STRIPES_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}   # the folder 06_Fig7_SecIVA_stripe_glass_annealing
cd $C || exit 1
SET=${SET:?}; TABLE=${TABLE:?}; MODE=${MODE:-0}; NSWEEPS=${NSWEEPS:-20000}; T0=${T0:-0.05}; T1=${T1:-1e-4}
NSAMP=${NSAMP:-128}; SEED0=${SEED0:?}
PY=${PY:-python3}   # activate your Python environment (numpy, numba) before submitting, or set PY
$PY -c "import numba" || { echo "python environment not available on $(hostname)"; exit 1; }
mkdir -p output/$SET
if [ -f output/$SET/tables.bin ]; then
  cmp -s "$TABLE" output/$SET/tables.bin || { echo "table of the set differs from $TABLE"; exit 1; }
else
  cp "$TABLE" output/$SET/tables.bin.tmp && mv output/$SET/tables.bin.tmp output/$SET/tables.bin
fi
B=$(printf "b%04d_%d" "$SEED0" "$NSAMP")
echo "set $SET block $B table $TABLE mode $MODE sweeps $NSWEEPS T0 $T0 T1 $T1 samples $NSAMP first seed $SEED0 cores $SLURM_CPUS_PER_TASK host $(hostname) $(date)"
$PY src/sw_cool.py --table output/$SET/tables.bin --out output/$SET --mode "$MODE" --nsweeps "$NSWEEPS" --T0 "$T0" --T1 "$T1" --nsamp "$NSAMP" --seed0 "$SEED0" --cores "$SLURM_CPUS_PER_TASK"
rc=$?
echo "exit $rc $(date)"
if [ $rc -eq 0 ]; then
  [ -f output/$SET/summary.npz ] && mv output/$SET/summary.npz output/$SET/summary_$B.npz
  touch output/$SET/block_$B.done
fi
exit $rc
