#!/bin/bash
#SBATCH --job-name=sw_cool
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH --output=output/%x_%j.out
#SBATCH --error=output/%x_%j.err
# cool_set.sh: Slurm job script for one set of the stripe cooling (src/sw_cool.py): 128 cores, one sample per core.
# Purpose: cools and quenches NSAMP realizations of the Sr positions (seeds SEED0 .. SEED0 + NSAMP - 1) with one table.
# Inputs (sbatch --export=ALL,SET=...,TABLE=...,MODE=...): SET name of the set folder under output/; TABLE table
# file (copied into the set folder as tables.bin the first time); MODE 0 or 1; NSWEEPS; T0, T1 in eV; NSAMP; SEED0.
# Outputs: output/$SET/ (set.json, tables.bin, sNNNN.npz, sNNNN.done, summary.npz, set.done), log in output/.
# Usage: from the folder 06_Fig7_SecIVA_stripe_glass_annealing, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> -t 11 --export=ALL,SET=WB1,TABLE=<table>,MODE=0,NSWEEPS=26073,T0=0.33,T1=1e-4,NSAMP=128,SEED0=1 src/cool_set.sh
# Partition, time limit and account go on the sbatch command line. A set started again skips finished samples.
# Authors: see the paper.
C=${STRIPES_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}   # the folder 06_Fig7_SecIVA_stripe_glass_annealing
cd $C || exit 1
SET=${SET:?}; TABLE=${TABLE:?}; MODE=${MODE:-0}; NSWEEPS=${NSWEEPS:-20000}; T0=${T0:-0.05}; T1=${T1:-1e-4}
NSAMP=${NSAMP:-128}; SEED0=${SEED0:-1}
PY=${PY:-python3}   # activate your Python environment (numpy, numba) before submitting, or set PY
$PY -c "import numba" || { echo "python environment not available on $(hostname)"; exit 1; }
mkdir -p output/$SET
if [ -f output/$SET/tables.bin ]; then
  cmp -s "$TABLE" output/$SET/tables.bin || { echo "table of the set differs from $TABLE"; exit 1; }
else
  cp "$TABLE" output/$SET/tables.bin.tmp && mv output/$SET/tables.bin.tmp output/$SET/tables.bin
fi
echo "set $SET table $TABLE mode $MODE sweeps $NSWEEPS T0 $T0 T1 $T1 samples $NSAMP first seed $SEED0 cores $SLURM_CPUS_PER_TASK host $(hostname) $(date)"
$PY src/sw_cool.py --table output/$SET/tables.bin --out output/$SET --mode "$MODE" --nsweeps "$NSWEEPS" --T0 "$T0" --T1 "$T1" --nsamp "$NSAMP" --seed0 "$SEED0" --cores "$SLURM_CPUS_PER_TASK"
rc=$?
echo "exit $rc $(date)"
[ $rc -eq 0 ] && touch output/$SET/set.done
exit $rc
