#!/bin/bash
#SBATCH --job-name=multi_set
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH --output=output/%x_%j.out
#SBATCH --error=output/%x_%j.err
# multi_set.sh: Slurm job script. Moves and two-level systems of n = 1, 2, 3 holes on one set of the stripe glass.
# src/stripes/multi_moves.py (one sample per core, files $DIR/$MULTI/mNNNN.npz, finished samples are skipped when the
# job is started again), then src/stripes/multi_merge.py (summary, lists, numbers; stamped names, never overwritten).
# Variables (sbatch --export=ALL,SET=...): SET = name of the set, DIR = its folder (default output/stripes/$SET, written
# by multi_quench.sh; it must hold tables.bin and sNNNN.npz);
# R2, R3 (ranges of the group searches in lattice constants), DMAX (largest number of arrangements of a quantum group),
# LAM (lambda of the parabola term in eV; 0 for sets without it), NSAMP, SEED0, MULTI (name of the output folder
# inside the set folder), MERGE (0: no merge, for the first of two jobs that split a set by sample range).
# R2 = 99 (L = 200) takes every pair of holes up to half the lattice: the pairs coupled through the wall term have no range.
# QKS, QK: the quantum part of every sample divided into QKS pieces by wall, this job computes piece QK (0 .. QKS-1; piece 0
# also does the classical part); submit one job per piece, on one node each. The job that finds all sample files complete
# runs the merge (once: a lock folder).
# MNAME: name used in the merged file names (default the set name; for a block of an extended set for example WB1xq3_b0129);
# the merge takes the seeds SEED0 .. SEED0 + NSAMP - 1 only.
# QFROM: name of an earlier output folder of the same set whose quantum part is reused (the classical part is computed anew).
# CFROM: name of an earlier output folder of the same set whose classical part (cNNNN.npz) is reused (the quantum part is computed anew).
# TEST=1: src/stripes/multi_test.py runs beside the set on one core with the table files TEST_TABLES (default: the
# pseudopotential and the Thomas-Fermi table of 07_Fig8_SecIVA_coulomb_pseudopotential; log in output/).
# Usage: from the folder 16_SecIVB-D_multihole_census, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> -t <minutes> --export=ALL,SET=WB1q3,MULTI=multi3,QKS=2,QK=0 src/stripes/multi_set.sh
# Partition, time limit and account go on the sbatch command line.
# Authors: see the paper.
C=${SLURM_SUBMIT_DIR:-$PWD}   # the folder 16_SecIVB-D_multihole_census
cd $C || exit 1
SET=${SET:?}; R2=${R2:-99}; R3=${R3:-12}; DMAX=${DMAX:-1500}; LAM=${LAM:-0.37}; NSAMP=${NSAMP:-128}; SEED0=${SEED0:-1}
MULTI=${MULTI:-multi}; MERGE=${MERGE:-1}; MNAME=${MNAME:-$SET}; QKS=${QKS:-1}; QK=${QK:-0}; QFROM=${QFROM:-}; CFROM=${CFROM:-}; TEST=${TEST:-0}
PY=${PY:-python3}   # activate your Python environment (numpy, numba) before submitting, or set PY
$PY -c "import numba" || { echo "python environment not available on $(hostname)"; exit 1; }
D=${DIR:-output/stripes/$SET}
[ -f $D/tables.bin ] || { echo "no tables.bin in $D"; exit 1; }
echo "multi_set $SET out $MULTI R2 $R2 R3 $R3 dmax $DMAX lam $LAM samples $NSAMP first seed $SEED0 piece $QK of $QKS cores $SLURM_CPUS_PER_TASK host $(hostname) $(date)"
TEST_TABLES=${TEST_TABLES:-../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_switch.bin ../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_tf_D1.bin}
if [ "$TEST" = "1" ]; then $PY src/stripes/multi_test.py $TEST_TABLES > output/multi_test_in_${SLURM_JOB_ID}.out 2>&1 & fi
t0=$(date +%s)
$PY src/stripes/multi_moves.py --set $D --out $D/$MULTI --nsamp $NSAMP --seed0 $SEED0 --cores "$SLURM_CPUS_PER_TASK" --R2 $R2 --R3 $R3 --dmax $DMAX --lam $LAM --qchunks $QKS --qchunk $QK ${QFROM:+--qfrom $D/$QFROM} ${CFROM:+--cfrom $D/$CFROM}
rc=$?
echo "moves exit $rc wall $(( $(date +%s) - t0 ))s"
[ $rc -eq 0 ] || exit $rc
[ "$MERGE" = "1" ] || exit 0
ndone=0
for s in $(seq $SEED0 $(( SEED0 + NSAMP - 1 ))); do [ -f $D/$MULTI/m$(printf %04d $s).done ] && ndone=$(( ndone + 1 )); done
echo "sample files complete in seeds $SEED0 to $(( SEED0 + NSAMP - 1 )): $ndone of $NSAMP"
[ "$ndone" -ge "$NSAMP" ] || { echo "not all samples complete: no merge in this job"; exit 0; }
mkdir $D/$MULTI/merge.lock.$MNAME 2>/dev/null || { echo "merge is done by another job"; exit 0; }
$PY src/stripes/multi_merge.py --multi $D/$MULTI --name $MNAME --seed0 $SEED0 --nsamp $NSAMP
rc=$?
echo "merge exit $rc wall $(( $(date +%s) - t0 ))s $(date)"
[ $rc -eq 0 ] && touch $D/$MULTI/multi.done.$MNAME
if [ "$TEST" = "1" ]; then wait; grep RESULT output/multi_test_in_${SLURM_JOB_ID}.out; fi
exit $rc
