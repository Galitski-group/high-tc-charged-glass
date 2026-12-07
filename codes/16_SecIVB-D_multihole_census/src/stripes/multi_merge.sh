#!/bin/bash
#SBATCH --job-name=multi_merge
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=128 --mem=0
#SBATCH --output=output/%x_%j.out
#SBATCH --error=output/%x_%j.err
# multi_merge.sh: Slurm job script. Merge of the per-sample files of multi_moves.py of one set
# (src/stripes/multi_merge.py only). The merge uses one core. The job of the run asked for a whole node.
# Inputs: SET (name of the set) and its folder DIR (default: output/stripes/$SET), MULTI (folder inside the set folder,
# default multi), NSAMP (number of sample files that must be complete).
# Outputs: multi_summary_<SET>_<stamp>.npz, tls_multi_list_<SET>_<stamp>.npz, multi_numbers_<SET>_<stamp>.json and the
# marker multi.done in the folder $DIR/$MULTI.
# Usage: from the folder 16_SecIVB-D_multihole_census, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> -t <minutes> --export=ALL,SET=WT1q3,MULTI=multi3 src/stripes/multi_merge.sh
# Authors: see the paper.
C=${SLURM_SUBMIT_DIR:-$PWD}   # the folder 16_SecIVB-D_multihole_census
cd $C || exit 1
SET=${SET:?}; MULTI=${MULTI:-multi}; NSAMP=${NSAMP:-128}
PY=${PY:-python3}   # activate your Python environment (numpy, numba) before submitting, or set PY
$PY -c "import numpy" || { echo "python environment not available on $(hostname)"; exit 1; }
D=${DIR:-output/stripes/$SET}
ndone=$(ls $D/$MULTI | grep -c "^m[0-9]*\.done$")
echo "multi_merge $SET/$MULTI: sample files complete $ndone of $NSAMP host $(hostname) $(date)"
[ "$ndone" -ge "$NSAMP" ] || { echo "not all samples complete"; exit 1; }
t0=$(date +%s)
$PY src/stripes/multi_merge.py --multi $D/$MULTI --name $SET
rc=$?
echo "merge exit $rc wall $(( $(date +%s) - t0 ))s $(date)"
[ $rc -eq 0 ] && touch $D/$MULTI/multi.done
exit $rc
