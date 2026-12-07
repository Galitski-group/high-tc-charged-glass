#!/bin/bash
#SBATCH --job-name=dos_set
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16 --mem=16G
#SBATCH --output=output/%x_%j.out
#SBATCH --error=output/%x_%j.err
# dos_set.sh: Slurm job script. Classical one-hole moves (src/dos_moves.py) and quantum two-level systems of H_w
# (src/dos_hw.py) of one set of quenched states of the stripe glass.
# Inputs: SET (name of the set, used as the tag of the file names) and the set folder DIR written by sw_cool.py
# (default: ../06_Fig7_SecIVA_stripe_glass_annealing/output/$SET).
# Outputs: dos_moves_<SET>_*.npz, dos_hw_<SET>_*.npz, tls_list_<SET>_*.npz and the markers dos_moves_R<n>.done,
# dos_hw_R<n>.done in the folder OUT (default: output/$SET of this folder).
# 16 cores and 16 GB are enough: under one minute for 128 samples at L = 200.
# Usage: from the folder 08_Fig9_SecIVA-B_stripe_glass_densities, after "mkdir -p output" and with your Python environment active:
#   sbatch --account=<account> -p <partition> -t 9 --export=ALL,SET=WB1 src/dos_set.sh
# optional variables: TW (hops in meV, default 0,0.3,1,3,10,30,61), ELISTK (cut of the lists in K, default 600),
# STAGES ("moves", "hw" or "moves hw", default both: for a large set the two programs go into two jobs),
# LAM (stiffness of the wall term in eV; default: the value in set.json of the set, else 0.37)
# Authors: see the paper.
C=${SLURM_SUBMIT_DIR:-$PWD}   # the folder 08_Fig9_SecIVA-B_stripe_glass_densities
cd $C || exit 1
SET=${SET:?}; TW=${TW:-0,0.3,1,3,10,30,61}; ELISTK=${ELISTK:-600}; LAMOPT=${LAM:+--lam $LAM}
PY=${PY:-python3}   # activate your Python environment (numpy, numba, scipy) before submitting, or set PY
$PY -c "import numba, scipy" || { echo "python environment not available on $(hostname)"; exit 1; }
D=${DIR:-../06_Fig7_SecIVA_stripe_glass_annealing/output/$SET}
OUT=${OUT:-output/$SET}; mkdir -p $OUT
[ -e $D/tables.bin ] || { echo "no table file $D/tables.bin"; exit 1; }
n=$(ls $D/s[0-9][0-9][0-9][0-9].done 2>/dev/null | wc -l)
echo "host $(hostname) cores $SLURM_CPUS_PER_TASK set $SET finished samples $n table md5 $(md5sum $D/tables.bin | cut -d' ' -f1) start $(date)"
[ "$n" -gt 0 ] || { echo "no finished samples"; exit 1; }
rc=0
STAGES=${STAGES:-moves hw}
if [[ " $STAGES " == *" moves "* ]] && [ ! -e $OUT/dos_moves_R$n.done ]; then
  $PY src/dos_moves.py --set $D --cores $SLURM_CPUS_PER_TASK --elistK $ELISTK $LAMOPT --tag $SET --out $OUT && touch $OUT/dos_moves_R$n.done || rc=1
fi
if [[ " $STAGES " == *" hw "* ]] && [ ! -e $OUT/dos_hw_R$n.done ]; then
  $PY src/dos_hw.py --set $D --cores $SLURM_CPUS_PER_TASK --tw $TW --elistK $ELISTK $LAMOPT --tag $SET --out $OUT && touch $OUT/dos_hw_R$n.done || rc=1
fi
echo "exit $rc end $(date)"
exit $rc
