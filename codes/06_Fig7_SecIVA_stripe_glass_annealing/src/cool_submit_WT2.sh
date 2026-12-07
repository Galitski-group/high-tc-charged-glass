#!/bin/bash
# cool_submit_WT2.sh: submission of the sets WT2 (seeds 1 to 128) and WT2x (seeds 129 to 1024): Thomas-Fermi table
# with the cooling of the pseudopotential sets WB1 and WB1x (T0 = 0.33 eV, T1 = 1e-4 eV, 26073 sweeps), the
# procedure of the paper (mode 0), 200 x 200, lam = 0.37 eV, nu0 = 0.42, x = 0.15 (constants of src/sw_core.py).
# Inputs: the table file TAB (default: the Thomas-Fermi table in the data folder of 07_Fig8_SecIVA_coulomb_pseudopotential).
# Outputs: eight one-node jobs (src/cool_set.sh, src/cool_setx.sh), which write output/WT2 and output/WT2x.
# Usage: edit <account> and <partition> below, then run once on the login node from any folder:
#   bash src/cool_submit_WT2.sh
# It only calls sbatch and squeue. Limit 11 minutes for each job.
# The pseudopotential sets WB1 and WB1x are submitted in the same way with the pseudopotential table (README.md).
# Authors: see the paper.
C=$(cd "$(dirname "$0")/.." && pwd)   # the folder 06_Fig7_SecIVA_stripe_glass_annealing
cd $C || exit 1
TAB=${TAB:-$C/../07_Fig8_SecIVA_coulomb_pseudopotential/data/tables_L200_tf_D1.bin}
mkdir -p output/WT2x
[ -f output/WT2x/tables.bin ] || { cp $TAB output/WT2x/tables.bin.tmp && mv output/WT2x/tables.bin.tmp output/WT2x/tables.bin; }
S="sbatch --parsable --account=<account> -p <partition> -t 11"
E="TABLE=$TAB,MODE=0,NSWEEPS=26073,T0=0.33,T1=1e-4,NSAMP=128"
ids=$($S --job-name=sw_cool_WT2 --export=ALL,SET=WT2,$E,SEED0=1 src/cool_set.sh) || exit 1
echo "WT2 seeds 1 to 128 job $ids"
for b in 1 2 3 4 5 6 7; do
  s0=$((129 + 128 * (b - 1)))
  j=$($S --job-name=sw_cool_WT2x_b$b --export=ALL,SET=WT2x,$E,SEED0=$s0 src/cool_setx.sh) || exit 1
  echo "WT2x_b$b seeds $s0 to $((s0 + 127)) job $j"
  ids=$ids,$j
done
squeue -j $ids -h -o "%i %j %Q %t %r %l"
