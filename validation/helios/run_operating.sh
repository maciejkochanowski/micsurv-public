#!/bin/bash
#SBATCH -J micsurv_val
#SBATCH -p plgrid
#SBATCH -N 1
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH -t 02:00:00
#SBATCH -o logs/%x_%A_%a.log
# One array task = one chunk of repetitions of one condition of sim_operating.R.
# Usage (from the folder that holds sim_operating.R, scen.csv and chunks.txt):
#   sbatch -A <grant>-cpu --array=1-$(wc -l < chunks.txt)%500 helios/run_operating.sh
# chunks.txt: one line per task, "ROW REPS SEED".
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LANG=C.UTF-8 LC_ALL=C.UTF-8
[ -f helios/env.sh ] && source helios/env.sh
read ROW REPS SEED < <(sed -n "${SLURM_ARRAY_TASK_ID}p" chunks.txt)
OUT=out/operating; mkdir -p $OUT
[ -s $OUT/$(printf 'sim_%03d_%d.csv' $ROW $SEED) ] && { echo exists; exit 0; }
Rscript sim_operating.R scen.csv $ROW $REPS $SEED $OUT 999
