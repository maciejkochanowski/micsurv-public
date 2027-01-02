#!/bin/bash
#SBATCH -J micsurv_series
#SBATCH -p plgrid
#SBATCH -N 1
#SBATCH -c 1
#SBATCH --mem=3G
#SBATCH -t 03:00:00
#SBATCH -o logs/%x_%A_%a.log
# One array task = 40 repetitions of every condition of sim_series.R.
# Usage: sbatch -A <grant>-cpu --array=1-50 helios/run_series.sh
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 LANG=C.UTF-8 LC_ALL=C.UTF-8
[ -f helios/env.sh ] && source helios/env.sh
mkdir -p out/series
F=out/series/series_${SLURM_ARRAY_TASK_ID}.csv
[ -s $F ] && { echo exists; exit 0; }
Rscript sim_series.R $F 40 $((500000 + SLURM_ARRAY_TASK_ID)) 999
