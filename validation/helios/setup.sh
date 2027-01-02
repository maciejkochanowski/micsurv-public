#!/bin/bash
# Prepares R with micsurv 0.7.1 (with the validation fixes) and the packages of the simulations.
# Run once on the login node from the folder micsurv_val. Writes helios/env.sh, which the jobs source.
set -euo pipefail
if module -t avail 2>&1 | grep -qi '^r/'; then
  M=$(module -t avail 2>&1 | grep -i '^r/' | sort -V | tail -1)
  echo "module load $M" > helios/env.sh
else
  echo "source \$SCRATCH/miniforge3/etc/profile.d/conda.sh; conda activate \$SCRATCH/micsurv_r" > helios/env.sh
  source $SCRATCH/miniforge3/etc/profile.d/conda.sh
  [ -d $SCRATCH/micsurv_r ] || conda create -y -p $SCRATCH/micsurv_r -c conda-forge r-base=4.4 r-survival r-lpsolve r-lme4 r-readxl r-testthat
fi
source helios/env.sh
mkdir -p $HOME/R/micsurv_lib
echo "export R_LIBS_USER=$HOME/R/micsurv_lib" >> helios/env.sh
export R_LIBS_USER=$HOME/R/micsurv_lib
Rscript -e 'for (p in c("survival","lpSolve","lme4","readxl")) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, lib=Sys.getenv("R_LIBS_USER"), repos="https://cloud.r-project.org")'
R CMD INSTALL -l $HOME/R/micsurv_lib micsurv_0.7.1.tar.gz
Rscript -e 'library(micsurv); cat("micsurv", as.character(packageVersion("micsurv")), "R", R.version.string, "\n")'
mkdir -p logs out
# a short check before the arrays: one condition, 5 repetitions
Rscript sim_operating.R scen.csv 13 5 1 out/check 999 && head -3 out/check/sim_013_1.csv
