# Simulations behind the validation of micsurv

Scripts in this folder are not part of the package (see .Rbuildignore).

- `sim_scenarios.R` writes the 66 conditions (`scen.csv`): type I error with one laboratory, 2-6 laboratories,
  8-38 laboratories with laboratory-by-group differences in one or both groups, unequal laboratories, and power
  for a shift of 0.5 or 1 dilution in the whole distribution or in its lower 30%.
- `sim_operating.R SCENARIO_FILE ROW REPS SEED OUT_DIR [N_PERM]` runs one condition and writes one row per data set:
  p values of the within-laboratory scan, the scan with laboratories as units, the pooled scan, the category
  at the breakpoint, a stratified rank test, the AFT model with model-based and CR2 standard errors, and a
  mixed model with random laboratory intercepts; interval limits for the log2 ratio.
- `sim_summary.R SCENARIO_FILE OUT_DIR SUMMARY_CSV` gives rejection rates with Monte Carlo standard errors,
  interval coverage and width, bias and the median CR2 degrees of freedom.
- `sim_series.R` simulates eight years with year-to-year variation and a lasting step, and counts how often
  `mic_series_scan()` reports a change as kept, partly kept, returned or open.
- `sim_are.R OUT_CSV REPS SEED` estimates how many more isolates the category at one breakpoint needs than the
  MICs read as intervals, for a small shift of a log-logistic distribution.

## Running on a SLURM cluster

`helios/setup.sh` installs R packages and micsurv and runs a five-repetition check; `helios/run_operating.sh`
and `helios/run_series.sh` are array jobs. Each line of `chunks.txt` is `ROW REPS SEED`. On Helios the
full set (3600 chunks, 10 000 data sets per condition and 50 000 for six conditions of main interest)
is expected to take about 150 core-hours. Local adaptations used there: R from the modules GCC/14.3.0 and R/4.5.2,
a `Makevars` given through `R_MAKEVARS_USER` that drops an unreadable Java include path, CMake/3.31.8 for
nloptr.
