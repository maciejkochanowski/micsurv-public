# micsurv 0.7.2

Report

* With two to five laboratories the report compares the isolates within the
  laboratories. Before, the laboratory was always the unit, no p value could fall
  below 0.05, and the report wrote "no difference" however large the difference
  was. The report says that the result holds for these laboratories and how many
  are needed for a statement about laboratories in general. The interval of the ratio
  of MICs keeps the laboratory as the unit, and the report says so.
* Groups that are not periods, such as host species, are no longer described as
  a change in time.
* A new section, The data, counts in both groups the results left out, isolates
  from laboratories with one group only and repeated results of one isolate. It
  points out missing results that are more common in one group, laboratory names
  that may be one laboratory, and a breakpoint that is not a tested
  concentration.
* A percentage resistant without a shown difference is described as such, and not
  as unchanged. When the plates do not tell it, the report says so.
* A comparison that cannot be made is explained: no laboratory with both groups,
  all isolates with the same result, a group that is not in the data.
* A change that held in the later periods is described as lasting so far, to be
  judged against the ups and downs between the other periods.
* The file is named after the antibiotic and the groups.

Calculations

* Permutation p values no longer depend on the order of the rows. Before, the
  same table sorted differently gave a slightly different p value with the same
  seed. Tables sorted by laboratory give the p values of 0.7.1.
* Tests compare the functions with independent computations and with published
  MIC data. The simulation scripts are in the folder validation/ of the
  repository.

Reading files and the app

* `read_mic_table(ge = "previous")` reads results such as >=8 at the end of a
  plate, as some instruments write them. The app offers it when the file has them.
* Results such as <0.25 at the lowest concentration of a plate are read as <=0.25,
  and the report counts them. Before, they were left out as unreadable.
* The app takes the breakpoint as EUCAST (above) or CLSI (this value or more)
  writes it, and shows the value used.
* The app says when the settings have changed since the report was made, and the R
  code belongs to the report shown. Results of a control strain are no longer
  carried over to another file.
* The table of the comparison can be downloaded as CSV. Files up to 100 MB can be
  uploaded.

# micsurv 0.7.1

Reading files

* `read_mic_table()` is new. It reads the MICs and the tested concentrations
  from Excel workbooks and from text files separated by commas, semicolons or
  tabs, with decimal points or commas, in UTF-8, UTF-16 or windows-1250. It also
  reads tables with one column per antibiotic, a sign in its own column, and
  concentrations that depend on the antibiotic. A file that cannot be read to
  its end stops with the line or row named.
* The app reads its files with `read_mic_table()`, and the R code that it shows
  repeats the report for any of these files. Before, a file in windows-1250 was
  read only up to the first letter outside ASCII, and concentrations with a
  decimal comma were dropped. The app now says at the top how many MICs could
  not be read.
* The app also runs in the browser without R, at
  https://maciejkochanowski.github.io/micsurv/.
* Templates for the files are in `extdata/template` and can be downloaded in the
  app.

Report

* The report opens with the finding in plain words and a table of the two
  groups: isolates, MIC50, MIC90, percentage resistant and percentage above the
  concentration of the largest difference.
* MICs that cannot be compared, because they could not be read or have no group,
  laboratory or antibiotic, are counted by reason at the top of the report.
  Before, those without a group or antibiotic were left out without a message.
* Figure 2 shows the same percentages as the table below it; the table also gives
  the difference within laboratories.
* The report states which plates the two groups share
  (`mic_panel_comparability()`) and the share of isolates in a group with higher
  MICs (`mic_tail_mixture()`).
* `control` of `mic_report()` counts a row as several results when the import has
  a count column.

The functions of 0.6.24 and their results are unchanged.

# micsurv 0.7.0

New

* `mic_report()` answers the seven questions of a comparison of two groups of
  isolates from `mic_compare()`, `mic_identification_report()` and, when the
  data hold later periods, `mic_series_scan()`. `write_mic_report()` writes the
  result as one self-contained HTML file with five figures, the tables, the
  methods and the R code that repeats the report.
* `run_micsurv_app()` opens the app of the package. It reads a table of MICs,
  writes the report of `mic_report()` and shows the R code that writes the same
  file; with the same data and settings the two files are identical.
* `inst/web/app.R` and `.github/workflows/app-pages.yml` publish the app with
  shinylive on GitHub Pages.
* Example files for the app in `extdata/app_example`.

No function of 0.6.24 was changed; the results of the analyses are the same.

# micsurv 0.6.24

Corrections

* `mic_compare()` compared the results of several antibiotics as if they were one
  when the data had a column such as `antibiotic` and no antibiotic was named.
  It now stops and says how to name one.
* `mic_information_ladder()` gave a number of isolates for categories whose
  difference points the other way than that of the MICs: a study with only S or R
  would then show a fall, not the rise that the MICs show. It now says that no
  number of isolates is enough. The numbers for the MICs do not change.
* A model with laboratories and without refits had empty limits in
  `tidy_micsurv()`, `summary()`, `cluster_contrast()`, `compare_micsurv_dist()`,
  `predict_mic_quantiles()`, `mic_quantile_report()` and the plots, and
  `mic_contrast_report()` stopped. The default is now the interval with the
  laboratory as the unit (`"cluster_cr2"`). The ratios and
  every interval method named in a call are unchanged.
* `mic_information_ladder()` printed no limits when no number of isolates is
  enough. It now prints them, for example "none suffices (11,670 to no number)".
* When every laboratory holds identical MICs, the interval with laboratories as
  units is no longer given as a single point; the status says why.
* The limits of `mic_quantile_bound_ci()` could lie between two tested
  concentrations, for example 1.45 mg/L. They are now resampled values, that is
  tested concentrations.
* The degrees of freedom of a row without an interval are `NA`.
* `mic_identification_report()` and `mic_information_ladder()` without a named
  method asked for laboratories also when the model had none, so a laboratory
  that works alone got no answer. The default is now the interval of the model
  there; with laboratories it stays the CR2 interval.
* A laboratory column that holds one laboratory made this laboratory the unit, so
  `mic_compare()` and `mic_cutoff_scan()` gave p = 1 and the ratio of the MICs had
  no interval. Isolates are now the units there. The results equal those without
  the column, and the printed results say that they hold for this laboratory alone.
* `mic_category_check()` needed clusters for its limits. Without them it now draws
  isolates.
* `predict_mic_quantiles()` advised to report a limit such as >4 mg/L also when the
  MICs of the group put the MIC50 on the plate. It now gives this advice only where
  the MICs agree. The new column `report_as` holds the limit.
* `mic_identification_report()` says that a limit it reports holds for the isolates
  tested, and writes "above 1" or "no limit" where it wrote "between 1 and Inf" or
  "between 0 and Inf".
* `mic_quantile_bound_ci()` no longer compares a group with itself.
* The printed reports keep to the width of the line, and laboratories are no
  longer called levels.
* When a group holds only limits (<= or >), the error names that cause with every
  version of survival. With survival 3.8 it could name the spread of the MICs.
* The printed result of `mic_series_scan()` wrote "none of the 1 changes" for a
  single change and printed a column without entries.

New

* `mic_panel_comparability()` takes the result of `import_mic_table()` with
  `group`.
* The ratio of MICs carries the column `fixed_by_plate`: whether the plates reach
  the MIC50 of both groups. MIC50 and MIC90 that no plate measured are marked in
  the column `tested_range`.
* `tidy_micsurv()` has the columns `variable` and `compares`, which name the two
  groups of each ratio.
* The interval with laboratories as units is calculated about eight times faster
  with 400 laboratories.

Wording

* Printed results start with the answer in one or two sentences, then give the
  numbers, in the words of a microbiology laboratory: MIC, tested range,
  laboratory, percentage of isolates with a higher MIC, twofold dilution. The
  labels in the plots use the same words.
* The default plot of `mic_review()` shows percentages of isolates on an axis
  that fits the differences. It ran from -1 to 1.
* When a ratio cannot be calculated because the MICs that decide on it are all
  limits (<= or >), the message says so and names the functions that still
  compare the groups.
* The help pages and the README say what each function is for. The README opens
  with the report in two calls and the function for each of seven questions.

# micsurv 0.6.23

* `mic_identification_report()` could print a ratio that the plates cannot fix,
  "120 times" for two years with both MIC50 above the plate, when it was given
  `mic_quantile_bounds()` of the whole sample or a contrast computed earlier. The
  range that the readings allow, and the share of isolates from laboratories whose
  plates reach both MIC50, now decide in every case, also for laboratories coded
  by number; `cluster_contrast()` carries both (`plate_bounds`).
* The isolates at two single values of a number such as age no longer set a limit
  to a ratio that comes from a trend over all isolates.
* The row of the 0.5 quantile decides about the ratio of medians. With `probs =
  c(.9, .5)` in `mic_quantile_bound_ci()` the row of the 0.9 quantile did.
* A share of the difference below 0 or above 100% is no longer written as a
  share: the sentence says that the categories order the groups the other way,
  or show a larger difference, and only when the categories show a difference.
* A fitted ratio outside the range that the readings allow is reported with that
  range. A contrast without its readings is reported as not checked in the
  sentence itself.
* `mic_contrast_report()`, `mic_distribution_report()`, `mic_review()` and
  `mic_information_ladder()` printed a fitted ratio without a warning where the plates do not reach both MIC50. They
  now say that it rests on the assumed shape.
* `mic_tail_mixture()` left out `count` in the fit it starts from and used one
  starting point. Counts and one row per isolate could give different results,
  and the fit could stop at a poor solution with status `ok`. It now weights the
  start, starts from every division of the isolates at a concentration of the
  plate and keeps the best. The second group is always the higher one when all
  isolates are eligible; the model written without an intercept could return the
  lower one. `thin_support` of a shifted group counts the isolates of the smaller
  group, and a default fit that finds nothing above the plate names
  `component = "shift"`.
* `mic_tail_mixture_test()` used one degree of freedom for the shifted component,
  which adds two parameters, and found a second group in 15 to 37% of simulated
  samples without one (loglogistic, lognormal and Weibull, 100 to 1,500
  isolates). With two degrees of freedom it is 3 to 8%, and `n_boot` takes the
  p-value from simulation on the plates of the isolates. Its one-group fit could
  stop at its start and make the statistic many times too large; it now starts
  from the survival fit as well.
* `mic_cutoff_scan()` and `mic_compare()` printed the percentages of all isolates
  beside a p-value from the comparison within laboratories. When the groups came
  from laboratories of different MIC levels in different proportions, the
  sentence could state the opposite direction. It then gives the percentages
  within laboratories, with the plain ones beside them.
* A breakpoint is tested in every laboratory whose plates decide it, also when
  other laboratories read a shorter plate. When it cannot be compared the
  sentence says why, and `status` in `breakpoints` holds the reason.
* `mic_compare()` names laboratories instead of strata and clusters, and says
  that a shift of the test is not excluded when no control strain is given.
* `mic_cutoff_scan()` said that a breakpoint is not decided by every reading when
  no reading ended there, or when no isolate lay above it. It now gives the shares.
* `mic_compare()` accepted `breakpoint` and did not report it. It now does, and
  names the concentrations it could not compare.
* `mic_quantile_bound_ci()` with `count` and no cluster resampled the rows of the
  counts. It now resamples isolates. A cluster without isolates is not a unit.

# micsurv 0.6.22

* `mic_compare()` reported "no change" of the control strain whatever the number
  of its readings: with three readings per group it did so in every simulated
  study in which the test had moved by a whole dilution. The report now says
  whether the control readings rule out a shift of `margin` dilutions, or are
  too few to tell, and gives the p-value and the readings per group. The same is
  given for each other antibiotic (`shift_excluded`, `p_shift`).
* `mic_compare()` with `laboratory` took the laboratory as the unit for the
  control strain too. A control read in fewer than six laboratories could then
  never show a change. Its readings are now compared within laboratories.
* Where the plate hides a shift, because at least half of the control readings
  lie at or below its lowest concentration or above its highest, the report says
  so and gives their number (`n_outside`): more readings would not help.
* `mic_compare()` stopped when any reading was missing or could not be read.
  Such readings are now left out, and the report counts them by group.
* `margin` compared a moved concentration with the label on the plate, so twice
  0.12 was not 0.25. On plates written with 0.12, 0.06 or 0.03 a difference
  larger than the margin could be missed, and a control that had not moved could
  be reported as unable to rule out a shift. Labels of one twofold dilution are
  now one concentration in `mic_cutoff_scan()`, `mic_series_scan()` and
  `mic_compare()`. Plates written in full (0.125, 0.0625) give the same results
  as before.
* Laboratories that write one dilution as 0.12 and as 0.125 were compared at two
  concentrations, or were dropped from the comparison at that breakpoint.
  `import_mic_table()` now gives such a dilution one value, the one most plates
  use, and the scans treat the two as one. A breakpoint of 0.125 is found on a
  plate written 0.12.
* `plot()` works on a model from `fit_micsurv()`.
* Help page of `mic_category_check()`: two percentages rounded correctly (6.9
  and 1.9).

# micsurv 0.6.21

* The test with clusters as units reported differences far too often when one
  group was small: in a simulation without a difference (8 laboratories, 600
  reference and 8 comparison isolates each) in one study in three. This affected
  `mic_category_check()` and `mic_information_ladder()` with `cluster`. The
  variance between clusters is now never taken below the sampling variance, and
  where clusters hold both groups the reference values come from permutations
  within strata.
* `mic_cutoff_scan()` and `mic_series_scan()` gain `cluster`, with the same
  test. Without it, a change that differs between laboratories could be reported
  as a change.
* Both gain `margin`: whether a difference is larger than a shift of every
  reading by that many twofold dilutions.
* New `mic_compare()`: one report from a table of readings, with the readings of
  a control strain and of other antibiotics on the same isolates.
* The concentration a scan reports is, among those at which the difference is
  shown, the one where the groups differ most. This matters only for cluster
  tests, where several concentrations can share the largest statistic.
* `mic_information_ladder()`: when each cluster was also its own stratum, the
  variance between clusters came out as zero and the numbers of isolates and
  their limits were wrong. Numbers for isolates as units are unchanged.
* Rounded labels of twofold dilutions (0.12, 0.06, 0.03 and lower) are read on
  plates written in full, and the reverse.
* `import_mic_table()` warns when readings could not be read.

# micsurv 0.6.20

* The bias-reduced variance (CR2) keeps the whole score of every cluster. The
  adjustment exists only in the directions in which the observed information of
  a cluster is positive, and the score in the other directions was left out.
  Such directions are common in a model without a level for each laboratory
  when laboratories differ in level, and there the interval for the MIC50 or
  MIC90 of a group was too short: in 40 simulated designs with 6 to 38
  laboratories the 95% interval contained the true value in 88.8 to 97.3% of
  samples before and in 93.6 to 97.6% now. Results change only where a cluster
  has such a direction.
* `mic_category_check()` with `cluster` says when too few clusters add to the
  comparison for a p-value below the level (fewer than six at 5%), and returns
  their number as `clusters_contributing`.
* `mic_identification_report()`: a limit that does not exclude a ratio of 1,
  such as "more than 0.5 times", now says that it leaves open in which group
  the median was higher.
* The vignette `article_examples` uses one model, with the laboratory held
  equal, in the whole erythromycin example. The numbers of isolates are the
  same.

# micsurv 0.6.19

* The vignette `article_examples` calls `mic_identification_report()` with the
  fitted model: for erythromycin in dogs it prints why no ratio is reported,
  and for cefovecin the report is made from the model instead of a contrast
  computed earlier. The R code of the package is that of 0.6.18.

# micsurv 0.6.18

* `mic_identification_report()` called with a fitted model and no `bounds` now
  reads from the readings of that model whether they fix the ratio of the two
  medians. Until now the limits had to be computed with
  `mic_quantile_bound_ci()` and passed in; without them the report gave the
  fitted ratio even when a median lay beyond the plate.
* When the model holds categorical predictors equal (laboratories with plates
  of their own), the medians are also read within each level. The ratio counts
  as fixed by the readings when the levels in which both medians lie on the
  plate hold at least `min_share` of the isolates (new argument, default 0.5).
  The result carries `share_on_plate`, `levels_on_plate` and `levels`.
* A contrast handed over without its model cannot be checked in this way; the
  printed report and the evidence table now say so (`bound_checked`).
* Bounds passed in are used as before, so results obtained with `bounds` do
  not change.

# micsurv 0.6.17

* New vignette `article_examples`: the three comparisons printed in the article
  on micsurv, from the first line to the printed result. It runs
  `import_mic_table()`, `fit_micsurv()`, `mic_quantile_bound_ci()`,
  `mic_identification_report()`, `mic_cutoff_scan()`,
  `mic_distribution_report()`, `mic_category_check()`,
  `mic_information_ladder()` and `cluster_contrast()`.
* The readings of these comparisons come with the package as three tables of
  counts in `extdata`, without isolate identifiers:
  tetracycline in *Enterococcus faecalis* from pigs (2017 to 2019), and
  erythromycin (2019 and 2020) and cefovecin (2023 and 2024) in
  *Staphylococcus pseudintermedius* from dogs. `article_examples_source.md`
  gives the sources and the rules by which the tables were made.
* New tests check the tables and the numbers that the article prints from them.
  The code of the package, its estimates and its intervals are unchanged.

# micsurv 0.6.16

* The test that compares the reading scores with `residuals.survreg()` now
  passes with every version of survival. For interval-censored readings survival
  up to 3.8-13 returns the derivative of the log-likelihood in the log of the
  scale with the opposite sign, and its development version 3.8-15 returns it
  with the same sign as micsurv. The test accepts either and still requires the
  scores of micsurv to match a numerical derivative. The code of the package,
  its estimates and its intervals are unchanged.

# micsurv 0.6.15

* `mic_identification_report()` tells three cases apart when the readings do not
  fix the ratio of medians from both sides. A lower limit is reported as before
  ("more than 66.7 times"). An upper limit is now reported too ("less than 0.25
  times"); it was left out of the sentence. When the readings set no limit, for
  example when both medians lie beyond the highest concentration, the report says
  so and points to `mic_cutoff_scan()`; it used to announce a limit "above 0".
  Estimates, intervals and the branch are unchanged.

# micsurv 0.6.14

* The sentence of `mic_information_ladder()` states the difference that its
  numbers of isolates belong to. With the scan criterion that is the share of
  isolates above the concentration at which the readings of the two groups
  differ most: "The difference found here, 60.1% against 52.9% of isolates above
  0.25 mg/L, can be shown with 2,156 isolates from the plate readings and with
  62,373 isolates from the categories". Earlier versions gave the fitted ratio
  of MICs there, also where `mic_identification_report()` says that the readings
  do not determine it. The new element `difference` holds the concentration and
  the two shares, and the printed result gives them before the fitted ratio.
  With the rank criterion the sentence keeps the ratio.
* `mic_information_ladder()` gave too few isolates where a small group is spread
  over several strata, for example laboratories, and the size is taken from drawn
  studies. Each drawn study held at least one isolate of either group in every
  stratum, and so more isolates of the small group than the size stated. The
  isolates of each group now fall into the strata in the proportions of the study,
  and a drawn study holds exactly the size stated. Sizes without strata, and sizes
  that rest on the normal approximation, are unchanged.

# micsurv 0.6.13

* The sentence of `mic_identification_report()` names the two groups by the
  predictors that differ between them and names the predictors held equal once,
  after the interval: "The median MIC in 2024 was 1.21 times that in 2023 (95% CI
  0.954 to 1.54), with laboratory held equal." Earlier versions repeated the
  level at which the other predictors were held, for example one laboratory,
  although the ratio of a model without an interaction is the same at every
  level. With an interaction between the groups and a predictor held fixed the
  full labels are kept, because the ratio then belongs to the level given. A
  limit comes from the readings of the two groups alone, so its sentence names
  no predictor as held equal. `cluster_contrast()` returns the short names as
  `reference_short` and `comparison_short`. Estimates and intervals are
  unchanged.
* `mic_information_ladder()` gives the same number of isolates on every machine.
  The planning step took the square root of a covariance from its eigenvectors,
  whose sign depends on the linear algebra library, so the number could differ by
  a few tenths of a percent from one machine to another. It now uses the symmetric
  square root, which is unique. Numbers of isolates from the scan criterion
  change slightly.
* The help pages of `mic_contrast_report()`, `mic_median_sensitivity()` and
  `summary()` have examples; every help page now has one.

# micsurv 0.6.12

* `mic_series_scan()` follows each change through every later period, not the
  next one alone. `later_periods` gives the number of later periods in which the
  concentration of the change is decided and `later_kept` the number that still
  differ from the period before the change in the same direction. A change with
  two or more later periods is `lasting` when all of them do. The status (kept,
  partly, returned, open, last) is that of 0.6.11 and comes from the first later
  period.

# micsurv 0.6.11

* New `mic_series_scan()` for a series of years or other periods. It compares
  each period with the one before by `mic_cutoff_scan()` and says of each change
  whether the next period keeps it: the next period still differs from the period
  before the change, at the same concentration and in the same direction. A
  change is returned when the next period instead differs from the period of the
  change in the opposite direction, and partly kept when both hold. Readings of one year can sit one dilution
  higher or lower than those of its neighbours and come back the year after; a
  comparison of two years cannot tell this from a lasting change. With
  `category`, the recorded categories are compared in the same way.

# micsurv 0.6.10

* `mic_information_ladder()` gives a better number of isolates when they come
  from few clusters. When the study found would hold fewer than 200 clusters, the
  number comes from drawn studies made of whole clusters of the data and judged
  by the wild cluster score test itself. It never falls below the six clusters
  that this test needs at the 5 percent level; with few large clusters, 0.6.9
  could give a number smaller than one cluster.

* `mic_fit_table()` has the argument `panel`, the plate of every row, for data in
  which several plates have the same limits and different concentrations between
  them, for example several laboratories.

# micsurv 0.6.9

* One criterion now decides whether two groups differ, on the plate readings and
  on susceptibility categories: that of `mic_cutoff_scan()`. In
  `mic_category_check()`, `readings_differ` is the scan over every concentration
  of the plate and `categories_differ` the same comparison at the breakpoints of
  the scheme alone. Both were taken from the limits of the ordering index before,
  which misses a change confined to a small resistant fraction. The p-values are
  returned as `p_readings` and `p_categories`, and `n_perm` sets the number of
  permutations. The decisions no longer need the bootstrap. `share_shown` is a
  share of the ordering index and is still withheld when the limits of the index
  hold one half.

* When several isolates come from one cluster (a farm, a laboratory), these
  p-values come from random signs given to whole clusters instead of permuted
  isolates. In a simulation without a difference, with 10 isolates from each of
  10 to 40 farms, 3.5 to 7.1 percent of the studies showed one at the 5 percent
  level; permuting single isolates gave up to 23 percent.

* `mic_information_ladder()` gives the isolates needed and the chance to show the
  difference by the same criterion. `criterion = "rank"` gives the numbers of
  0.6.8, from the rank comparison, which is the score test of the log-logistic
  survival model. The number for an exact MIC is given by that criterion only.
  The upper limit of the isolates needed is absent exactly when the comparison
  shows no difference.
  Where few isolates are expected on one side of a concentration, the number comes
  from drawn studies that are judged by the permutation test itself.

* `mic_information_ladder(criterion = "rank")` gives a number of isolates when the
  categories separate the two groups completely; before, it gave none.

* No other function changes. `mic_cutoff_scan()` gives the results of 0.6.8.

# micsurv 0.6.8

* The degrees of freedom of the bias-reduced sandwich
  (`uncertainty = "cluster_cr2"`) now allow the contrast to vary between
  clusters, for example a change between years that is larger in some
  laboratories than in others. The cluster contributions are then more unequal
  than the working model expects, and the working degrees of freedom are too
  many when a few large laboratories carry most of the weight. The variance of
  the variation between clusters is estimated by moments, from the excess of the
  variance estimate over its expectation under the working model, and enters
  the Satterthwaite approximation as one further term per cluster. With no
  excess the degrees of freedom are those of 0.6.7; they are never higher, and
  where they are lower the interval is wider. The variance estimate itself is
  unchanged.

* Tables with a `df` column gain `df_working`, the degrees of freedom under the
  working model alone (the `df` of 0.6.7).

* No other function changes.

# micsurv 0.6.7

* `fit_micsurv()` with `cluster` no longer stops with "missing value where
  TRUE/FALSE needed" when the model also has a level for each cluster, for
  example `bounds ~ year + laboratory` with `cluster = "laboratory"`. The rows of
  one cluster then span only a few directions of the design, and the
  decomposition used for each cluster's share of the design could return
  missing values for such a block. The share is now taken from a singular value
  decomposition, which needs no rank. The difference between groups within
  laboratories therefore gets the cluster bootstrap, the sandwich and the
  bias-reduced sandwich (`uncertainty = "cluster_cr2"`) like any other
  contrast. A laboratory's own level has no replication across laboratories
  and is reported as `unreplicated`, as before.

* Results of clustered fits that worked in 0.6.6 are unchanged. No other
  function changes.

# micsurv 0.6.6

* `mic_cutoff_scan()` with `strata` now compares each stratum on its own plate.
  A stratum takes part at every concentration that all of its own readings
  decide, and the Mantel-Haenszel statistic at a concentration sums over the
  strata that take part there. Laboratories whose plates share no concentration
  can therefore be analysed together; before, a concentration had to be decided
  by every reading of every stratum. `table` gains `isolates` and `strata`, the
  numbers that take part at each concentration, `breakpoints` gains `isolates`,
  and the sentence names them when not all isolates take part. Results are
  unchanged when all strata share one plate and when no strata are given.

* No other function changes.

# micsurv 0.6.5

* New `mic_cutoff_scan()` compares two groups at every concentration of the
  plate: the share of isolates with an MIC above it. One p-value covers the
  largest difference and allows for having looked at every concentration
  (permutation of the group labels, largest statistic). A breakpoint is one of
  the concentrations, so a difference that two categories show is part of the
  comparison; `breakpoint` reports that concentration alone beside the scan.
  With `strata`, for example the laboratory, labels are permuted within strata
  and the Mantel-Haenszel statistic is used. The scan shows a change in a small
  resistant fraction that the comparison of ranks passes over, and names the
  concentration at which the groups differ most.

* No other function changes.

# micsurv 0.6.4

* New `mic_information_ladder()` sets the result of the survival analysis beside
  the information each way of recording an MIC keeps. For the ratio found
  between two groups it gives, for exact MICs, plate readings and each set of
  categories, the chance that a study of this size shows it and the number of
  isolates needed to show it, with one sentence for a report. Every rung is
  the rank comparison of the two groups as observed, which is the score test of
  the log-logistic survival model and with two categories the sample-size
  formula for two proportions; the fitted model supplies the ratio of MICs.

* `mic_category_check()` returns in `planning` the terms of the rank
  comparison of readings and of categories (`effect_*`, `null_*`, `observed_*`)
  and `design_effect_readings` and `design_effect`, the variance of each index
  over resampled clusters against its variance for independent isolates.

* Every help page has a section "When to use", and `?micsurv` lists the
  functions by task.

* The messages of `mic_review()` that asked to withhold a ratio now say what
  to report in its place.

# micsurv 0.6.3

* `mic_median_sensitivity()` obtains its interval by resampling whole units
  (cluster bootstrap, percentile limits; arguments `uncertainty`, `n_boot`,
  `seed`). A median of dilution readings moves in steps when one unit is left
  out, and the delete-one interval used before could span many orders of
  magnitude; it remains available as `uncertainty = "cluster_jackknife_t"`.
  The table also gives the range of the delete-one estimates
  (`deletion_low`, `deletion_high`).

* `mic_trajectory()` has an argument `standard`. With `"pair"`, the new
  default, each pair of periods is standardised to its own strata, so a pair
  in a series gives the same change as `mic_review()` or
  `mic_distribution_contrast()` on those two periods. `"series"` keeps the
  earlier behaviour: one standard population for the whole series, with
  changes that add up along it. The print method says which was used.

* `mic_identification_report()` states its result in plain words, prints
  "What to report" and "Why", and returns `sentence`: one sentence that can go
  into a report as it stands, with the share of the difference the categories
  show when a category check is supplied. The branch numbers and all computed
  values are unchanged.

* `mic_tail_mixture()` takes `min_support`, the number of readings above the
  highest concentration below which a second component is labelled
  `thin_support` (default 5, as before).

# micsurv 0.6.2

* Documentation of `mic_cluster_vcov()` states what the CR2 adjustment does when
  the observed information of a cluster is not positive definite: directions
  with non-positive eigenvalues are left out, and the reported coverage was
  measured with that convention. No computed value changes.

* One call for the three answers a comparison of MIC readings is written up
  from. `mic_identification_report()` composes `cluster_contrast()`,
  `mic_tail_mixture()`, `mic_fit_table()`, `mic_category_check()` and the
  measurement-compatible bounds into a single report, and names the branch of
  the reporting rule they imply: report the ratio and the quantiles, report the
  ratio alone, or withhold it and give what the readings support without a
  model. The branch follows stated tests rather than the analyst's reading of
  three objects at once.

  The ratio is withheld when the comparison is not identified: when the
  contrast itself is unidentified, when the readings bound the ratio of the
  quantiles from one side only, so that the fitted value extrapolates beyond
  the panels, or when fitting a second component moves the ratio outside the
  interval the one-component fit already reports. That last comparison is
  against the contrast's own interval, not a fixed percentage. The quantiles
  are withheld whenever the tail is not described, which a departing cell of
  the fit table and a fitted or thinly supported second component each say on
  their own.

  No quantity is computed anew: the `evidence` table names, for each one, the
  function that produced it. The parts are passed as objects, so an analysis
  whose parts were fitted at different times under different versions can still
  be reported.

# micsurv 0.6.1

* What an interpretive category scheme shows of a difference in MICs.
  `mic_category_check()` scores the same pairs and strata as `mic_order_index()`
  twice, on the dilution readings and on the categories a breakpoint scheme
  assigns, and splits the difference exactly:
  `index_readings - 1/2 = (index_categories - 1/2) + sum of within-category parts`.
  For a single cut the first term is half the difference in the proportion above
  that cut, so the function says whether a resistant-proportion comparison would
  show what the readings show, and where the rest of the difference sits. It takes
  breakpoints as published, applies each only in strata whose panel tests it,
  reports the ones no panel tests, profiles every tested concentration as a single
  cut, and gives percentile limits from a cluster bootstrap. Under a small
  proportional-odds shift it also reports the rank information the categories keep
  and the number of fully read isolates they are worth.

# micsurv 0.6.0

* Bias-reduced cluster-robust intervals. `mic_cluster_vcov(type = "CR2")` and
  `cluster_contrast(uncertainty = "cluster_cr2")` adjust each cluster's score sum
  for the shrinkage the fitting applies to it, and report Satterthwaite degrees of
  freedom for each contrast. The `G/(G-1)` factor of CR1 is the same for every
  cluster and cannot do this, which is why the t(G-1) interval falls short when
  cluster sizes differ or the comparison group is absent from some clusters.
  The adjustment uses analytic second derivatives of the interval log likelihood,
  so the cluster information blocks sum to the model's own observed information.

* A two-component model for the upper tail: `mic_tail_mixture()` and
  `mic_tail_mixture_test()`. The second component is either degenerate above each
  reading's top well or the same accelerated failure time form shifted on the log
  scale with shared covariate effects. A component with no readings of its own is
  refused with a `micsurv_tail_unidentified` condition instead of being fitted.

# micsurv 0.5.0

* Bound a standardized exceedance contrast with a studentized cluster bootstrap:
  mic_distribution_contrast(inference = "cluster_bootstrap") resamples whole
  clusters, rebuilds the design weights in every draw and takes one max-|t|
  critical value over the lower and upper endpoint of every threshold, or a
  Bonferroni-adjusted t(G-1) quantile where that is larger, which holds the
  nominal level with few clusters. A
  threshold with no resampling spread keeps the distribution-free bound and
  says so in band_source, with the error budget split between the two parts.
* Report a cluster-robust interval for an adjusted MIC ratio with
  cluster_contrast(uncertainty = "cluster_sandwich"), from analytic per-reading
  scores of the interval-censored likelihood, the G/(G-1) factor and t(G-1)
  limits. mic_cluster_vcov() returns the matrix for a target of your own.
* Compare observed and fitted readings cell by cell with mic_fit_table(), also
  attached to mic_contrast_report(). Expected counts use each reading's own
  panel and linear predictor. The Pearson sum stays descriptive.
* Compare the fit with a free-cutpoint proportional-odds model using
  mic_ordinal_contrast(). Both rows are odds ratios for exceeding a well, so a
  difference between them is a baseline-shape effect rather than sampling error.
* Resample the measurement-compatible quantile bounds with
  mic_quantile_bound_ci(), including the ratio of two groups' bounds. The limits
  cover the identification set, which resampling cannot narrow.

# micsurv 0.4.17

* Compare MIC distributions with mic_geometry() on a saved review, preserving
  the original population and simultaneous error allocation.
* Follow changes with mic_trajectory() using a single population across periods.
  Locate a difference by concentration and display its size in category steps.
* Show feasible ranges for unresolved categories, outer limits for sampling
  uncertainty and explicit calibration warnings when panel versions change.

# micsurv 0.4.16

* Request intervals in mic_review() without fitting prediction models on
  repeated splits. The existing extended review still includes these intervals.
* Use summary() to inspect a selected threshold or interval, unchanged
  uncertainty limits, sample sizes, bounds on percentiles and a short statement
  for a report. Use plot(review, view = "decision") for the graphical overview.
* Keep results supported by interval contrasts when an assumption about
  spread changes the fitted median direction. Use the actual common grid
  to identify adjacent wells, including irregular panels.

# micsurv 0.4.15

* Preserve original model terms and raw group values through deferred reviews.
  Fit ordinal predictors on training-only scales and report fold diagnostics.
  Optional smoothed frequencies have a separate set of scores.
* Use a normalized empirical CDF at ties. Use ranks on disjoint Turnbull
  supports and report uncertainty when an iterative fit cannot certify a
  unique percentile cell. An EM-ICM option accelerates overlapping fits.
* Check attainable bootstrap probabilities before recommending a conditional
  ratio. Report Monte Carlo stability in optional independent series and
  evaluate both false alerts and power in design sensitivity analyses.
* Compare common and separate scales on the original records with
  mic_scale_sensitivity(). Use mic_order_index() to summarize within-stratum
  ordering on shared panel categories. The extended review can run both.
* Add optional Pinelis and count bounds, intersections within the same
  simultaneous family, adaptive subdivision for two-table limits, and
  explicit reporting of censoring, weights and cluster sensitivity.
* Add a separate, optional Rao and deviance screen to mic_panel_audit()
  for specific independent two-by-two designs. The two-table joint rule
  and the simultaneous compatibility audit retain their original roles.

# micsurv 0.4.14

* mic_review(extended = TRUE) adds simultaneous interval contrasts, held-out prediction checks and diagnostics for location, scale and shape. The default review keeps its original calculations.
* mic_distribution_contrast() accepts prespecified intervals. mic_shift_bounds(intervals = TRUE) includes all finite shared bands in the threshold-pair family.
* mic_prediction_check() compares three AFT models, two cumulative logit models and cell frequencies on matched folds. Shared clusters stay together.
* mic_panel_audit(decompose = TRUE) checks seven restrictions with the same simultaneous limits and retains the certificates for exclusions.

# micsurv 0.4.13

* mic_review() brings adjusted MIC ratios, measured concentration contrasts, model checks and an interpretation guide together on a reviewed cohort. It retains distribution results when the regression fails.
* mic_panel_comparability() checks which measurements connect groups, tests estimability given recorded measurement factors and evaluates hypothetical log2 offsets. mic_resolution_report() quantifies information lost on a common grid.
* mic_distribution_report() and mic_distribution_contrast() standardize to explicit target weights, handle shared clusters and show exclusions, balance and effective sample sizes. mic_quantile_bounds() and the reports retain open interval limits.
* mic_panel_power() supports unequal allocation and an optional equal-scale control. The joint warning remains the score and deviance rule after a separate paired simulation of a likelihood alternative. Use p.warning for the preselected rule.

# micsurv 0.4.12

* mic_panel_bootstrap() now prints one weighted joint warning for two eligible independent groups. The field p.joint uses the paired bootstrap ranks to assess spread and general fit. The three earlier p-values retain their definitions.
* mic_panel_information() calculates the information about spread retained on each original grid. mic_panel_power() reports a first-order design approximation and can simulate achieved warning rates and Monte Carlo intervals at chosen group sizes.
* The software article evaluates the joint rule on 30,000 simulated studies and tests the effect of masking concentrations in US and Norwegian public data.

# micsurv 0.4.11

* For two independent groups, mic_well_report() gives counts and percentage-point differences at every shared concentration, with simultaneous bounds and Holm-adjusted Fisher tests. The optional direct method inverts a bound on the difference of two binomial proportions.
* mic_panel_bootstrap() simulates and refits grouped log-logistic distributions on the original panels. Check the grouped deviance or the spread of the distribution. A Bonferroni option combines both warnings. Inspect observed and expected cell counts alongside this approximate diagnostic. The existing simultaneous exclusion rule is unchanged.
* The article includes an offline grouped-data example using NORM/NORM-VET reports from Norway.

# micsurv 0.4.10

* New mic_panel_audit() checks whole AFT families against simultaneous well-specific limits and returns verifiable exclusion certificates.
* New mic_shift_bounds() estimates standardized differences at documented wells, accounts for shared clusters and projects the simultaneous bounds onto a conditional common multiplier.
* New mic_common_grid() coarsens intervals without splitting any reading and retains source-row decisions.
* Corrected the European panel reference to Table 1 of Decision 2013/652/EU. Previously distributed archives are unchanged.

# micsurv 0.4.9.1

* Drug-specific procedures for `>=` require a matching source drug, panel and concentration. The contrast report inherits the drug mapping and checks saved import decisions before reuse.
* Printed MIC90 results label each requested confidence interval. Empirical profile cells retain their dilution bounds, counts and status when the AFT fit fails.

# micsurv 0.4.9

* A greater-than-or-equal rule now matches the tested concentration and panel version, with source drug and optional laboratory or method. Character references require explicit panel-wide opt-in. The import retains a row-level rule audit.
* Direct interval formulas align external panel lists with positive-frequency rows. The compact contrast report shows model and exact-profile MIC90 evidence and the spread of the family-specific results.

# micsurv 0.4.8.1

* The README, all six installed guides, the reference-case explanations and earlier release notes are available in English. The multivariable, laboratory export and panel validation guides are indexed under their English names. The statistical implementation is identical to version 0.4.8.

# micsurv 0.4.8

* Clustered contrast reports include a confidence set for the ratio of exact-profile medians, weighting each independent herd or laboratory equally. Open limits and unobserved profiles are retained. The short table records whether the data bound both sides. Model-based intervals keep their original interpretation.

* The replication material includes an independently seeded study of design-specific calibration for sparse host and region profiles, with conditional coverage, availability and interval widths.

# micsurv 0.4.7

* Stable source measurements are reconciled within the selected organism and drug. Conflicting records require review. Distinct technical repeats need a prespecified primary or documented exclusions. Reimporting the FDA workbook leaves the adjusted ratio and both confidence limits unchanged.
* Paired designs can select one primary per isolate and design condition while preserving whole-isolate uncertainty. Reports record isolate counts, repeat decisions, laboratory methods, panel versions and actual dilution grids.
* Supplying prespecified median-regression boundaries produces a side-by-side comparison with AFT. A complete Vizion example and independent whole-strain jackknife reference accompany the paired simulation study. In the 4,000 new studies combining period-specific panels, two late herds for one host, and technical retests, both estimators showed undercoverage.

# micsurv 0.4.6

* Source organism and antibiotic fields now select the cohort before MIC problem review and fitting. For existing preselected files without a source field, supply `single_pair=TRUE`. Mapped fields are checked even when this option is enabled. Mismatching codes cannot be silently included.
* The report includes a 16-column publication table, a complete per-row audit, and counts of records and represented measurements at each stage. The first-use CSV contains 544 measurements, including 272 tetracycline readings. Full diagnostics remain available in `table`.
* Added a reproducible two-drug example from the original wide FDA surveillance export, with independent interval, count and model checks.

* Added optional individual-record median sensitivity analysis with ctqr and whole-cluster jackknife uncertainty. The paired 4,000-study benchmark is distributed with the release. AFT remains the default.

# micsurv 0.4.5

* Added an English walkthrough from a raw plate export to a self-contained adjusted MIC contrast table. Installation instructions verify the archive version.
* `mic_contrast_report()` uses the recorded frequency column, explicit profile order, and named CI methods. Its CSV carries unavailable estimates, pivotal clusters, predictor support and empirical MIC50/MIC90 cells. Family-specific failures remain visible. Missing cluster counts are recorded as NA.
* The descriptive MIC50/MIC90 cell-ratio plot and family sensitivity table help interpret a common-shift AFT ratio. Disjoint or overlapping sample cells alone cannot validate a population median effect.

# micsurv 0.4.4

* Cluster intervals now withhold limits and identify the lab or herd when its deletion makes the requested MIC ratio unbounded. Older saved fits receive the new check at reporting time.
* Contrasts and predictions report numeric covariate support within the matching categorical stratum, including joint interpolation, extrapolation and observed ranges.
* The companion validation evaluates common AFT shifts against separate MIC50 and MIC90 truths in clustered, upper-tail-only changes.

# micsurv 0.4.3

* A one-sided MIC pattern can allow year, host or interaction coefficients to diverge even with observations in every cell. The full design is now checked for a likelihood-improving location direction. The strict fitter stops. The comparison table, CSV and family comparison plot withhold the point and interval and explain why. Analyses previously reporting a large finite ratio may change.
* Profile contrasts include the two frequency-weighted exact profile counts, covariates held fixed and empirical support after omissions. An unobserved profile under an estimable model retains its model-based prediction and a distinct support label.
* Added an attributed European poultry surveillance extract and offline adjusted analysis for two host categories, two countries and two periods. An additional FDA streptomycin example verifies the observed shift in the first tested well from 32 to 2 mg/L.

# micsurv 0.4.2

- The README, package description and package help introduce multivariable comparisons for one organism–drug pair.
- `summary()` prints the model formula, adjusted MIC ratio, twofold dilution shift, interval limits and method.
- A worked analysis of 2,090 NARMS *E. coli* isolates adjusts for year, meat product and state of purchase using recorded dilution bounds.

# micsurv 0.4.1

- Contrast, effect, quantile and family-comparison tables carry cluster counts and interval interpretation through CSV export, including when both limits are finite.
- `cluster_contrast()` help and `extdata/cluster_ci_validation.csv` distinguish interval availability from coverage among returned intervals.

# micsurv 0.4.0

- `cluster_contrast()` compares two profiles, counts their clusters and reports refits omitting each cluster in turn. An approximate cluster jackknife t interval is available.
- `mic_quantile_report()` combines AFT estimates and intervals, panel support, censoring and Turnbull quantile cells. It flags profiles with no comparable observations.
- The tiamulin example uses the two published periods and 99 farms of Joerling et al. It demonstrates farm-level resampling and deletion sensitivity.
- The release preserves the existing cluster default and support for 0.3.1 objects. Simulation scripts compare interval methods on the same trials.

# micsurv 0.3.1

- Analyses from before 0.2.1 may now show `NA` and a reason for an unreplicated effect. Unidentified AFT scale withholds ordinary coefficients and intervals. These changes apply to tables and plots.
- Regression tests reproduce 30 audit estimates against survival and icenReg. Additional tests cover intervals, frequencies and boundary cases.
- Cluster simulations report unavailable intervals, coverage among returned intervals and the fraction of all trials that cover. A two-panel laboratory example documents an ambiguous ≥ before exporting results.
- Maciej Kochanowski maintains the package under the MIT license.

# micsurv 0.3.0

- `import_mic_table()` retains raw readings, checks panel dictionaries and units, and summarises censoring by selected columns.
- Frequency counts are supported in fits and diagnostics. The bootstrap resamples whole clusters with their original counts.
- `compare_micsurv_dist()` fits three families on the same sample. NARMS examples use frequency cells directly.

# micsurv 0.2.1

- The bootstrap checks replication for each coefficient or profile and reports essential clusters, refit counts and reasons for unavailable intervals.
- The unidentified-scale check uses the design matrix, interactions and offsets and tests interval feasibility with lpSolve.
- Summaries, tables and plots label the same interval method. `uncertainty = "both"` displays both methods.

# micsurv 0.2.0 (internal release candidate)

- Quantile tables report the fraction of documented panels spanning an estimate, reference counts and off-range confidence limits.
- The panel simulation compares AFT with linear regression on reported values and a binary model at a common threshold. Code records the data-generating distribution, seed and grids.
- A NARMS example covers 2,090 isolates on three plates during 2010–2014, with year comparisons, a trend test, quantiles and Turnbull fits.

# micsurv 0.1.0 (internal beta)

- The NARMS vignette and R script compare gentamicin MIC in *E. coli* from two US retail meat products in 2014.
- The package includes aggregated FDA observations, selection criteria and a script to reconstruct the counts from a versioned source. The installed vignette runs offline.
- The example fits three AFT distributions and reports MIC ratios, MIC50, MIC90 and confidence intervals alongside Turnbull diagnostics.
