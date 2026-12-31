\name{mic_review}
\alias{mic_review}
\alias{mic_panel_comparability}
\alias{mic_resolution_report}
\alias{summary.mic_review}
\alias{print.summary.mic_review}
\alias{print.mic_review}
\alias{plot.mic_review}
\title{Review an MIC comparison from the measurement design to the report}
\description{
Check the measurement design, summarize changes in proportions above the
reported concentrations and inspect how much information is lost on a common
grid. Keep the two specified conditional profiles separate from the
standardized comparison of the groups.
}
\section{When to use}{
\itemize{
\item \code{mic_review}: You want the whole analysis of one comparison in one call, from the plates to the result.
\item \code{mic_panel_comparability}: The plate changed between two groups, for example between two years, and you want to know whether the groups can still be compared. Ask this straight after \code{\link{import_mic_table}}.
\item \code{mic_resolution_report}: You want to know which concentrations the plates share and what percentage of the isolates of each group has an MIC outside the tested range.
}
}
\usage{
mic_review(imported, formula, profiles, organism, antibiotic, ...,
    weighting = c("isolate", "cluster"), standardize = c("pooled", "equal"),
    support = c("strict", "overlap"), adjustment = c("strata", "overlap"),
    adjustment_formula = NULL, inference = c("hoeffding", "adaptive", "pinelis", "count"),
    dist = c("loglogistic", "lognormal", "weibull"), conf.level = .95,
    offsets = c(-1, 0, 1), omit = NULL, B = 999L, seed = 1L, n_boot = 0L,
    extended = FALSE, cv_folds = 5L, cv_repeats = 10L, extra_intervals = NULL,
    scale_sensitivity = FALSE, smoothing = FALSE, order_index = FALSE,
    cdf_intersection = FALSE, mc_series = 0L, intervals = FALSE)
mic_panel_comparability(report, offsets = c(-1, 0, 1), group = NULL,
    reference = NULL, comparison = NULL)
mic_resolution_report(report, conf.level = .95,
    inference = c("hoeffding", "adaptive", "pinelis", "count"))
\method{summary}{mic_review}(object, ..., threshold = NULL, interval = NULL)
\method{print}{summary.mic_review}(x, ...)
\method{print}{mic_review}(x, ...)
\method{plot}{mic_review}(x, ..., view = NULL)
}
\arguments{
\item{imported}{An audited import from \code{\link{import_mic_table}}. Preserve the original sign, grid, counts and sampling identifiers.}
\item{formula,profiles}{A formula with response bounds and a two-row data frame. Change exactly one predictor. Put the reference first.}
\item{organism,antibiotic}{Source labels for the requested pair.}
\item{...}{Named arguments for \code{\link{mic_distribution_report}}, including \code{single_pair}, \code{count}, \code{cluster}, \code{exclude}, \code{strata}, \code{thresholds}, \code{aft} and \code{uncertainty}. The review always requests population quantiles. For print and plot methods, further arguments. Additional summary arguments are rejected.}
\item{weighting}{Equal weights per isolate or per cluster membership within each arm and stratum. Cluster weighting requires a cluster identifier.}
\item{standardize}{Weight supported strata by pooled mass or give each the same weight.}
\item{support}{Require complete support or explicitly restrict to the common support.}
\item{adjustment,adjustment_formula}{Exact strata by default. Overlap uses a covariate-only logistic model for group membership. The optional one-sided formula prespecifies terms for this model.}
\item{inference}{Prespecify bounded differences, an e-value mixture, Pinelis limits or the count method on eligible designs. See \code{\link{mic_distribution_contrast}} for eligibility and fallback.}
\item{cdf_intersection}{Intersect the direct limits with implications of the simultaneous CDF bands in the same family.}
\item{mc_series}{Number of extra independent bootstrap series specified in advance to assess Monte Carlo stability at fixed B. The first result determines the warning.}
\item{scale_sensitivity}{With \code{extended=TRUE}, request \code{\link{mic_scale_sensitivity}} on the same records, fixed design weights and thresholds.}
\item{smoothing}{With \code{extended=TRUE}, add training-only smoothed frequencies as a separate benchmark in the prediction check.}
\item{order_index}{With \code{extended=TRUE}, request \code{\link{mic_order_index}} on shared categories, with its own simultaneous family.}
\item{dist}{Primary conditional AFT family, specified before checking outcomes.}
\item{conf.level}{Confidence level within each inferential family. For a distribution report or a review the resolution function reuses its limits. Set inference and level in the original call.}
\item{offsets}{Finite distinct hypothetical offsets in twofold dilutions including zero. The later threshold is multiplied by two to the power of the offset.}
\item{omit}{Adjustment or cluster columns whose levels are removed one at a time for descriptive sensitivity. Default uses varying character and factor adjustment variables. Use \code{character()} to skip omissions.}
\item{B}{Bootstrap refits for the single warning. Use zero to skip it or an integer at least 99.}
\item{seed}{Optional common seed for reproducibility. The default is one.}
\item{n_boot}{Whole-cluster draws for optional AFT bootstrap uncertainty.}
\item{report}{A \code{mic_review}, \code{mic_distribution_report} or \code{mic_contrast_report}. A contrast report may retain more than two periods for the measurement graph.
\code{mic_panel_comparability} also takes the result of \code{\link{import_mic_table}}. The plate, laboratory, test method and count columns are then those named in the import.}
\item{group}{With an import, the name of the column that holds the groups, for example \code{"year"}. A report already holds its groups.}
\item{reference,comparison}{With an import, the two values of the \code{group} column to compare, the earlier or reference group first. They can be omitted if the column holds exactly two values, which are then taken in their order. Isolates of other groups stay in the check of the plates. Isolates without a readable MIC are left out and counted.}
\item{intervals}{Include all pairs of distinct common wells and any prespecified extra intervals in the direct comparison family. This alone skips repeated prediction fits and model decomposition.}
\item{extended}{Compute interval contrasts, prediction checks and a decomposition of model compatibility. This implies \code{intervals=TRUE}. The default skips all three.}
\item{cv_folds,cv_repeats}{Number of folds and repetitions for \code{\link{mic_prediction_check}}. The default refits six methods on 50 paired splits.}
\item{extra_intervals}{Optional data frame of prespecified finite positive \code{left} and \code{right} endpoints in mg/L, added to all pairs of common wells.}
\item{object}{An existing \code{mic_review} object.}
\item{threshold}{One concentration in mg/L from the review, for the share strictly above that value.}
\item{interval}{Two prespecified endpoints in mg/L, \code{c(left, right)}, for the share in (left, right]. Use at most one of \code{threshold} and \code{interval}.}
\item{view}{One of \code{"thresholds"}, \code{"intervals"}, \code{"prediction"}, \code{"diagnostics"}, \code{"scales"} or \code{"decision"}. The default shows adjacent intervals if available and thresholds otherwise.}
\item{x}{A review or, for the summary print method, a review summary.}
}
\details{
For a requested, eligible bootstrap, the smallest attainable p-value is
\code{1/(B+1)}. A budget too small to reach \code{1-conf.level}, or a
failed bootstrap, prevents advice to use a conditional ratio. This differs
from deliberately skipping the check with \code{B=0}. Separate series
measure the chance of an alert given the observed table. They never
replace the first result.

The original formula is retained even when a prediction check is deferred.
Use additive untransformed predictors with an intercept for that check.
The ordinary AFT analysis can still include interactions.

The group-panel graph includes every eligible group in the supplied report.
A group contrast is estimable in an additive measurement design when
appending its coefficient contrast to the indicator matrix for group,
plate, recorded method and laboratory leaves the rank unchanged. Incomplete
metadata are reported and omitted from that rank calculation. A large
matrix can return an unresolved status. Connectivity and rank alone cannot
establish calibration, independence or causal effects. For a multiyear graph
pass the original multiyear contrast report. A review retains only the selected
groups. The offsets use the same fixed design weights and interval endpoints.
The smallest reversal is the smallest absolute tested offset changing a
resolved sample direction to its opposite. It is not a measured scale error.

For a distribution report, the threshold and population limits are reused.
For a contrast report the measurement comparison is reconstructed on the
union of retained grids by exact stratification, with isolate weighting.
A contrast requires a single group change and common strata. Offset calculations
can be unavailable even when the graph can be constructed. Coarsening is
descriptive only. With no common boundary every common-grid interval is
uninformative and the original measurements remain available.

The standardized comparison allocates half of its error budget to direct
threshold and requested interval differences and half to both CDFs together.
For \code{intervals=TRUE} or \code{extended=TRUE}, direct contrasts share one budget across all
thresholds and all distinct (left,right] intervals. This can widen threshold
limits. Choose the family before inspecting the data.
Use \code{\link{mic_distribution_contrast}} for details.

The summary and decision plot use stored results only. Selecting a
threshold or interval for display does not reduce multiplicity or change
the fitted profiles. A sample range reflects uncertain category membership.
The simultaneous limits include sampling uncertainty. Changes in measured
shares can be resolved even if an adjusted median ratio cannot be interpreted.
The decision plot shows the first 16 rows in concentration order, first
thresholds and then adjacent intervals on the shared grid (or requested
intervals when there are no adjacent ones). Counts in the conclusion cover
all computed contrasts, including any overlapping intervals.
The point or thick range shows sample values. The thin line shows the
simultaneous limits. The profile ratio applies to the two requested
profiles, while measured contrasts describe the weighted groups.

Prediction assesses recorded categories on the original grids. Model checks
reuse the independent panel limits in \code{\link{mic_panel_audit}}.
A failed or ineligible check has a reason in \code{unavailable}. Omissions, raw
percentages and offsets are descriptive. The AFT intervals, independent
panel check and optional two-table bootstrap are separate procedures.
An unflagged fit does not certify adequacy. No automatic decision is made
about clinical resistance. Use an explicit error allocation across analyses
for combined inferences. Without supplied cluster IDs independence is assumed.
The diagnostic bootstrap is reserved for two independent, unadjusted groups
with a single grid each. AFT failures leave eligible measurement contrasts available.
}
\value{
A review contains \code{result} (raw and standardized differences as
proportions), \code{report} (distribution and fitted models), \code{comparability},
\code{resolution}, \code{omissions} (percentage points), \code{audit},
\code{warning}, \code{unavailable}, \code{advice}, \code{ge_audit},
\code{settings} and \code{population} (the original group values, retained
row identifiers, exclusions, strata and final arm-specific weights). The printed result starts
with the changes that the limits show, in words, and gives percentages of isolates and
percentage points. The limits hold for all concentrations together and are therefore wide;
\code{\link{mic_cutoff_scan}} is the test of whether the groups differ. The ratio of MIC50 is
printed as calculated by the model and carries a note when the plates do not reach both MIC50.
Whether a constant difference between plates, laboratories or methods can be told apart from the groups is
said only of those that the data record. Direct interval reports add \code{intervals} (proportions).
Extended reports also add \code{prediction} and \code{diagnostics}. Requested extensions include
\code{scale_sensitivity}, \code{order_index} and \code{prediction$smoothing}
when available. Reasons for unavailability are reported separately. The graph result includes \code{edges}, \code{measurement_cells},
\code{by_factor}, \code{estimable}, \code{missing} and \code{offsets} in
percentage points. \code{panels} holds the concentrations of the plates and,
for an import, \code{left_out} the isolates without a readable MIC or without a
group. \code{partly_missing} names a laboratory or method column that is empty
for some isolates, which is therefore not checked, and \code{adjusted_for} the
columns within which \code{offsets} compares the groups. Printed, \code{mic_panel_comparability} says in one sentence whether the
difference between the groups can be separated from the change of plate and why,
then lists the isolates of each group on each plate. The resolution result includes group censoring counts, percentages and weighted fractions,
a row audit, empirical quantile bounds, population limits when requested,
and concentration contrasts. Infinite endpoints remain open. Printed, it gives the
concentrations shared by the plates and, for each group, the percentage of
isolates with an MIC outside the tested range, with MIC50 and MIC90 from the MICs
alone, counted in each group (table \code{counted}). \code{sample} holds these
values with the weights of the report, for example adjusted for the columns in
\code{adjusted_for}. They are printed as well if they differ.

A \code{summary.mic_review} contains group sizes and weights, panel
comparability, \code{thresholds} and \code{intervals} in proportions for the
requested rows, \code{sample} quantile ranges, population \code{ratios},
a profile \code{model} summary, \code{statement}, \code{notes} and
\code{unavailable}. With no selection all computed rows are retained.
The \code{adjacent} flag indicates consecutive shared wells, irrespective of
any extra endpoints. A concentration status of \code{supported} means
simultaneous limits exclude zero. Otherwise it is \code{unresolved}.
The fitted ratio status is \code{conditional} when the review permits a
model-dependent interpretation, \code{sensitive} when the two modeled
directions disagree under a change in spread, \code{unavailable} without
a usable estimate and \code{unresolved} for other limitations.
Only the conditional status sets \code{model$reportable} to true.
This never certifies the model or establishes a clinical category.
}
\examples{
d <- data.frame(arm = rep(c("early", "late"), each = 4),
  panel = rep(c("old", "new"), each = 4),
  reading = c("<=1", "2", "4", ">4", "<=0.5", "1", "2", ">2"),
  n = c(40, 20, 20, 20, 10, 20, 35, 35))
x <- import_mic_table(d, list(old=c(1,2,4), new=c(.5,1,2)),
    "reading", "panel", default_unit="mg/L", count="n")
# May the two groups be compared, although the plate changed?
mic_panel_comparability(x, group="arm")
z <- mic_review(x, bounds ~ arm, data.frame(arm=c("early","late")),
    "Example", "Drug", single_pair=TRUE, B=99)
z$comparability$edges
z$resolution
z$advice
fast <- mic_review(x, bounds ~ arm, data.frame(arm=c("early","late")),
    "Example", "Drug", single_pair=TRUE, B=0, intervals=TRUE)
summary(fast, threshold=1)
summary(fast, interval=c(1,2))$statement
plot(fast, view="decision")
}
