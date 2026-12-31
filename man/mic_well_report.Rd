\name{mic_well_report}
\alias{mic_well_report}
\alias{mic_panel_bootstrap}
\alias{print.mic_panel_bootstrap}
\alias{print.mic_well_report}
\title{Compare proportions above shared dilutions and check a log-logistic shift}
\description{
For two independent groups, report counts above every shared concentration.
Check how well a log-logistic model with a common scale reproduces the
distribution of recorded readings. The panels may differ.
}
\section{When to use}{
\itemize{
\item \code{mic_well_report}: You have published counts for two groups and want the change in the percentage of isolates above each concentration, with p and exact limits.
\item \code{mic_panel_bootstrap}: You have counts per concentration for two groups and want a goodness-of-fit test of the common-spread model.
}
}
\usage{
mic_well_report(report, conf.level = .95, method = c("separate", "direct"))
mic_panel_bootstrap(report, B = 999L, seed = NULL, rule = c("joint", "recommended"),
                    alpha = .05, mc_series = 0L)
\method{print}{mic_well_report}(x, ...)
\method{print}{mic_panel_bootstrap}(x, ...)
}
\arguments{
\item{report}{A \code{\link{mic_contrast_report}} with one unadjusted group
predictor, one documented grid per group and independent readings. Profiles
give the reference and comparison in that order. Frequency rows are allowed.}
\item{conf.level}{Simultaneous confidence level across all shared wells for
one comparison. Allocate error across additional comparisons separately.}
\item{method}{Use separate exact binomial limits or invert a bound on the
binomial difference directly. Choose the method before looking at outcomes.}
\item{B}{Number of parametric refits, an integer of at least 99. Fix this budget before inspecting the result.}
\item{seed}{Optional nonnegative integer. When supplied the previous random
state is restored on exit.}
\item{rule}{The original joint rule or the fixed recommendation for this release. The latter is also used in \code{\link{mic_review}}.}
\item{alpha}{Prespecified level for the joint warning, strictly between zero and one.}
\item{mc_series}{Number of additional full bootstrap series to measure simulation
variability conditional on the observed counts. Zero skips the check. Choose
the number before examining the warning.}
\item{x}{Object returned by the corresponding function.}
\item{...}{Optional printing arguments.}
}
\details{
Each reading must identify one category on its recorded grid, including
the bottom category and overflow. Counts must represent separate independent
units with a common distribution within each group. For clusters, adjustment
or wider intervals use \code{\link{mic_shift_bounds}} instead. Keep the
original model specification. Do not remove covariates to run these checks.

The sign is comparison minus reference in percentage points above a well.
Separate bounds subtract opposing Clopper-Pearson limits with a Bonferroni
allocation over groups and shared wells. For the direct bounds each directed
tail gets (1 - conf.level)/(2 K) for K shared wells. A one-sided exact
upper limit on the reference probability uses one tenth of that tail.
For each nuisance interval below this limit, upper-bound the probability
of a difference at least as large as observed using the lower endpoint
for the reference and the upper endpoint plus the null difference for
the comparison. The bound holds throughout the interval by monotonicity.
Split the interval only if its bound cannot certify rejection and an
endpoint does not already imply non-rejection. After seven subdivisions
along a path, an unresolved interval prevents rejection. This produces the
same conservative test as a uniform grid of 128 intervals. Invert the
tests using 20 bisections. Reverse groups to obtain the upper
limit. Computational cost increases with the group sizes. Both constructions
are conservative. The two-sided Fisher tests use Holm adjustment over the
same wells. They condition on margins and need not agree with these intervals: p says
whether the percentages of isolates above a concentration differ, and the limits
how large the change can be. The limits hold for all concentrations together and
are wide, so they can include no change where p is small.

The bootstrap always checks the log-logistic family. Nominate it before
analysis. Within each group, logit F is linear in log2 concentration with
a common positive slope. The implementation uses grouped multinomial
likelihood with 0.01 added per category for fitting only. It simulates
the original sample sizes and panels, refits in each draw and scores the
unmodified counts by deviance from saturated category frequencies.
More than three group-specific concentrations in total are required.
A failed fit stops the check.

With at least two wells in each group the same refits also check whether
the slopes of the two cumulative logit curves differ. The squared contrast
of slope scores uses information after adjusting for the group intercepts
and common slope. A small value of \code{p.spread} flags a departure in
the direction of unequal log-scale dispersions. Other departures may also
trigger this warning.

For one preselected warning that prioritizes dispersion and also covers
general lack of fit, \code{p.joint} uses the joint bootstrap distribution.
Pool the observed pair with the B refitted pairs. For each statistic the
upper rank counts values at least as large, allowing a tolerance of 1e-9.
The key is the smaller of twice the deviance rank and the spread rank,
corresponding to weights one third and two thirds respectively. Report
the fraction of keys no larger than the observed key. The original
\code{p.combined} is twice the smaller component p-value capped at one.
The print method says in words what the p-value of the selected \code{rule}
means for the ratio of MICs, and falls back to the deviance alone when a group
has a single well. The historical \code{p.value}
always denotes deviance alone. Choose one rule before inspecting data. Looking for the smallest reported
p-value invalidates the stated level. If a group has only one well, only
the deviance check is available. The Monte Carlo p-value is approximate.
A small value prompts inspection of the category counts. A large value
does not establish fit. Keep this diagnostic distinct from the simultaneous
exclusion rule in \code{\link{mic_panel_audit}}.

The smallest possible resampling fraction is 1/(B+1). A larger minimum
than \code{alpha} makes the warning unavailable. Equality is allowed.
A failed primary bootstrap fit stops the calculation, with no replacement
of failed draws. For a failed batch, the \code{panel_refit_error} condition
identifies failures on the same draws by \code{failed_indices}.

Each additional series refits B simulated tables and recalculates both
sets of ranks. With a supplied seed, subsequent seeds are incremented
by one modulo 2147483648. Otherwise distinct seeds are sampled. Exact
two-sided 95 percent binomial limits apply to the proportion of additional
series giving a warning. A failed series is counted as a no for the lower
limit and a yes for the upper limit. The pooled ranks within one series
are dependent. The extra series neither replace the original decision
nor estimate the probability that a scientific conclusion is correct.
}
\value{
\code{mic_well_report} returns groups, method, level, \code{tested} (every concentration
that one of the two plates tests; the printed result names those that only one tests) and \code{wells}, with
counts, denominators, percentages, differences, simultaneous limits and
raw and Holm-adjusted Fisher p-values. \code{mic_panel_bootstrap} returns
groups, observed deviance, exceedances including ties, B, optional seed,
\code{p.value} equal to (1 + exceedances)/(B + 1), fitted probabilities,
simulated deviances, the spread statistic \code{spread}, its simulated
values \code{simulated.spread}, the corresponding \code{p.spread},
the Bonferroni-adjusted \code{p.combined}, the weighted and jointly calibrated
\code{p.joint}, the selected \code{rule} and \code{p.warning}, and a table of observed and expected \code{cells}.
\code{resolution}, \code{reachable}, \code{failed_refits} and \code{alert}
describe the primary run. The alert is missing if the threshold is
unreachable or the joint statistic is unavailable. When requested and
the joint decision is available, \code{mc} gives the number of series,
alarms, failed series, simulation limits, p-values, seeds and errors.
}
\examples{
d <- data.frame(arm = rep(c("a","b"), each = 4),
    mic = rep(c("<=1","2","4",">4"), 2), panel = "P",
    count = c(40,20,20,20,10,20,35,35))
x <- import_mic_table(d, list(P=c(1,2,4)), "mic", "panel",
    default_unit="mg/L", count="count")
r <- mic_contrast_report(x, bounds ~ arm, data.frame(arm=c("a","b")),
    "Example", "Drug", single_pair=TRUE)
mic_well_report(r)
check <- mic_panel_bootstrap(r, seed=151)
check$p.joint
check$cells
}
\references{
Berger and Boos (1994). \doi{10.1080/01621459.1994.10476836}.
Efron and Tibshirani (1993). \doi{10.1007/978-1-4899-4541-9}.
}
