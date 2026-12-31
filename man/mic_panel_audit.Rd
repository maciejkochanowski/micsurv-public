\name{mic_panel_audit}
\alias{mic_panel_audit}
\alias{mic_shift_bounds}
\alias{mic_common_grid}
\alias{print.mic_panel_audit}
\alias{print.mic_shift_bounds}
\title{Check model compatibility and contrast MIC distributions at documented wells}
\description{
Use the eligible cohort and original panel dictionary from a contrast report.
Check whether any coefficients and common scale in a working family can meet
simultaneous probability limits. Obtain concentration contrasts without assuming
that family. Optionally recode both groups to the shared panel.
}
\section{When to use}{
\itemize{
\item \code{mic_panel_audit}: You want to know whether any of the three curves used by the package can describe the percentages of isolates at the tested concentrations.
\item \code{mic_shift_bounds}: You want the change in the percentage of isolates above each concentration, with limits, also when the plates differ.
\item \code{mic_common_grid}: Two groups were tested on different plates and you want both recoded to the concentrations they share.
}
}
\usage{
mic_panel_audit(report, conf.level = .95, decompose = FALSE,
                rao = FALSE, seed = 1L)
mic_shift_bounds(report, conf.level = .95, intervals = FALSE,
    inference = c("hoeffding", "pinelis"))
mic_common_grid(report)
\method{print}{mic_panel_audit}(x, ...)
\method{print}{mic_shift_bounds}(x, ...)
}
\arguments{
\item{report}{A \code{\link{mic_contrast_report}} created with version 0.4.10
or later. Specify group order and the full panel dictionary before inspecting
outcomes. The two inferential routines have different requirements.}
\item{conf.level}{Simultaneous level strictly between zero and one for one
procedure on one cohort. For a joint claim across several procedures allocate
the error budget in advance, for example use \code{1 - .05/2} in each of two calls.}
\item{rao}{Request the additional two-by-two log-logistic diagnostic in
the specific designs described below. Off by default.}
\item{seed}{Nonnegative integer for the additional screen. A supplied
seed restores the caller's random state on exit. Use \code{NULL} for the current stream.}
\item{decompose}{With two groups, check seven restrictions using the same simultaneous rectangle of probabilities.}
\item{inference}{For shift bounds use either the original Hoeffding margin or the Pinelis design bound in \code{\link{mic_distribution_contrast}}. Both use a single family of threshold pairs and requested intervals.}
\item{intervals}{Add all finite (left,right] intervals on the shared grid to the family of threshold pairs.}
\item{x}{Object returned by the corresponding function.}
\item{...}{Arguments passed to printing the result table.}
}
\details{
\code{mic_panel_audit} uses the report's additive design with an intercept and
untransformed predictors. It requires independent observations with a common
conditional distribution in each panel and covariate cell. It rejects reports
with a cluster column. Without a cluster column, independence is a study
assumption. Counts represent distinct isolates. The number of observations in
each cell and the dictionary must be fixed independently of the MIC outcomes.

At each of the K profile-panel concentrations, form two-sided Clopper-Pearson
limits with tail error \eqn{(1-conf.level)/(2K)}. For a latent MIC in (L,U],
the number at or below c lies between the counts with U at most c and L below c.
Use the lower limit for the former and the upper limit for the latter.
For log2 concentration, a positive probability lower limit p gives
\eqn{x\beta+\sigma Q(p)\le\log_2(c)} with standardized error quantile Q.
An upper limit below 1 gives the reverse inequality.
A linear program finds the smallest uniform relaxation of the log2 right sides
over unrestricted location coefficients and a nonnegative common scale.
Allowing zero scale enlarges the model. A positive relaxation above
\eqn{10^{-7}} must also have a numerically verified dual lower bound.
Unresolved programs stop. All three families use the same simultaneous limits.
No exclusion does not validate the fitted coefficients or their confidence
intervals. Sparse profiles often give little power.

With \code{rao=TRUE}, an additional diagnostic is available for two groups
crossed with two strata under an additive common-scale log-logistic model.
Require independent observations, a single documented panel per group and
one exact panel category per reading. Each of the four cells must have 75
observations, or 15 when both grids are complete. On the log2 scale the
reference panel must have wells -2 through 3 in unit steps. The comparison
panel must use the same grid or the shorter grid -1, 1, 3. A common shift of
both grids is allowed. Other designs keep the original audit and report
the reason this additional diagnostic is unavailable.

The diagnostic combines two one-degree-of-freedom Rao statistics for a
group-specific scale and a group-by-stratum location interaction with
the multinomial deviance (total profile-specific wells minus four degrees
of freedom). It compares the minimum of the three upper-tail probabilities
with the same minimum from 999 parametric bootstrap refits. Include the
observed table in the denominator of 1000 and count ties within 1e-14.
The fixed cutoff 0.04 targeted 0.05 in the evaluated designs. It is
independent of \code{conf.level}. The alarm is exploratory and does not
identify a cause, certify general type I error control, adjust for other
diagnostics or change any simultaneous exclusion. Component probabilities
are intermediate statistics. If a fit fails, no decision is returned.

With \code{decompose=TRUE}, \code{diagnostics} contains a summary, cell
checks, dual certificates and advice. M0 uses the original additive location
and common scale. M1 allows group scales. M2 adds all pairwise interactions
to M0. M3 uses separate locations by profile-panel cell. M4 combines M3
with group scales. M5 uses independent locations and scales in each cell.
M6 instead uses additive effects with free ordered cutpoints on the logit,
probit or complementary log-log scale. M6 slack is on its link scale.
All others are in twofold dilutions. These are alternative relaxations,
not a sequence of fitted models. Incompatibility within a cell can also
reflect measurement or sampling issues. No result identifies a unique cause.

\code{mic_shift_bounds} uses two observed groups in profile order. Every
combination of the remaining predictors is a stratum and must occur in both
groups. Use discrete adjustment columns. Stratum weights equal their proportions
of all eligible observations. Within each group and stratum, observations
receive equal weight. For each pair (a,b) from the respective group dictionaries,
the result bounds the standardized CDF difference F0(a) minus F1(b).
At equal thresholds this is the comparison minus reference difference in
proportions above the concentration. For unresolved intervals each CDF has
lower and upper endpoints as above. Subtract the opposite endpoints.

The default bounded-difference margin is
\eqn{\sqrt{\sum_j m_j^2\log(2K/(1-conf.level))/2}}, where K here is the
number of threshold pairs plus any requested intervals. Only the pairs
enter the shift projection. The additional \code{intervals} table reports
direct changes in membership as in \code{\link{mic_distribution_contrast}}. The independent unit mass \eqn{m_j} sums its
absolute weights in all strata and both groups. Frequency cells without
clusters represent independent replicates. With clustering, the same
identifier denotes one unit even across groups. Coverage targets conditional
expectations given fixed designs and counts, allowing arbitrary dependence
within an independent unit. The intervals condition on correct measurement
bounds. They exclude uncertainty from source errors or unrecorded clustering.

Only if the standardized distributions differ by one positive multiplier r,
so F1(b) equals F0(b/r), a strictly positive difference implies r greater
than b/a. A strictly negative difference implies r smaller than b/a.
Intersect these strict constraints for an open outer confidence set.
It can be empty, unbounded or uninformative. The difference bounds still
apply without a shift model. The projected set is not a general interval for
the ratio of medians. A nonempty set does not establish a common shift.

\code{mic_common_grid} uses the exact intersection of all retained panel
dictionaries. It rounds lower endpoints down and upper endpoints up to
shared wells or the outside boundaries 0 and infinity. It stops on an empty
intersection or a completely uninformative interval. It does not impute
unseen measurements. Identical units and consistent numeric dictionary
entries are required. The source report remains unchanged.
}
\value{
\code{mic_panel_audit} returns \code{summary} (family, status and primal and
dual relaxation), \code{wells}, \code{design} (rescaled design matrix),
\code{solution} (one minimizing vector per family, not a fitted model),
\code{certificate} (nonzero dual weights with well identifiers and bound sides),
\code{source_rows} indexed by block, and \code{conf.level}.
When requested, \code{rao} gives \code{status} (available, ineligible or
unresolved). For a successful screen it includes group and stratum names,
cell size, grid type, seed, B, component statistics and tails, inclusive
exceedances, ties, \code{p.value}, \code{cutoff} and \code{alert}.
Otherwise it gives a reason.
\code{mic_shift_bounds} returns all \code{pairs}, the equal-threshold
\code{shared} rows, open \code{lower} and \code{upper} endpoints,
\code{empty}, \code{margin}, \code{group}, \code{levels}, \code{conf.level},
\code{units}, \code{cluster}, \code{adjusted_for}, \code{weights}, \code{strata}
and the two \code{cdf} tables.
Columns lower and upper in the tables are observed bounds and conf.low and
conf.high include sampling uncertainty. Binding rows determine the projection.
\code{mic_common_grid} returns \code{grid}, \code{data} with new bounds and
the design columns, \code{audit} linking old and new endpoints to source
row numbers, and the number of isolates \code{widened}, which lose detail.
\code{group} names the group column and \code{panels} holds the original
concentrations of the plates.

In the results of \code{mic_panel_audit} and \code{mic_shift_bounds},
\code{adjusted_for} names the predictors of the report other than the group.
Printed, \code{mic_panel_audit} says which of the three curves the MICs rule
out and by how many twofold dilutions each of them misses. \code{mic_shift_bounds}
says whether the percentage of isolates above a concentration differs between
the groups and lists the differences in percentage points. The factor by which
all MICs could have changed is printed only if the limits exclude some value of
it. \code{mic_common_grid} gives the concentrations that are left, the number of
isolates that lose detail, a warning if only one concentration is left, and the
isolates of each group at the recoded MICs.
}
\examples{
d <- data.frame(arm = rep(c("early", "late"), each = 4),
  panel = rep(c("old", "new"), each = 4),
  result = c("<=1", "2", "4", ">4", "<=0.5", "1", "2", ">2"),
  n = c(40, 20, 20, 20, 10, 20, 35, 35))
x <- import_mic_table(d, list(old=c(1,2,4), new=c(.5,1,2)),
  "result", "panel", default_unit="mg/L", count="n")
r <- mic_contrast_report(x, bounds ~ arm, data.frame(arm=c("early","late")),
  "Example", "Drug", single_pair=TRUE, uncertainty="model")
mic_panel_audit(r, .975)
mic_shift_bounds(r, .975)
mic_common_grid(r)
}
\references{
Clopper and Pearson (1934). \doi{10.1093/biomet/26.4.404}.
McDiarmid (1989). \doi{10.1017/CBO9781107359949.008}.
}
