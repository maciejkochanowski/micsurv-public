\name{turnbull_diagnostic}
\alias{turnbull_diagnostic}
\title{Compare fitted MIC survival probabilities with a Turnbull NPMLE}
\description{Estimate a nonparametric distribution over interval-censored MIC
support cells and compare it with the AFT curve at the observed finite endpoints.}
\section{When to use}{
You want MIC50 and MIC90 of each group from the MICs alone, without a model, and want to see where the fitted curve departs from the MICs.
}
\usage{
turnbull_diagnostic(model, by = NULL, tol = 1e-7, max_iter = 10000L,
                    algorithm = c("em", "em_icm"))
}
\arguments{
 \item{model}{An object returned by \code{fit_micsurv}.}
 \item{by}{Default pools the analysis. Otherwise a fitted predictor column
 name, \code{"cluster"} for a cluster bootstrap fit, or a vector of group
 labels aligned with the analysis or original input rows.}
 \item{tol}{Positive convergence tolerance for the per-observation score gap.}
 \item{max_iter}{Maximum number of iterations per group, including refinement.}
 \item{algorithm}{For overlapping categories, use EM (\code{"em"}) or
 EM with an iterative convex minorant step (\code{"em_icm"}).}
}
\details{
Each group uses its observed frequency counts. For disjoint categories,
the empirical CDF at each cell is its cumulative count divided by the
group total. The first cell reaching the probability is selected directly,
including equality at a jump. This rule depends on the intervals themselves,
irrespective of panel identifiers.

For overlapping categories, the Turnbull self-consistency EM algorithm
allocates mass to maximal intersections of the intervals, including a
right-unbounded support cell where appropriate. The optional EM--ICM
algorithm follows each EM update with a weighted isotonic projection in
cumulative coordinates. It backtracks and retains the EM update if no
interior step increases the log likelihood. Convergence requires a maximum
directional score gap no greater than \code{tol}. An iteration-limit warning
accompanies unconverged estimates.

For normalized frequencies \eqn{f}, incidence matrix \eqn{A}, cell
masses \eqn{m} and observation probabilities \eqn{q = Am}, the score gap
is \eqn{g = \max_j [A^T(f/q)]_j - 1}. First-order optimality bounds
each optimal observation probability by
\eqn{|q_i^* - q_i| \le \sqrt{g q_i / f_i}}. The implementation widens
these bounds for floating-point error. Each observation spans consecutive
support cells, so its probability is a difference of two cumulative
masses. Shortest paths solve the linear programs for upper and lower CDF
bounds under these inequalities, monotonicity and unit total mass. Each
path sums valid inequalities and its cost is rounded outwards.

A single cell is reported only when the upper CDF bound before it is below
the requested probability and the lower bound through it reaches that
probability. If necessary the algorithm refines the gap to at most
\eqn{10^{-13}} within \code{max_iter}. A crossing may remain unresolved
despite convergence. Numerical bounds on a fitted distribution describe
neither sampling uncertainty nor the location within a support cell.

The diagnostic assumes noninformative censoring within each group. Panel
selection related to underlying MIC can invalidate a pooled interpretation.
Stratification by panel period can help assess changes in the observation
process.

For each group, AFT survival probabilities are averaged over the same
observations used in that group's empirical estimate. Differences are
descriptive and have no goodness-of-fit p-value. The locations of the
masses within the intervals are unidentified. The returned masses
represent one maximizing solution when the NPMLE is nonunique.
}
\value{
A list of five data frames and the name of the fitted \code{distribution}. Printed,
it gives MIC50 and MIC90 of each group from the MICs alone as a laboratory writes
them (\code{<=0.25}, \code{8}, \code{>16}) and the concentration at which the
model departs most from the MICs. \code{curve} reports the concentration,
\code{turnbull_survival}, \code{aft_survival} and their difference
(AFT minus Turnbull). \code{summary} reports sample size, left- and
right-censoring fractions, a flag for more than 70 percent censored on
either side, maximum absolute difference, nonparametric log likelihood,
iterations, optimality gap, convergence, effective \code{algorithm}
(\code{"ranks"}, \code{"em"} or \code{"em_icm"}) and accepted
\code{icm_steps}. \code{support} gives lower and upper support limits,
fitted mass and numerical cumulative bounds \code{cdf_lower} and
\code{cdf_upper}.

For each of 0.5 and 0.9, \code{quantiles} gives \code{left} and
\code{right} for the crossing cell. The \code{status} is
\code{left_censored}, \code{finite_interval} or \code{right_unbounded}.
An open tail retains infinity. Both limits are missing for
\code{unresolved} or \code{not_converged}. The indices
\code{first_cell}, \code{last_cell} and outer endpoints
\code{possible_left}, \code{possible_right} bound the range of candidate
cells. These are conservative numerical bounds. \code{mic} is the value as a
laboratory writes it; \code{>2 to 8} means above 2 and at or below 8 mg/L.
The estimate joins plates with different concentrations as if the isolates
tested on each plate had the same distribution of MICs. The table \code{counted}
holds the values from counting the isolates, without this assumption; the print
gives them if they differ. For the sharp range of
compatible sample quantiles see \code{\link{mic_quantile_bounds}}.
For model-based confidence intervals see \code{\link{predict_mic_quantiles}}.
}
\references{Turnbull BW (1976). The empirical distribution function with
arbitrarily grouped, censored and truncated data. Journal of the Royal
Statistical Society B, 38, 290--295.}
\seealso{\code{\link{plot_micsurv}}, \code{\link{predict_mic_quantiles}}}
\examples{
d <- data.frame(mic = c("<=1", "2", "2", "4", "4", "8", ">8"))
m <- fit_micsurv(mic_to_interval(mic, panel = c(1,2,4,8)) ~ 1, d)
turnbull_diagnostic(m)
}
