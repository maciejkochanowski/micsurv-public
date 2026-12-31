\name{mic_quantile_report}
\alias{mic_quantile_report}
\title{Report AFT quantiles with matching panel and Turnbull information}
\description{
Combine conditional MIC quantiles with the measurement ranges, censoring
fractions and Turnbull support intervals of observations having the same
fitted profile. Results are reported on the original mg/L scale.
}
\section{When to use}{
You want to know whether an MIC50 or MIC90 calculated by the model lies within the tested concentrations and agrees with the MICs of the group.
}
\usage{
mic_quantile_report(model, newdata = NULL, probs = c(0.5, 0.9),
                    conf.level = 0.95, uncertainty = "auto",
                    tol = 1e-7, max_iter = 10000L,
                    algorithm = c("em", "em_icm"))
}
\arguments{
 \item{model}{A model returned by \code{fit_micsurv()}.}
 \item{newdata}{Data frame of predictor profiles including offset variables.
 With \code{NULL}, use the retained rows in fitting order.}
 \item{probs}{Vector of quantile probabilities strictly between zero and one.}
 \item{conf.level}{Confidence level for the AFT quantile, strictly between
 zero and one.}
 \item{uncertainty}{\code{"auto"} gives the
 model-based interval for a fit without cluster IDs, the cluster bootstrap for a
 fit with cluster IDs and refits, and the CR2 interval for a fit with cluster IDs
 and \code{n_boot = 0}. One ID for all rows counts as none. See
 \code{\link{predict_mic_quantiles}}.}
 \item{tol}{Positive convergence tolerance for the per-observation maximum
 directional score gap in the Turnbull fit.}
 \item{max_iter}{Maximum number of Turnbull iterations per matched profile.}
 \item{algorithm}{For overlapping intervals, use EM (\code{"em"}) or EM
 with an iterative convex minorant step (\code{"em_icm"}).}
}
\details{
Training rows match if their full design matrix row and offset agree with
those of the requested profile. The Turnbull calculation uses retained
observations and their frequency counts. Each distinct matching profile
is fitted once. An unmatched profile keeps its AFT prediction and any
pooled range from \code{predict_mic_quantiles()}; its empirical bounds are
missing. AFT sampling confidence intervals and nonparametric support cells
describe different quantities.

For a matched profile the panel fields distinguish these situations:
\describe{
 \item{\code{aft_within_panel_range}}{Panel limits are documented for every
 matched observation and at least one of those panels spans the AFT point
 estimate, including endpoints. The estimate can still lie inside a large
 dilution step or a right-unbounded Turnbull cell.}
 \item{\code{aft_outside_panel_range}}{All panels are documented and the
 point estimate is outside the combined panel envelope.}
 \item{\code{aft_between_panel_ranges}}{All panels are documented; the point
 estimate is inside their combined envelope but in a gap between panels.}
 \item{\code{partial_panel_information}, \code{no_documented_panel}}{Panel
 limits are known for only some or for none of the matched observations.
 The finite observed endpoints are still available.}
 \item{\code{no_matching_profile}}{No retained design row and offset match
 the requested profile.}
}
The label \dQuote{AFT estimate within panel range} refers only to the fitted
point estimate and the documented measurement range. The Turnbull
interval identifies a cell crossing the requested probability. Disjoint
categories use cumulative frequency ranks. With overlaps the procedure
checks the crossing using numerical CDF bounds and may refine the fit
within the iteration budget. A pooled interpretation depends on
noninformative censoring within the matched profile. See
\code{\link{turnbull_diagnostic}} for assumptions and numerical details.
}
\value{
A data frame containing all columns from \code{predict_mic_quantiles()},
in the same order of methods, profiles and probabilities. For example,
\code{profile} indexes the corresponding input row and \code{prob} identifies
the probability. Printed, it puts the MIC50 and MIC90 from the MICs beside those
calculated by the model, one line per group, and marks each calculated value that
no plate measured or that lies outside the interval that the MICs allow. The whole
table is available with \code{as.data.frame()}. Ranges inherited from that function retain their explicit
\code{range_scope} (matching profile or pooled) and \code{range_basis}.
The additional columns are:
\describe{
 \item{\code{n_matched}, \code{n_profile_clusters}}{Frequency-weighted
 number of matched observations and number of distinct matched cluster IDs.
 The cluster count is missing if the fit has no cluster IDs. For an unmatched
 profile with IDs available it is zero. It describes the matching sample;
 model-wide and target-specific uncertainty counts remain in the prediction
 columns.}
 \item{\code{observed_low}, \code{observed_high}}{Smallest and largest
 finite positive endpoints among matched MIC intervals.}
 \item{\code{documented_panel_low}, \code{documented_panel_high}}{Outer
 limits of known panel ranges for matched observations; missing when no
 matched panel has documented limits. See \code{panel_span_fraction} and
 \code{n_known_panels} for their coverage.}
 \item{\code{frac_left}, \code{frac_right}}{Frequency-weighted
 fractions of matched measurements censored on each side.}
 \item{\code{sample_quantile_lower}, \code{sample_quantile_upper}}{Sharp lower and upper limits for the inverse empirical CDF quantile of compatible latent MIC values in the exact-profile sample, using frequency counts. These are not sampling confidence limits. Zero and infinity denote open limits. They remain available even if Turnbull fitting fails. See \code{\link{mic_quantile_bounds}}.}
 \item{\code{mic_from_data}}{This interval as a laboratory writes it, for example
 \code{<=0.25}, \code{8} or \code{>16}. \code{>2 to 8} means above 2 and at or
 below 8 mg/L. Missing if no isolate has this profile.}
 \item{\code{agrees_with_data}}{\code{TRUE} if the calculated value lies in this
 interval. A value above the plate agrees with \code{>16}, although no plate
 measured it; see \code{tested_range}.}
 \item{\code{turnbull_left}, \code{turnbull_right}}{Support cell
 \eqn{(L,R]} of the selected Turnbull solution for this quantile. Zero
 and infinity indicate an open lower boundary on the positive concentration
 scale and a right-unbounded tail, respectively. Neither bound is reported
 for an unmatched profile, a failed fit or an unresolved crossing.}
 \item{\code{turnbull_first_cell}, \code{turnbull_last_cell},
 \code{turnbull_possible_left}, \code{turnbull_possible_right}}{Indices and
 outer endpoints of the candidate cell range. These are numerical bounds,
 separate from sample quantile bounds and sampling uncertainty.}
 \item{\code{turnbull_mic}}{This cell, or the whole candidate range, as a
 laboratory writes it.}
 \item{\code{turnbull_algorithm}}{Effective algorithm \code{"ranks"},
 \code{"em"} or \code{"em_icm"}.}
 \item{\code{turnbull_status}}{One of \code{finite_interval},
 \code{left_censored}, \code{right_unbounded}, \code{unresolved},
 \code{not_converged} or \code{no_matching_profile}. In the
 \code{unresolved} case the score criterion was met but the crossing
 could not be located in a single cell.}
 \item{\code{turnbull_converged}, \code{turnbull_iterations},
 \code{turnbull_gap}}{Turnbull convergence flag, iterations and final
 maximum directional score gap. Missing when no fit was attempted.}
 \item{\code{panel_status}}{Exportable panel comparison code from Details.}
}
}
\seealso{\code{\link{predict_mic_quantiles}}, \code{\link{turnbull_diagnostic}}}
\examples{
d <- data.frame(mic = c("<=1", "2", "2", "4", "4", "8", ">8"))
m <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4, 8)) ~ 1, d)
r <- mic_quantile_report(m, newdata = d[1, , drop = FALSE])
r
r[, c("prob", "estimate", "panel_status", "turnbull_left", "turnbull_right")]
}
\keyword{models}

\section{Covariate support}{
\code{predictor_support} describes interpolation and extrapolation within the
categorical stratum, using retained numeric predictors in their original units.
\code{predictor_ranges} gives their observed ranges. See
\code{\link{cluster_contrast}} for definitions. The dilution-panel flags describe
the concentration axis separately.
}
