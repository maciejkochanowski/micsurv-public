\name{predict_mic_quantiles}
\alias{predict_mic_quantiles}
\title{Predict conditional MIC quantiles with confidence intervals}
\description{Estimate MIC50, MIC90 or other conditional quantiles on the mg/L scale.}
\section{When to use}{
You want an MIC50 or MIC90 for a group, with an interval.
}
\usage{
predict_mic_quantiles(model, newdata = NULL, probs = c(0.5, 0.9),
                      conf.level = 0.95, uncertainty = "auto")
}
\arguments{
 \item{uncertainty}{\code{"auto"} gives the
 model-based interval for a fit without cluster IDs, the cluster bootstrap for a
 fit with cluster IDs and refits, and the CR2 interval for a fit with cluster IDs
 and \code{n_boot = 0}. One ID for all rows counts as none. Explicit choices are \code{"model"},
 \code{"cluster_bootstrap"}, \code{"cluster_sandwich"}, \code{"cluster_cr2"} and
 \code{"both"}. See \code{\link{summary.micsurv}}.}
 \item{model}{A fitted \code{micsurv} model or a
 \code{\link{mic_scale_sensitivity}} result. For the latter use automatic
 uncertainty. Omitted probabilities and confidence level are taken from the result.}
 \item{newdata}{Data frame of predictor profiles including any offset variables.
 With \code{NULL}, use the retained analysis rows in order.}
 \item{probs}{Quantile probabilities strictly between zero and one.}
 \item{conf.level}{Confidence level strictly between zero and one.}
}
\details{
The point estimate is a quantile of latent MIC for this profile in the
fitted AFT distribution. On the natural log scale it equals the linear
predictor, including its offset, plus the fitted scale times the standard
error-distribution quantile. The delta method propagates the full
covariance of location coefficients and log-scale, including their
cross-covariances. Limits are exponentiated to mg/L. These intervals quantify sampling uncertainty in the population
quantile at each profile. With a cluster bootstrap the limits are type-7 percentiles of
successful replicate log quantiles, exponentiated. Fewer than two
successful fits yield missing limits. See \code{model$bootstrap$failures}.
}
\value{
For a scale sensitivity result, one row per model, profile and probability
with estimates in mg/L, delta intervals, range and support flags.
For an ordinary common-scale model the following fields are returned.

One row per profile and probability, in input order. \code{profile} indexes
the input rows. \code{prob}, \code{estimate}, \code{conf.low}, \code{conf.high}
and \code{method} describe the result. \code{range_low} and \code{range_high}
are the outer limits in mg/L for observed rows with identical design values
and offset. An unobserved profile uses the pooled limits, flagged by
\code{range_scope}. \code{range_basis} is \code{panel}, \code{observed}
(finite interval endpoints), or \code{mixed}. \code{extrapolated} indicates
a point estimate outside these limits. An estimate inside this envelope
can still depend strongly on the model, particularly with censoring.
\code{ci_outside_range} flags confidence limits extending outside this envelope.
\code{n_reference} counts reference rows, and \code{n_known_panels} counts those
with documented panel limits. \code{panel_span_fraction} is the fraction of
documented rows whose panel spans the point estimate (both limits included),
or missing when no panel is known. Each observation counts once. This
fraction describes measurement range, not a probability or a fit statistic.

\code{status} describes the calculation only: it can be \code{"ok"} for an MIC90
that no plate measured. \code{tested_range} gives the place of the value:
\code{within} the tested concentrations, \code{above} the highest, \code{below}
the lowest, or \code{between_plates}. If the concentrations of the plate are not
known for all isolates (\code{range_basis} is not \code{"panel"}), the place
refers to the concentrations found among the MICs, and the print says so. Report
a value above or below the tested range as \code{>} or \code{<=} the end of the
range, if the MICs of the group agree with this: \code{report_as} holds this
limit, for example \code{">32"}. It is missing where the value lies within the
range, where the MICs of the group give another value (see
\code{\link{mic_quantile_report}}) and for a group without isolates. \code{profile_label} names
the group. Printed, the result begins with the number of values that no plate
measured and shows one line per group. \code{as.data.frame()} gives all rows
and columns.
}
\note{\code{std.error_log} measures uncertainty in the natural log of
the conditional MIC quantile. See \code{\link{summary.micsurv}} for
interval-status columns. Missing uncertainty leaves the point estimate visible.}
\seealso{\code{\link{fit_micsurv}}, \code{\link{turnbull_diagnostic}}}
\examples{
d <- data.frame(mic = c("<=1", "2", "2", "4", "4", "8", ">8"))
m <- fit_micsurv(mic_to_interval(mic, panel = c(1,2,4,8)) ~ 1, d)
predict_mic_quantiles(m, newdata = d[1, , drop = FALSE])
}

\section{Covariate support}{
\code{predictor_support} describes interpolation and extrapolation within the
categorical stratum, using retained numeric predictors in their original units.
\code{predictor_ranges} gives their observed ranges. See
\code{\link{cluster_contrast}} for definitions. The dilution-panel flags describe
the concentration axis separately.
}
