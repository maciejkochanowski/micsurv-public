\name{tidy_micsurv}
\alias{tidy_micsurv}
\title{Report MIC fold changes and shifts in twofold dilutions}
\description{
Summarize the location coefficients from a fitted common-shape accelerated
failure time (AFT) model of MIC. Confidence intervals are calculated on the
natural-log coefficient scale and their endpoints transformed to both reporting
scales. When the fit names laboratories or herds, the interval counts these as
units.
}
\section{When to use}{
You want the fitted effects as fold changes and shifts in dilutions for a table.
}
\usage{
tidy_micsurv(model, conf.level = 0.95, uncertainty = "auto")
}
\arguments{
 \item{uncertainty}{With \code{"auto"} a fit without cluster IDs gets the
 model-based interval, a fit with cluster IDs and refits the cluster bootstrap,
 and a fit with cluster IDs and \code{n_boot = 0} the CR2 interval. One ID for
 all rows counts as none. Explicit
 choices are \code{"model"}, \code{"cluster_bootstrap"},
 \code{"cluster_sandwich"}, \code{"cluster_cr2"} and \code{"both"}. See
 \code{\link{summary.micsurv}}.}
  \item{model}{A fitted model returned by \code{\link{fit_micsurv}} or a
  \code{\link{mic_scale_sensitivity}} result. For the latter use automatic
  uncertainty and the confidence level in the result.}
  \item{conf.level}{A single finite numeric confidence level strictly
  between 0 and 1. The default is 0.95.}
}
\details{
For two covariate settings with a difference of one in the indicated
design-matrix column and identical values in all other columns,
\eqn{\exp(\beta)} is the ratio of corresponding conditional MIC quantiles.
Dividing \eqn{\beta} by \eqn{\log(2)} gives the difference in twofold
dilution steps. With treatment coding and an intercept, a simple factor
coefficient compares its level with the reference level. For a numeric
predictor without interactions, the coefficient describes a one-unit
increase holding other predictors fixed.

Interpret the coefficient according to the actual model matrix. With
interactions, main effects apply at the reference levels and zero values of
interacting predictors. Other contrast codings define other comparisons.
For example, with \code{~ 0 + group}, the columns can encode separate group
locations. Their exponentiated values then represent group-specific AFT
location parameters. A pairwise quantile ratio requires a difference between
the corresponding log-location coefficients and its covariance for inference.
}
\value{
For a scale sensitivity result, its conditional ratio table indexed by
scale model and probability, including the requested interval types.
For an ordinary common-scale model the following fields are returned.

A data frame with one row per location coefficient after omitting the
intercept. An intercept-only model returns the same columns with zero rows.
Ancillary log-scale parameters do not contribute rows.
\describe{
  \item{\code{term}}{The design-matrix coefficient name.}
  \item{\code{estimate}, \code{std.error}}{The natural-log coefficient and
  its standard error from the fitted model's covariance matrix.}
  \item{\code{fold_change}}{The exponential of \code{estimate}.}
  \item{\code{log2_shift}}{The coefficient divided by the natural logarithm
  of two.}
  \item{\code{conf.low}, \code{conf.high}}{Lower and upper confidence limits
  on the fold-change scale.}
  \item{\code{log2.low}, \code{log2.high}}{The same limits in twofold
  dilution steps.}
  \item{\code{p.value}}{The two-sided normal Wald p-value for a coefficient
  of zero. It is missing when the estimate is missing or its standard
  error is zero, missing, or nonfinite.}
  \item{\code{compares}, \code{variable}}{What the row stands for, and the column of
  the data it belongs to: \code{"two groups"}; \code{"one unit"} more of a number;
  \code{"location"}, the MIC of one group in mg/L (its MIC50, or the 63.2 percent
  point for the Weibull distribution), in a formula without an intercept, where
  \code{fold_change} is no ratio; or \code{"part"} of an interaction or of another
  coding.}
  \item{\code{reference_label}, \code{comparison_label}}{The two groups that the
  coefficient compares, such as \code{year 2017} and \code{year 2018}. Missing
  for a trend along a number, an interaction or a coding other than one level
  against the reference.}
  \item{\code{fixed_by_plate}, \code{plate_note}}{Whether the tested
  concentrations fix the ratio of the two groups without the model, by the rule
  of \code{\link{mic_identification_report}}: \code{FALSE} when the MIC50 of a
  group lies below or above the plate, or does so within too many levels of the
  factors held equal. The ratio then rests on the assumed shape and
  \code{plate_note} says so. Missing when the coefficient compares no two
  groups; the print then says that the plates were not checked, and
  \code{\link{cluster_contrast}} does so for two groups.}
}
The table is a data frame of class \code{micsurv_effects}. Printing it gives the
first ratios in sentences, then a short table, with the MICs of groups apart from
the ratios; a selection of its columns prints as an ordinary data frame.

With a cluster bootstrap, the standard error is the sample standard
deviation of successful bootstrap coefficients. Confidence limits are
percentiles of those coefficients transformed to each reporting scale.
The p-value column is missing because a null bootstrap test was not fitted.
Fewer than two successful draws produce missing uncertainty estimates.
Very small confidence levels can give endpoints indistinguishable from the
point estimate in floating-point arithmetic. Exponentiation can produce
zero or infinity when an estimate or endpoint exceeds the representable
range on the fold-change scale.
}
\examples{
d <- data.frame(
    mic = c(1, 2, 2, 4, 8, 2, 4, 4, 8, 16),
    group = factor(rep(c("A", "B"), each = 5))
)
fit <- fit_micsurv(mic_to_interval(mic, dilution_factor = 2) ~ group,
                   data = d, dist = "lognormal")
tidy_micsurv(fit, conf.level = 0.95)
}
\note{The status, reason, and cluster/replicate counts are defined in
\code{\link{summary.micsurv}}. The SE and confidence limits are missing for a
contrast without independent cluster replication or with degenerate draws.}
\seealso{\code{\link{fit_micsurv}}}
\keyword{models}
