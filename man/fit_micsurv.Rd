\name{fit_micsurv}
\alias{fit_micsurv}
\alias{nobs.micsurv}
\alias{logLik.micsurv}
\title{Fit a multivariable regression to laboratory MIC intervals}
\description{
Fit a parametric accelerated failure time (AFT) regression to minimum
inhibitory concentration (MIC) intervals to compare years, hosts or other
groups conditional on the remaining predictors. All three supported distributions
model a shift on the natural-log concentration scale with a shared scale
parameter.
}
\section{When to use}{
You want to know how much higher the MICs are in one group than in another, with other factors held equal.
}
\usage{
fit_micsurv(formula, data, dist = c("loglogistic", "lognormal", "weibull"),
            na.action = stats::na.fail, cluster = NULL, n_boot = 0L,
            seed = NULL, count = NULL)
}
\arguments{
  \item{formula}{A two-sided formula. The response is either a call to
  \code{mic_to_interval()} or a column containing its complete data-frame
  result. On the right-hand side, specify the factors and covariates to adjust
  for, for example \code{bounds ~ year + host + region}.}
  \item{data}{A data frame with one row per measurement or frequency cell. To add precomputed
  bounds while preserving their scale metadata, use
  \code{data$bounds <- mic_to_interval(data$mic, panel = panel)}.}
  \item{dist}{Distribution of MIC. Options are log-logistic (default),
  log-normal and Weibull.}
  \item{na.action}{How to handle missing responses and predictors. The default
  \code{stats::na.fail} reports missing values. Use \code{stats::na.omit}
  to omit incomplete observations. Rows marked invalid by the parser cause
  an error even with \code{stats::na.omit}.}
  \item{cluster}{Name of a herd or laboratory ID column, a bare column, or a
  vector with one ID per input row. IDs must be present for all analysis rows.
  Select one independent sampling unit per analysis. When all rows have one ID,
  for example one laboratory, isolates are the units, the results equal those
  without the column and the printed results say so.}
  \item{n_boot}{Zero (default) or an integer of at least two. Each replicate
  samples as many whole clusters as were observed, with replacement.
  With cluster IDs and zero replicates, the reports of this fit use the CR2
  interval, which counts the clusters (laboratories, herds) as units and needs
  no refits; see \code{\link{cluster_contrast}}. An interval that counts every
  isolate as independent is given only on request
  (\code{uncertainty = "model"}).}
  \item{count}{Optional frequency column (bare name or quoted name) or numeric vector with one finite nonnegative integer per input row. Zero counts are excluded before fitting. At least one retained count must be positive. Cells must share their predictors, MIC interval and relevant panel and cluster information.}
  \item{seed}{Optional nonnegative integer for reproducible resampling. With a
  seed the caller's random-number state is restored on exit.}
}
\details{
Integer frequencies weight the log likelihood, the model covariance, the population predictions and the diagnostics. BIC uses the sum of retained frequencies. With counts, cluster resampling requires the original cluster membership of every cell. Each sampled copy carries all cell frequencies in that cluster. A model fitted without IDs records cluster_status as no_cluster_id. For transformations learned from data (e.g. standardisation), supply a common precomputed basis when comparing differently aggregated tables.

The likelihood uses the probability of each observed interval, including
left- and right-censored readings. Parser output in either raw mg/L or
log2 units is accepted. \code{survival::survreg} fits the model on the
natural-log MIC scale.

For two profiles with linear predictor difference \eqn{d}, the ratio of
their corresponding conditional MIC quantiles is \eqn{\exp(d)} and
their shift in twofold dilutions is \eqn{d / \log(2)}. With treatment
contrasts and no interactions, a factor coefficient compares the given
level to its reference while other predictors are held fixed. Model-based
inference assumes independent observations. With positive \code{n_boot}, resampling
uses the complete-case analysis rows and retains every row of each chosen cluster.
The full-data design coding, including offsets, is fixed across refits.
The number of repeats controls Monte Carlo precision. A small number of
independent clusters limits the reliability of bootstrap intervals.
}
\note{With a positive common scale, a design direction preserving all finite intervals while moving each one-sided prediction towards its open tail, with at least one strict improvement, rules out a finite joint location maximum. This test includes interactions and continuous predictors. Fixed offsets do not change these directions. The fit raises \code{micsurv_location_unbounded} or \code{micsurv_location_unresolved} on an inconclusive numerical certificate. Use \code{\link{compare_micsurv_dist}} to retain a status row when a model cannot be fitted.

Before returning ordinary coefficients the fit checks whether all
offset-adjusted log MIC intervals can simultaneously contain the fitted design
locations. An interior linear-programming witness identifies a boundary at
zero scale. For touching bounds the check also evaluates likelihood along a
decreasing-scale path. Confirmed nonidentification raises condition
\code{micsurv_scale_boundary}; numerically inconclusive boundary checks can
raise \code{micsurv_scale_unresolved}. For bootstrap fits, \code{group_counts}
in \code{bootstrap} tabulates categorical/binary predictor levels against
cluster IDs on the retained rows. See \code{\link{summary.micsurv}} for
target-specific replication diagnostics and unavailable intervals.}
\value{
A fitted object inheriting from \code{"micsurv"} and \code{"survreg"}.
Printing it gives the number of isolates, the ratios of MICs with their
intervals, for at most ten coefficients, and a warning where the plate does not
fix a ratio. \code{plate_check} holds that check, one row per coefficient.
\code{coef()} extracts regression coefficients, which are natural logarithms
of these ratios, or of an MIC in mg/L for the intercept and for the groups of a
formula without one, \code{vcov()} returns the
model covariance matrix, and \code{logLik()} extracts the fitted log
likelihood. Use \code{tidy_micsurv()} to report effects and their confidence
intervals on MIC ratio and twofold dilution scales. When requested,
\code{bootstrap} contains the seed, requested and successful counts, number
and sizes of clusters, IDs for analysis rows, coefficient and log-scale draws,
and a table of failed replicate numbers and reasons. Failed fits remain
missing in the draws matrix. \code{vcov()} retains the model-based
covariance. \code{tidy_micsurv()} and \code{predict_mic_quantiles()} use the
bootstrap distribution when present.
}
\seealso{\code{\link{mic_scale_sensitivity}} to compare the original model with separate group scales,
\code{\link{micsurv-package}} for a worked multivariable example,
\code{\link{mic_to_interval}}, \code{\link{tidy_micsurv}},
\code{\link[survival]{survreg}}}
\examples{
a <- c("<=1", "2", "2", "4", "4", "8", ">8")
b <- c("<=2", "4", "4", "8", "8", "16", ">16")
d <- data.frame(mic = c(a, b),
                group = factor(rep(c("A", "B"), each = length(a))))
panel <- c(1, 2, 4, 8, 16)
d$bounds <- mic_to_interval(d$mic, panel = panel)
fit <- fit_micsurv(bounds ~ group, data = d, dist = "lognormal")
tidy_micsurv(fit)[, c("term", "fold_change", "log2_shift")]

fit_micsurv(mic_to_interval(mic, panel = panel) ~ group, data = d,
            dist = "weibull")
}
\keyword{models}
