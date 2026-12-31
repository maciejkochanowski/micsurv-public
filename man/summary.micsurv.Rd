\name{summary.micsurv}
\alias{summary.micsurv}
\alias{print.summary.micsurv}
\title{Summarize MIC ratios and twofold dilution shifts}
\description{Display the fitted formula and a table of effects on the MIC ratio and
twofold dilution scales, with confidence intervals and their source.
The returned object also provides the underlying coefficient-scale estimates.}
\usage{
\method{summary}{micsurv}(object, correlation = FALSE, ..., conf.level = 0.95,
                            uncertainty = "auto")
\method{print}{summary.micsurv}(x, ...)
}
\arguments{
 \item{object}{A fitted micsurv model.}
 \item{correlation}{Include the labelled correlation matrix for the selected method.}
 \item{...}{Additional arguments. The print method passes these to data-frame printing.}
 \item{conf.level}{Confidence level strictly between zero and one.}
 \item{uncertainty}{With \code{"auto"} a fit without cluster IDs gets the
 model-based interval, a fit with cluster IDs and refits
 (\code{n_boot} above zero) the cluster bootstrap, and a fit with cluster IDs
 and no refits the CR2 interval, \code{"cluster_cr2"}. One ID for all rows
 counts as none. Explicit choices are
 \code{"model"}, \code{"cluster_bootstrap"}, \code{"cluster_sandwich"},
 \code{"cluster_cr2"} and \code{"both"} (requires a bootstrap fit).}
 \item{x}{The returned summary.}
}
\value{A list with the conventional coefficient-scale \code{table}, including
 the intercept and log scale where applicable, the \code{effects} data frame
 returned by \code{tidy_micsurv}, \code{coefficients_report} with diagnostic
 columns for all parameters, and the sample size, fitted distribution and scale.
 Bootstrap p-values are missing. When both methods are selected, rows are
 labelled separately. Printing the summary starts with the ratio of MICs in a
 sentence and says when the plate does not fix it; the print method returns its
 input invisibly.}
\details{
The same interval-status columns are returned by the effect and conditional
quantile tables. \code{method} is \code{wald} for model-based coefficients,
\code{delta} for model-based quantiles (both printed as \code{model}),
\code{cluster_bootstrap} for resampled estimates, and \code{cluster_sandwich}
or \code{cluster_cr2} for the cluster-robust covariances of
\code{\link{mic_cluster_vcov}}. \code{status} is \code{ok}, \code{partial_refits}
(percentile limits conditional on successful refits), \code{unreplicated},
\code{too_few_refits}, \code{degenerate_draws}, or \code{scale_unresolved}.
The last four yield missing uncertainty and retain the full-data point estimate.
\code{reason} explains the status. \code{failure_reasons} summarizes failed
refits and their frequencies. \code{n_requested} and \code{n_successful}
describe whole-model resampling; the detailed replicate log is in the fit.
\code{degenerate_refits} records whether successful draws are practically
identical for this target even when independent replication is also missing.
It is missing when fewer than two draws are available. The two cluster-robust
methods also give \code{degenerate_draws} when all clusters have the same
readings, because there is then no variation between clusters to measure.

\code{n_clusters} counts independent IDs supplied by the analyst after row
omission. \code{n_contributing} counts IDs contributing to a location contrast
via its minimum-norm representation in the fitted design. \code{n_essential}
counts IDs whose deletion makes that target's location contrast unestimable, or
puts the common scale on a boundary for a target depending on scale.
\code{max_design_share} is the largest fraction of squared design weights
carried by one cluster. For a pure scale target the reference set is all
clusters and the location share is missing. These are design diagnostics.
Cluster identifiers must correspond to independent sampling units.
Given enough varying refits, a small number of labs can yield an interval with
poor coverage. A successful status does not establish nominal coverage.
The row-level \code{ci_note} accompanies the nominal \code{conf.level} in
effect and quantile tables, including CSV exports. See
\code{\link{cluster_contrast}} for group-specific cluster counts and
coverage examples from the paired simulations.
A range of log-scale draws within square-root machine precision times
the larger of one and their largest absolute magnitude is reported as degenerate.
}
\seealso{\code{\link{tidy_micsurv}}, \code{\link{predict_mic_quantiles}}}
\examples{
a <- c("<=1", "2", "2", "4", "4", "8", ">8")
b <- c("<=2", "4", "4", "8", "8", "16", ">16")
d <- data.frame(mic = c(a, b),
                group = factor(rep(c("A", "B"), each = length(a))))
d$bounds <- mic_to_interval(d$mic, panel = c(1, 2, 4, 8, 16))
fit <- fit_micsurv(bounds ~ group, data = d)
summary(fit)
}
