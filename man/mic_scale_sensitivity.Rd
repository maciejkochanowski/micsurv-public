\name{mic_scale_sensitivity}
\alias{mic_scale_sensitivity}
\alias{print.mic_scale_sensitivity}
\alias{plot.mic_scale_sensitivity}
\title{Check how a difference in spread affects adjusted MIC ratios}
\description{
Compare one common error scale with a separate scale in each of two
groups. Keep the same dilution intervals, observations, frequency counts,
covariates, offsets and error family. A change in the fitted median ratio
shows sensitivity to the assumption about spread.
}
\section{When to use}{
The spread of MICs may differ between the groups and you want the ratio that allows for it.
}
\usage{
mic_scale_sensitivity(model, group = NULL, profiles = NULL,
    probs = c(.5, .9), conf.level = .95, profile = TRUE,
    weights = NULL, thresholds = NULL)
\method{print}{mic_scale_sensitivity}(x, ...)
\method{plot}{mic_scale_sensitivity}(x, interval = c("wald", "profile"),
    main = NULL, ...)
}
\arguments{
  \item{model}{A \code{\link{fit_micsurv}} model or a
    \code{\link{mic_contrast_report}}. A report supplies its primary
    family, profiles and confidence level by default.}
  \item{group}{Name of the sole predictor differing between the two
    profiles. Inferred when omitted. This variable must have exactly the
    two requested values in the retained data.}
  \item{profiles}{Two rows of predictor values in reference and comparison
    order. Required for a fitted model.}
  \item{probs}{Distinct conditional and marginal quantile probabilities
    strictly between zero and one.}
  \item{conf.level}{Confidence level for pointwise model-based intervals.}
  \item{profile}{Also invert the one-parameter likelihood ratio test for
    each conditional ratio. Set to \code{FALSE} to skip these optimizations.}
  \item{weights}{Optional nonnegative target masses, one per positive-frequency
    analysis row in model order, including any frequency contribution.
    They are normalized within group and apply only to standardization.
    The default pools the frequencies of adjustment profiles observed in
    both groups.}
  \item{thresholds}{Positive concentrations in mg/L for standardized
    cumulative probabilities. Defaults to observed finite positive interval
    endpoints.}
  \item{x}{A result of \code{mic_scale_sensitivity}.}
  \item{interval}{Display Wald or profile likelihood intervals.}
  \item{main}{Optional plot title.}
  \item{...}{Arguments passed to the table print method or the base plot.}
}
\details{
Write \eqn{\eta} for the linear predictor including its offset, and
\eqn{\sigma} for the error scale on the natural log MIC scale. The
conditional comparison-to-reference ratio for probability \eqn{p} is
\deqn{R_p = \exp\{\eta_B-\eta_A+(\sigma_B-\sigma_A)Q_Z(p)\}.}
For the Weibull parameterization in \code{\link[survival]{survreg}},
\eqn{Q_Z(p)=\log(-\log(1-p))}. Its median is nonzero. The Wald calculation
uses the full covariance of coefficients and log scales. The profile
calculation constrains the log ratio, reoptimizes all other directions
and uses the asymptotic chi-squared cutoff with one degree of freedom.
A numerical failure gives \code{unresolved} and no profile interval. If
the cutoff is not reached within 32 natural-log units of the estimate,
the corresponding endpoint is left open and marked \code{open}.
This numerical search limit alone cannot establish mathematical unboundedness.

The separate fit requires within-group evidence for nonzero spread.
An arm in which fitted locations can meet all closed intervals triggers
\code{scale_boundary}. This is conservative with shared nuisance slopes.
Rank, positive scales, covariance curvature, the likelihood and the
standardized score are checked. A flat or unresolved fit gives a status
and reason instead of a ratio. Relative AIC does not establish adequacy.
A group-specific error scale describes dispersion. It cannot resolve
a change of measurement calibration between panels.

The marginal quantile in each group inverts the weighted mean of its
fitted cumulative distributions. With default weights, a profile of the
other raw predictors is included only if both groups have observations
there. With supplied arm-specific masses, compare the target designs
before interpreting their marginal ratio. These are point estimates.
Conditional intervals are pointwise and model based. For a fit with
two or more clusters, the sensitivity analysis withholds independent-observation
intervals. Use \code{\link{cluster_contrast}} for cluster uncertainty in
the original common-scale model.
}
\value{
A \code{mic_scale_sensitivity} list with \code{status} and \code{reason}.
For a successful fit, \code{common} is the unchanged original model and
\code{separate} is the group-stratified fit in reference and comparison
order. \code{comparison} lists sample sizes, parameter counts, scales,
log likelihoods, AIC and changes relative to the common model.
\code{diagnostics} contains estimates, covariances and numerical checks.
\code{table} gives conditional quantile ratios and their intervals.
Its column \code{fixed_by_plate} is \code{FALSE} when the tested concentrations
do not fix the ratio of the two MIC50, by the rule of
\code{\link{mic_identification_report}}, and missing for a ratio at another
percentage under separate scales, which that rule does not cover. Printing the
result gives the ratios under both assumptions in sentences first.
\code{quantiles} gives conditional predictions in mg/L with panel range
flags. \code{support} counts exact fitted profiles. \code{population}
records shared profiles, omitted mass and row weights.
\code{standardized} gives marginal quantiles and ratios beside conditional
ratios. \code{cdf} gives the comparison minus reference difference in
percentage points at each threshold. Both tables are empty if no profile
is shared and default weights were requested.

The plot returns the plotted table invisibly. Circles indicate the common
scale and triangles indicate separate scales. A hollow symbol flags a
conditional MIC outside the reported range for either profile. Arrows
mark open limits. The text above the plot says when the plates do not fix the ratio.
}
\seealso{\code{\link{mic_distribution_report}}, \code{\link{predict_mic_quantiles}},
\code{\link{tidy_micsurv}}, \code{\link{compare_micsurv_dist}}}
\examples{
d <- data.frame(arm = rep(c("A", "B"), each = 5),
                mic = rep(c("<=1", "2", "4", "8", ">8"), 2),
                n = c(2, 8, 24, 5, 1, 8, 8, 9, 8, 7))
d$b <- mic_to_interval(d$mic, panel = c(1, 2, 4, 8))
m <- fit_micsurv(b ~ arm, d, count = n)
p <- data.frame(arm = c("A", "B"))
s <- mic_scale_sensitivity(m, "arm", p, profile = FALSE, thresholds = c(2, 4))
tidy_micsurv(s)
s$cdf
plot(s)
}
