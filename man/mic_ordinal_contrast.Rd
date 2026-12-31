\name{mic_ordinal_contrast}
\alias{mic_ordinal_contrast}
\alias{print.mic_ordinal_contrast}
\title{Proportional-odds companion to a fitted MIC contrast}
\description{Compare the group odds ratio implied by the fitted AFT with the
same odds ratio estimated with free cutpoints at the tested wells.}
\section{When to use}{
You want the same comparison as a proportional-odds model, beside the survival model.
}
\usage{
mic_ordinal_contrast(model, group, cluster = NULL, conf.level = .95, panels = NULL)
\method{print}{mic_ordinal_contrast}(x, ...)
}
\arguments{
\item{model}{An object returned by \code{\link{fit_micsurv}} with one common
scale and a fitted intercept.}
\item{group}{Name of one fitted model term with exactly two observed values,
contributing exactly one design column.}
\item{cluster}{Optional cluster ID per analysis row. Default uses the cluster
column recorded at fitting; without one, or with one ID for all rows, the
interval is model based.}
\item{conf.level}{Confidence level.}
\item{panels}{Optional named list of tested concentration grids, as in
\code{\link{mic_fit_table}}. Default reconstructs them from the readings.}
\item{x}{An ordinal comparison.}
\item{...}{Passed to \code{print}.}
}
\details{
A common-scale log-logistic AFT is already a proportional-odds model whose
cutpoints are forced onto the line \code{log(well)/sigma}: for any threshold t
the fitted \code{logit P(MIC > t | x)} equals \code{(x b + offset - log t)/sigma},
so the group odds ratio for exceeding a well is \code{exp(beta_group/sigma)},
the same number at every well. The companion keeps proportional odds and lets
the cutpoints take any increasing values, so the two rows differ only in what
the parametric baseline contributes.

The companion likelihood is interval censored on the union of the documented
wells, which lets panels with different grids enter one fit: a reading of
\code{"<=0.5"} on a panel whose floor is 0.5 is the statement that the MIC is
at or below 0.5 and contributes the cumulative probability of that well, not of
the lowest well of the union. Readings and censoring are otherwise unchanged.

Cutpoints are parameterized by the first cutpoint and positive increments and
fitted by box-constrained quasi-Newton steps on the analytic gradient, checked
by its projected gradient. The information matrix is a central-difference
Jacobian of that gradient. With a cluster column the standard error is the
cluster sandwich of this fit with \code{t(G-1)} limits; the AFT row uses the
delta method on \code{beta_group/sigma}, with the cluster sandwich when one is
available.

A difference between the two rows is a statement about the baseline shape and
not about sampling error: both rows use the same readings. Across latent shapes
that are a pure location shift, including lognormal, extreme-value and
heavy-tailed ones fitted as log-logistic, the two odds ratios agree to within
about one eighth on the log scale, so the AFT ratio is insensitive to the
baseline shape and the companion usually confirms it. A larger gap points to a
group difference that is not a location shift at all, such as a resistant
subpopulation, where neither row is a summary of the whole distribution and
\code{\link{mic_fit_table}} is the part to read. When the calculation places no
isolates at one of the tested concentrations, two of them count as one, the
interval is approximate and the result carries a warning.
}
\value{Object of class \code{mic_ordinal_contrast}. \code{table} has one row for
the AFT-implied odds ratio and one for the ordinal estimate, each with its
confidence limits, standard error, method and degrees of freedom. \code{wells},
\code{cutpoints} and \code{coefficients} return the fitted ordinal scale,
\code{logLik} and \code{projected_gradient} its convergence, and
\code{boundary} whether a parameter sits on its bound. Printing it opens with the
ordinal odds ratio in a sentence, with the other terms of the model (\code{held})
that are held equal, then the one of the fitted model, and a caution
when \code{boundary} is \code{TRUE}.}
\examples{
set.seed(1)
d <- data.frame(arm = rep(c("early", "late"), each = 40),
  lab = rep(paste0("L", 1:8), each = 10))
d$mic <- c(sample(c("<=1", "2", "4", ">4"), 40, TRUE, c(.5, .3, .15, .05)),
           sample(c("<=1", "2", "4", ">4"), 40, TRUE, c(.15, .3, .35, .2)))
fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d, cluster = lab)
mic_ordinal_contrast(fit, "arm")
}
\seealso{\code{\link{mic_fit_table}}, \code{\link{cluster_contrast}}}
