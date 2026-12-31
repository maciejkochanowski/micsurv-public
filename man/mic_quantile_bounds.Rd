\name{mic_quantile_bounds}
\alias{mic_quantile_bounds}
\title{Sharp sample-compatible MIC quantile bounds}
\description{Calculate the range of inverse empirical CDF quantiles over all latent MIC samples consistent with the supplied dilution intervals.}
\section{When to use}{
You want the MIC50 or MIC90 of a group from the MICs alone, without a model.
}
\usage{
mic_quantile_bounds(bounds, probs = c(.5, .9), count = NULL)
}
\arguments{
\item{bounds}{Data frame with numeric left and right columns representing (L,U] in mg/L. A complete \code{mic_to_interval()} result is accepted, including its log2 representation. Zero and Inf denote open limits.}
\item{probs}{Distinct probabilities strictly between zero and one.}
\item{count}{Optional nonnegative integer frequency per row; zero-frequency rows are omitted before checking measurement bounds.}
}
\details{For n observations and probability p, the lower and upper endpoints are the ceiling(n*p)-th order statistics of the left and right limits separately. Both endpoint sequences can be attained arbitrarily closely by compatible completions; finite right endpoints are attainable. This is a sample-level identification interval, not a population confidence interval or a Turnbull NPMLE cell. It requires the laboratory intervals to contain the corresponding latent MIC values.}
\value{Data frame containing prob, lower, upper, lower_open, upper_closed, n and mic. The lower limit is open; an infinite upper limit is open. \code{mic} is the value as a laboratory writes it: \code{<=0.25}, \code{8} or \code{>16}; \code{>2 to 8} means above 2 and at or below 8 mg/L. Printed, the result gives MIC50, MIC90 or the other requested values in this form.}
\examples{
b <- data.frame(left = c(0, 1), right = c(8, 2))
mic_quantile_bounds(b, probs = .9, count = c(9, 1))
}
\seealso{\code{\link{mic_distribution_contrast}}, \code{\link{mic_quantile_report}}}
