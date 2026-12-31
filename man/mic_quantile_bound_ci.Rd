\name{mic_quantile_bound_ci}
\alias{mic_quantile_bound_ci}
\alias{print.mic_quantile_bound_ci}
\title{Resampling limits for sample-compatible MIC quantile bounds}
\description{Resample whole clusters or isolates to show how far the
measurement-compatible quantile bounds move with the sample, for one group or
for the ratio of two.}
\section{When to use}{
The MIC50 or MIC90 of a group may lie outside the tested range, and you want limits for it, or for the ratio of two groups, from the MICs alone.
}
\usage{
mic_quantile_bound_ci(bounds, probs = c(.5, .9), count = NULL, cluster = NULL,
                      group = NULL, reference = NULL, comparison = NULL,
                      n_boot = 999L, seed = NULL, conf.level = .95)
\method{print}{mic_quantile_bound_ci}(x, ...)
}
\arguments{
\item{bounds}{A complete \code{\link{mic_to_interval}} result, or a data frame
with numeric \code{left} and \code{right} columns in mg/L.}
\item{probs}{Distinct probabilities strictly between zero and one.}
\item{count}{Optional nonnegative integer frequency per row. Each isolate counted
is a unit of the resampling.}
\item{cluster}{Optional cluster ID per row. By default, and when all rows have
one ID, isolates are resampled, which assumes they are independent.}
\item{group, reference, comparison}{Optional group labels per row and the two
different labels to contrast. With them the result adds a ratio target.}
\item{n_boot, seed}{Number of draws and an optional common random seed.}
\item{conf.level}{Confidence level.}
\item{x}{A bound resampling result.}
\item{...}{Passed to \code{print}.}
}
\details{
\code{\link{mic_quantile_bounds}} reports what the dilution intervals permit
for a quantile of the sample in hand. Those endpoints are statistics and move
with the sample, so a reader who sees only the sample bounds cannot tell
whether another sample of the same design would have given the same ones.

Each draw resamples whole clusters with replacement, or isolates when no
cluster is given (a row with \code{count} 20 stands for 20 isolates), and recomputes both endpoints. The limits are the
\code{alpha/2} quantile of the resampled lower endpoints and the
\code{1-alpha/2} quantile of the resampled upper endpoints. Each limit is one of the
resampled values, so it is a tested concentration. They are
confidence limits for the identification set rather than for a point inside it.
The set itself is what the measurements determine and no amount of resampling
narrows it: a sample lower bound of 2 with a resampling limit of 2 says the
bound held in every draw, not that the ratio is 2.

For two groups the identified ratio of quantiles runs from the comparison lower
bound over the reference upper bound to the comparison upper bound over the
reference lower bound, with zero and infinity as open ends. A reference bound
that reaches the panel floor therefore leaves the upper end of the ratio open,
and the lower limit is the part that carries information.
}
\value{Object of class \code{mic_quantile_bound_ci}. \code{table} holds one row
per target and probability with the sample bounds, the resampling limits and
the number of isolates; its column \code{mic} gives the sample value as a
laboratory writes it. \code{successful}, \code{requested}, \code{n_units} and
\code{failures} describe the draws. \code{reference}, \code{comparison} and
\code{cluster} hold the names used in the printed text. Printed, the result says
what each value is in each group, how many times they differ and whether the
limits agree.}
\examples{
d <- data.frame(arm = rep(c("early", "late"), each = 30),
  lab = rep(paste0("L", 1:10), each = 6),
  mic = c(rep(c("<=1", "2"), c(22, 8)), rep(c("2", "4", ">4"), c(10, 15, 5))))
b <- mic_to_interval(d$mic, panel = c(1, 2, 4))
mic_quantile_bound_ci(b, probs = .5, cluster = d$lab, group = d$arm,
  reference = "early", comparison = "late", n_boot = 199L, seed = 1L)
}
\seealso{\code{\link{mic_quantile_bounds}}, \code{\link{mic_distribution_contrast}}}
