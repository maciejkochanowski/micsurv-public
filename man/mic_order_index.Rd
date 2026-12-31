\name{mic_order_index}
\alias{mic_order_index}
\alias{print.mic_order_index}
\title{Compare ordered MIC categories within common strata}
\description{
How frequently does a comparison-group reading fall in a higher, equal or
lower dilution category than an independent reference-group reading?
Retain uncertainty about the ordering of their underlying MICs.
}
\section{When to use}{
You want one number for a comparison that needs no model: how often an isolate of one group has the higher MIC. One number for the whole plate can miss a change in one part of the plate, and higher and lower MICs can cancel out; \code{\link{mic_cutoff_scan}} tests every concentration.
}
\usage{
mic_order_index(report, conf.level = .95, inference = c("hoeffding", "pinelis"))
\method{print}{mic_order_index}(x, ...)
}
\arguments{
\item{report}{A \code{\link{mic_review}}, \code{\link{mic_distribution_report}}
or \code{\link{mic_contrast_report}} with two groups, independent readings,
exact adjustment strata and documented panels. Frequency counts are allowed.
Profiles differ in the comparison variable only.}
\item{conf.level}{Joint confidence level for the two targets in this
comparison. For four comparisons with a total error budget of 0.05, use
\code{1-.05/4} for each. Allocate error separately for other procedures.}
\item{inference}{Prespecified bounded-difference method. The Pinelis
option uses the certified margin when available, with Hoeffding as fallback.}
\item{x}{Result of \code{mic_order_index}.}
\item{...}{Options for printing the tables.}
}
\details{
Compare independent readings in the same stratum on the intersection of
their panels' documented grids across that stratum. Each interval must fit
one category at this resolution. Both groups must be represented.
Distribution reports retain their analyzed cohort and exact stratum
weights. Contrast reports use all other predictors as strata and pooled
sample proportions as weights. Cluster designs and propensity adjustment
are outside this procedure.

The ordered-category index is the probability that the comparison reading
falls in a higher category plus half the probability of a tie. Reversing
the two groups changes the index to its complement. For the probability
of a strictly higher latent MIC, a pair is certain if the reference upper
endpoint is at most the comparison lower endpoint. The original intervals
are open on the left. A pair is possible unless the reverse order is certain.

For fixed stratum weights \eqn{w_h}, changing one independent reading
in group \eqn{g} and stratum \eqn{h} changes each statistic by at most
\eqn{w_h/n_{gh}}. The Hoeffding margin is
\eqn{\sqrt{-V\log(\eta)/2}}, with
\eqn{V=\sum_h w_h^2(1/n_{Ah}+1/n_{Bh})} and
\eqn{\eta=(1-\mathrm{conf.level})/4}.
The four tails protect the category index and the two outer limits of the
latent comparison jointly. The number of pairs is not an independent sample
size. Results depend on the measurement panels and the chosen target weights.
}
\value{
A list with \code{table}, \code{strata}, \code{grids} in corresponding
stratum order, group labels and inference settings. \code{win}, \code{tie}
and \code{loss} are proportions of pairs on the common categories.
\code{index} has bounds \code{low} and \code{high}.
\code{latent_lower} and \code{latent_upper} are logical limits in the
sample for strictly higher latent MIC. \code{CI_L} and \code{CI_U} add
sampling uncertainty to those limits.

The printed result gives the percentages of pairs and the index with its
limits, where 50 percent stands for two groups without a difference. It names the
concentrations that are left out because not every plate tests them; \code{tested}
lists every concentration that some plate tests. The limits for the
underlying MICs (\code{latent_lower} to \code{CI_U}) are in \code{table} only.
}
\examples{
d <- data.frame(arm=rep(c("a","b"),each=4),
    mic=rep(c("<=1","2","4",">4"),2), panel="P",
    count=c(40,20,20,20,10,20,35,35))
x <- import_mic_table(d,list(P=c(1,2,4)),"mic","panel",
    default_unit="mg/L",count="count")
r <- mic_distribution_report(x,bounds~arm,data.frame(arm=c("a","b")),
    "Example","Drug",single_pair=TRUE,aft=FALSE)
mic_order_index(r)
}
\references{Pinelis I. (2006). \doi{10.1214/EJP.v11-371}.}
\seealso{\code{\link{mic_shift_bounds}}}
