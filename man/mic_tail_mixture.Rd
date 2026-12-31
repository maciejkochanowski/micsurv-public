\name{mic_tail_mixture}
\alias{mic_tail_mixture}
\alias{mic_tail_mixture_test}
\alias{print.micsurv_tail_mixture}
\title{Two-component model for the upper tail of an MIC distribution}
\description{Fits an accelerated failure time model together with a second
component for readings the first cannot describe, and tests whether that
component is needed.}
\section{When to use}{
\itemize{
\item \code{mic_tail_mixture}: Some isolates have MICs far above the rest and you want to describe two groups of isolates: the percentage in each, their MIC50 and how far apart they are.
\item \code{mic_tail_mixture_test}: You want a test of whether that second subpopulation is needed.
}
}
\usage{
mic_tail_mixture(formula, data, dist = c("loglogistic", "lognormal", "weibull"),
                 component = c("above_panel", "shift"), eligible = NULL,
                 strata = NULL, count = NULL, start = NULL,
                 control = list(maxit = 2000L), min_support = 5)

mic_tail_mixture_test(object, n_boot = 0L, seed = NULL, panel = NULL, ...)
}
\arguments{
\item{formula}{A two-sided formula whose response is a \code{\link{mic_to_interval}}
result, as in \code{\link{fit_micsurv}}.}
\item{data}{A data frame with one row per reading, or per group of readings when
\code{count} is supplied.}
\item{dist}{The family of the first component.}
\item{component}{The second component. \code{"above_panel"} places all of its
mass above each reading's own top well, for a subpopulation the plate cannot
measure. \code{"shift"} gives it the same accelerated failure time form shifted
by an estimated amount on the log scale, with the covariate effects shared.}
\item{eligible}{Optional logical vector, or the name of a logical column, marking
the readings that may belong to the second component. The default is every
reading. Which readings may belong is a statement about the biology and not
something the data decide: in a genotype comparison the mutant groups are the
comparison, so only the wild-type readings are usually eligible.}
\item{strata}{Optional column giving each reading a scale. The first level
carries the scale and the others a log ratio to it, so a single stratum leaves
one scale.}
\item{count}{Optional frequency count per row.}
\item{start}{Optional starting values in the order of the fitted parameters.
By default the fit starts from the single-component fit and from divisions of
the readings into a lower and a higher group, and the best result is kept.}
\item{control}{Passed to \code{\link[stats]{optim}}.}
\item{min_support}{Number of isolates below which a fitted second component is labelled \code{thin_support}: those above the highest concentration, or with \code{component="shift"} those the fit puts in the smaller group. The default is 5.}
\item{object}{A \code{mic_tail_mixture} fit.}
\item{n_boot}{Number of samples to simulate without a second group for the p
value, 0 (none) or at least 99.}
\item{seed}{Optional nonnegative integer that fixes the simulation.}
\item{panel}{The concentrations of the plate for the simulation, or a list with
those of each row. By default they are taken from the readings, which is
possible when all isolates were read on one plate.}
\item{...}{Unused.}
}
\details{
The fit tables of an MIC analysis often say that the body of the distribution is
described and the top of the plate is not: a handful of readings sit above the
top well where the fitted model expects a fraction of one. One accelerated
failure time component cannot hold both, because the scale that reaches those
readings is too wide for the body, and the ratio of medians is then reported
from a model that misstates the spread of both groups.

This model keeps the body in the first component and gives the excess its own.
Writing \code{P1} for the probability the first component assigns to a reading's
interval, an eligible reading contributes \code{(1-pi) P1 + pi P2} and any other
reading contributes \code{P1}. For \code{component="above_panel"}, \code{P2} is
one when the reading is growth at the highest tested concentration and zero
otherwise. For \code{component="shift"}, \code{P2} is the first component's
probability evaluated at a linear predictor raised by the fitted shift. When
every reading is eligible, the second component is the higher of the two groups;
with an eligible subset it can lie below the first, and the print says so.

The default looks for isolates above the plate only. When it finds none, the
share is at its boundary and \code{reason} points to \code{component="shift"},
which looks for a second group that the plate measures.

The second component needs readings of its own. If no eligible reading lies in
its support, or every eligible reading does, the share is identified only at a
boundary and the fit is refused with a \code{micsurv_tail_unidentified}
condition rather than returned, as \code{\link{fit_micsurv}} refuses a location
the readings leave unbounded. A share that reaches its boundary during fitting is
returned with status \code{boundary_share}, and one carried by fewer than five
readings above the top well with status \code{thin_support} and their count in
\code{reason}. That count is a reporting cue and not a rule: the fit is returned
either way, and a share resting on three readings should be read as such.

\code{mic_tail_mixture_test} compares the fit with the one-component model on the
same readings. For \code{component="above_panel"} only the share is added. It
lies on the boundary of its range under the null, so the reference distribution
is the even mixture of a point mass at zero and the chi-square on one degree of
freedom, and the reported p value halves the chi-square tail. For
\code{component="shift"} the share and the shift are added, and the shift means
nothing when the share is zero. The p value then comes from the chi-square on
two degrees of freedom and is approximate: in simulated samples of one group
it fell below 0.05 in 3 to 8 percent, depending on the family, the plate and
the number of isolates (100 to 1,500). With \code{n_boot} the p value comes from
samples simulated from the one-component model and read on the plates of the
isolates; 99 samples of a few hundred isolates take about ten seconds or more.
With very few readings above the plate (\code{thin_support}) the p value of
\code{component="above_panel"} tends to be too small.
}
\value{
\code{mic_tail_mixture} returns an object of class \code{micsurv_tail_mixture}:
\code{coefficients} of the first component, \code{scale} (one per stratum),
\code{share} of the second component, \code{shift} where it applies, the full
parameter vector \code{par} with its \code{vcov} when the information is
invertible, \code{loglik}, \code{status} and \code{reason}, and the reading
counts \code{n}, \code{n_eligible} and \code{n_in_support}. \code{shift} is on the
natural log scale: \code{exp(shift)} says how many times higher the MICs of the
second group are and \code{shift/log(2)} by how many twofold dilutions. The printed
result gives both, the percentage of isolates in the group and the MIC50 of each group. An
MIC50 outside the tested range is printed as such, not as a number, and
the distance between the groups then rests on the shape assumed for the model.

\code{mic_tail_mixture_test} returns a one-row data frame with the likelihood
ratio \code{statistic}, its \code{df} (missing when the p value was simulated),
the \code{p_value}, both log-likelihoods, a \code{note} on the reference used and
the \code{component} tested. It is printed as one sentence that uses the 5 percent
level; several results bound together, or some columns of one, print as a table.
}
\examples{
grid <- c(0.5, 1, 2, 4)
readings <- rep(c("<=0.5", "1", "2", "4", ">4"), c(40, 60, 30, 10, 5))
d <- data.frame(one = rep(1, length(readings)))
d$bounds <- mic_to_interval(readings, panel = grid)
fit <- mic_tail_mixture(bounds ~ 1, d, component = "above_panel")
fit
mic_tail_mixture_test(fit)
}
\seealso{\code{\link{mic_fit_table}}, \code{\link{fit_micsurv}}}
