\name{mic_series_scan}
\alias{mic_series_scan}
\alias{print.mic_series_scan}
\title{Follow a series of years: which changes are kept}
\description{
Compares each period of a series, for example each year, with the period
before, and says of every change whether the following period keeps it or the
MICs return to where they were.
}
\section{When to use}{
You have MICs from three or more years and want to know which changes from one year to the next are lasting. MICs of one year can sit one dilution higher or lower than those of its neighbours and come back the year after; a comparison of two years shows such a swing as a difference and cannot tell it from a lasting change.
}
\usage{
mic_series_scan(bounds, period, strata = NULL, category = NULL,
                n_perm = 9999L, conf.level = .95, seed = NULL, cluster = NULL,
                margin = NULL)
\method{print}{mic_series_scan}(x, ...)
}
\arguments{
\item{bounds}{MIC bounds in mg/L from \code{\link{mic_to_interval}}, one row per isolate.}
\item{period}{The period of each isolate, at least three periods. For a factor
the levels give the order, otherwise the sorted values.}
\item{strata}{Optional stratum of each isolate, for example the laboratory;
see \code{\link{mic_cutoff_scan}}.}
\item{category}{Optional recorded category of each isolate, for example S, I
and R, compared in the same way as the MICs. A factor with levels from
the most susceptible to the most resistant; the letters S, I and R are put in
that order. Isolates without a category are left out of this part.}
\item{n_perm}{Number of permutations in each comparison, at least 999.}
\item{conf.level}{One minus it is the level of every comparison.}
\item{seed}{Optional seed; the random number state is restored afterwards.}
\item{cluster}{Optional cluster of each isolate, as in
\code{\link{mic_cutoff_scan}}; usually the laboratory, together with
\code{strata}. Used for the MICs and for the categories.}
\item{margin}{Optional whole number of twofold dilutions. Every change is then
also asked whether it is larger than a shift of all MICs by that many
dilutions, as in \code{\link{mic_cutoff_scan}}.}
\item{x}{A \code{mic_series_scan}.}
\item{...}{Passed to \code{print.data.frame}.}
}
\details{
Each period is compared with the one before by \code{\link{mic_cutoff_scan}},
which looks at every concentration of the plate and allows for that choice. A
change is then followed at the concentration where the two periods differ most,
in the first later period whose MICs decide that concentration:
\describe{
\item{kept}{the later period still differs from the period before the change,
in the same direction, and has not moved back from the period of the change;}
\item{partly}{it still differs from the period before and has also moved back
from the period of the change, so it lies between the two;}
\item{returned}{it no longer differs from the period before and has moved back
from the period of the change;}
\item{open}{none of these holds;}
\item{last}{no later period has that concentration decided.}
}
The status comes from the first later period. Every later period is then
compared with the period before the change in the same way: \code{later_periods}
counts them and \code{later_kept} those that still differ in the same
direction. A change with two or more later periods is \code{lasting} when all of
them do, so that one year which happens to agree is not taken for a lasting
change.

The comparisons with a later period are made at one concentration fixed
by the change, so their p-values are those of a single concentration.

With \code{category} the same is done for the recorded categories, the
boundaries between categories taking the place of concentrations, and
\code{table} says for each comparison whether the categories show a change.
}
\value{
A \code{mic_series_scan}: \code{table} with one row per comparison of a period
with the one before (\code{period}, \code{previous}, the numbers of isolates,
\code{cutoff}, the proportions above it \code{above_previous} and
\code{above_period}, \code{p_value} and \code{differ} of the scan,
\code{status} of a change, the later period \code{judged_in} with its proportion
\code{above_later} and the p-values \code{p_kept} and \code{p_returned},
\code{later_periods}, \code{later_kept} and \code{lasting}, with
\code{margin} also \code{beyond} and \code{p_beyond}, and
with \code{category} also \code{categories_differ} and \code{p_categories});
\code{categories}, the same table for the categories; \code{summary}, the
numbers of comparisons and of changes by status, and with \code{margin} of
changes and lasting changes beyond the margin; and \code{sentence}.
}
\examples{
plate <- c(1, 2, 4, 8)
reading <- function(n) rep(c("<=1", "2", "4", "8", ">8"), n)
counts <- list("2019" = c(60, 30, 5, 3, 2), "2020" = c(30, 60, 5, 3, 2),
               "2021" = c(60, 30, 5, 3, 2), "2022" = c(30, 55, 8, 4, 3),
               "2023" = c(28, 57, 8, 4, 3))
bounds <- mic_to_interval(unlist(lapply(counts, reading)), panel = plate)
year <- rep(names(counts), vapply(counts, sum, numeric(1)))
mic_series_scan(bounds, year, n_perm = 999L, seed = 1L)
}
\seealso{\code{\link{mic_cutoff_scan}}, \code{\link{mic_trajectory}}}
