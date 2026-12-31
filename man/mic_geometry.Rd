\name{mic_geometry}
\alias{mic_geometry}
\alias{mic_trajectory}
\alias{summary.mic_geometry}
\alias{print.mic_geometry}
\alias{print.summary.mic_geometry}
\alias{plot.mic_geometry}
\title{Locate changes in MIC distributions and measure their size}
\description{
Compare recorded MIC categories on a fixed grid. Show changes in shares
above each concentration, their simultaneous limits and the range of
ordinal Wasserstein distances compatible with the original readings.
}
\section{When to use}{
\itemize{
\item \code{mic_geometry}: You want to see at which concentrations two distributions differ and by how much in total.
\item \code{mic_trajectory}: You follow a series of years and want the change between each pair of them.
}
}
\usage{
mic_geometry(review, grid = "shared")
mic_trajectory(imported, time, periods, organism, antibiotic, strata = NULL,
    grid = "shared", pairs = c("adjacent", "all"), cluster = NULL,
    count = imported$count_column, weighting = c("isolate", "cluster"),
    standardize = c("pooled", "equal"), support = c("strict", "overlap"),
    conf.level = .95, organism_col = NULL, antibiotic_col = NULL,
    single_pair = FALSE, exclude = NULL, standard = c("pair", "series"))
\method{summary}{mic_geometry}(object, ..., threshold = NULL)
\method{print}{mic_geometry}(x, ...)
\method{print}{summary.mic_geometry}(x, ...)
\method{plot}{mic_geometry}(x, ..., view = NULL, threshold = NULL, grid = NULL,
    pair = NULL, main = NULL)
}
\arguments{
\item{review}{A saved \code{\link{mic_review}} with its original cohort, weights and protected thresholds.}
\item{imported}{An audited \code{\link{import_mic_table}} result.}
\item{time,periods}{Column name and two or more distinct comparison values in reference order.
Numeric source values are matched before formatting. Each period must have one panel version.
For a cross-sectional comparison supply the group column and the intended group order.}
\item{organism,antibiotic}{One organism and one drug, using the original codes.}
\item{strata}{Optional character vector of exact adjustment columns.}
\item{grid}{Choose \code{"shared"} (only the concentrations that every plate tests),
\code{"union"} (every tested concentration), \code{"both"} (the two, once if they are identical)
or supply strictly increasing finite positive concentrations in mg/L chosen
independently of outcomes. With several plates few concentrations can be shared, and
a change at one of the others does not appear; the printed result says how many
concentrations are left out. With no common threshold, explicitly request the
union or a custom grid. For plotting, an existing grid name.}
\item{pairs}{Successive comparisons by default. Use \code{"all"} for all earlier to later comparisons.}
\item{cluster}{Column naming independent sampling units. A repeated ID across periods or strata always represents one unit. By default, and when all rows have one ID, individual readings are independent.}
\item{count}{Frequency column recorded at import. A frequency with a cluster ID represents readings from that one cluster.}
\item{weighting}{Equal weights per isolate or per cluster in each period and stratum. Cluster weights require IDs and are shared among the cluster's isolates.}
\item{standardize}{Use pooled shares of isolates or cluster memberships across all selected periods, or equal stratum weights.}
\item{standard}{Standard population for each comparison. With \code{"pair"} (default) the two periods of a pair are standardised to the strata of those two periods, so that the result for a pair equals a review of the same two periods on their own (\code{\link{mic_review}}, \code{\link{mic_distribution_contrast}}). With \code{"series"} every period is standardised to the strata of the whole series, so that the changes between successive periods add up to the change between the first and the last. With two periods the two choices coincide.}
\item{support}{Require every stratum in every period, or explicitly restrict all comparisons to common strata with \code{"overlap"}.}
\item{conf.level}{Simultaneous coverage for the requested trajectory.}
\item{organism_col,antibiotic_col,single_pair,exclude}{Source mappings, explicit assertion of a preselected organism and drug if fields are absent, and exclusion reasons named by original row number. See \code{\link{mic_distribution_report}}.}
\item{object,x}{A geometry or trajectory object, or a summary for the corresponding print method.}
\item{threshold}{One stored concentration in mg/L for the summary, trajectory or threshold display. Filtering the display leaves weights and limits unchanged.}
\item{view}{Select \code{"trajectory"} for period profiles, \code{"thresholds"} for signed differences or \code{"resolution"} for distance ranges. The default is a trajectory for a series and thresholds for a review.}
\item{pair}{Optional one-based comparison index within the displayed grid. The thresholds view initially shows the first comparison.}
\item{main}{Optional plot title.}
\item{...}{Plot or print arguments. Additional summary arguments are rejected.}
}
\details{
Let \eqn{c_j} be the ordered thresholds. The end categories include both
open tails. For an original reading \eqn{(L,U]} the possible ranks run
from the number of thresholds at most L through the number strictly below U.
No midpoint or finite value for an open tail is required. Compare
standardized distributions after pooling strata. For each cut, report
\eqn{\Delta_j = P_B(MIC > c_j) - P_A(MIC > c_j)}. When categories are
resolved the ordinal distance is \eqn{W_1 = \sum_j |\Delta_j|} and the
largest gap is \eqn{D = \max_j |\Delta_j|}. A step costs one even on
irregular grids. Compare magnitudes only on the same grid. These are
distributional comparisons, without tracking individual isolates.
Neither the direction of a median shift nor clinical resistance follows
from the distance alone.

The compatibility range allows each observed frequency mass to split
among its possible ranks. A linear program minimizes the absolute gaps.
For at most 16 ambiguous-grid thresholds the upper endpoint maximizes
over signed sums of these gaps. Larger ambiguous grids retain an outer
upper limit. Failed optimization also yields a labelled outer endpoint.
Integer allocations of individual readings need not attain the extrema.
Extreme allocations can differ across pairs. They need not describe
one simultaneous path.

For saved reviews the original confidence allocation is retained. A cut
outside the protected family has no inferential limits and prevents a
population distance interval on that grid. New trajectories use Hoeffding
limits conditional on the fixed design. They share the error equally across
distinct grids, comparisons and thresholds within each grid. The sum of
the weights within each independent unit across both periods determines
its range. With simultaneous contrast limits \eqn{[l_j,u_j]} the population
limits for W1 are \eqn{\sum_j \max(0,l_j,-u_j)} and
\eqn{\sum_j \max(|l_j|,|u_j|)}. They can be conservative. A positive lower
limit requires at least one signed difference excluding zero. An unresolved
change does not establish equivalence.

The limits hold for all concentrations and all pairs of periods together and are
therefore wide. A change can be real although its limits include no change.
\code{\link{mic_cutoff_scan}} is the test of whether two groups differ, and
\code{\link{mic_series_scan}} the one for successive periods. A panel switch confounded with time
requires calibration data for a biological interpretation.
}
\value{
A \code{mic_geometry} object (also \code{mic_trajectory} for a new series).
\code{design} gives periods, versions, numbers of readings and independent
units and losses from restricted support. \code{thresholds} contains shares
and differences as fractions, simultaneous limits, directions and each
absolute gap divided by a positive identified distance. \code{distances}
contains \code{W1}, \code{D}, sample limits \code{lower} and \code{upper},
the two outer projections, endpoint status and population limits
\code{ci_lower} and \code{ci_upper}. \code{diagnostics} records the design,
weights, row audit, numerical checks and error allocations. \code{witnesses}
lists feasible allocations for verified extrema in distance row order.
\code{diagnostics$tested} lists every tested concentration.
\code{summary} returns the selected comparisons and report wording.
Print and plot methods return their input invisibly. The printed result starts
with the changes that the limits show, in words, and gives percentages of
isolates. It names the concentrations that \code{grid = "shared"} leaves out, and
says when a difference between the plates can be part of the change.
Tables stop after 16 rows, but every row with a shown change is printed and
the number of rows left out is stated. \code{mean_steps} is \code{W1}: the
number of steps between the compared concentrations by which the isolates
would have to move, on average, to turn one distribution into the other.
}
\references{Vallender SS (1974). Calculation of the Wasserstein distance between probability distributions on the line. \doi{10.1137/1118101}.}
\examples{
d <- data.frame(year=rep(2011:2013,each=3), plate="A",
    reading=rep(c("<=0.5","1",">1"),3), n=c(40,55,5,10,75,15,28,64,8))
a <- import_mic_table(d,list(A=c(.5,1)),"reading","plate",
                       default_unit="mg/L",count="n")
s <- mic_trajectory(a,"year",2011:2013,"Example organism","Example drug",
                    pairs="all",single_pair=TRUE)
summary(s,threshold=.5)
plot(s,threshold=.5)
}
