\name{mic_category_check}
\alias{mic_category_check}
\alias{print.mic_category_check}
\title{What an interpretive category scheme shows of a difference in MICs}
\description{
Would a comparison of susceptible and resistant proportions show the
difference the dilution readings show, and where does that difference sit:
on the breakpoint, or inside a category?
}
\section{When to use}{
You want to know how much of a difference the susceptible, intermediate and resistant categories show, and what a breakpoint would do to a comparison.
}
\usage{
mic_category_check(report, breakpoints, labels = NULL, cluster = NULL,
                   n_boot = 2000L, conf.level = .95, seed = NULL,
                   n_perm = 9999L)
\method{print}{mic_category_check}(x, ...)
}
\arguments{
\item{report}{A \code{\link{mic_review}}, \code{\link{mic_distribution_report}}
or \code{\link{mic_contrast_report}} with two groups, exact adjustment strata
and documented panels, as for \code{\link{mic_order_index}}. Frequency counts
are allowed. Profiles differ in the comparison variable only.}
\item{breakpoints}{One scheme as increasing concentrations, or a named list of
schemes. Each concentration is the upper limit of a category, so the CLSI
scheme S \eqn{\le} 2, I 4, R \eqn{\ge} 8 is \code{c(2, 4)} and a single
epidemiological cutoff of 2 mg/L is \code{2}. A scheme may hold the breakpoints
of one standard, of an earlier edition, or the single cut behind a reported
resistant proportion.}
\item{labels}{Optional category names, one list per scheme with one more name
than the scheme has breakpoints. Names such as \code{c("S", "I", "R")} are
built from the concentrations when this is omitted.}
\item{cluster}{Resampling unit for the limits: a column name of the analysis
data or a vector matching its rows. Defaults to the report's own cluster
column. Isolates from one farm, laboratory or sampling month belong to one
cluster. Without clusters, or when all isolates come from one, isolates are
drawn.}
\item{n_boot}{Random draws of the clusters or isolates, or 0 for point estimates alone.}
\item{conf.level}{Confidence level of the percentile limits.}
\item{seed}{Optional integer seed. The caller's random state is restored.}
\item{n_perm}{Permutations behind \code{readings_differ} and
\code{categories_differ}, at least 999.}
\item{x}{Result of \code{mic_category_check}.}
\item{...}{Options for printing the tables.}
}
\details{
Pairs are formed within strata and strata are weighted by their share of
readings, exactly as in \code{\link{mic_order_index}}, whose index on the
readings this function reproduces. Writing \eqn{\theta} for that index, the
same pairs scored on the categories give \eqn{\theta_{cat}}, and the two
differ by what happens inside the categories:
\deqn{\theta - 1/2 = (\theta_{cat} - 1/2) + \sum_j w_j,}
with one term \eqn{w_j} per category. For a single cut, \eqn{\theta_{cat}-1/2}
is half the difference in the proportion above that cut, so the first term is
the familiar resistant-proportion comparison and the terms \eqn{w_j} are what
it cannot carry. The split is an identity, not an approximation, and it holds
in every stratum before weighting. A part \eqn{w_j} is signed: a rise inside
one category and a fall inside another cancel, and that cancellation is itself
a finding.

A breakpoint is applied only in strata whose documented panel tests it; one
that no panel tests is reported in \code{untested}, never imputed. Where a
stratum tests some of a scheme's breakpoints, the categories it cannot
separate are merged and their parts are reported on the lowest category of the
full scheme. A stratum holding one group is dropped and counted.

\code{readings_differ} and \code{categories_differ} rest on one criterion, that
of \code{\link{mic_cutoff_scan}}: the largest difference in the share of isolates
above a concentration, allowing for every concentration tried. The readings are
compared at all concentrations of the plate and the categories at their
breakpoints only, within the adjustment strata, so what the categories show is
part of what the readings are searched for. \code{p_readings} and
\code{p_categories} are the p-values, from permuted group labels. When clusters
hold several isolates, the cluster is the unit, with the test described in
\code{\link{mic_cutoff_scan}}. The p-value can differ a little from that of
\code{\link{mic_cutoff_scan}} and \code{\link{mic_compare}}: the permutations are drawn
anew, and a laboratory counts here at a concentration when its plate shows it, there
when every recorded MIC tells whether it lies above. In simulations without a difference in which the change differed between
laboratories (standard deviation 0.35 or 0.70 on the natural log scale, the same
spread of laboratory effects in both groups, 6 to 38 laboratories), the test
with isolates as units showed one in 44 to 93 percent of the studies and the
test with laboratories as units in 2.3 to 6.9 percent. With 3 to 20 comparison
isolates beside 600 reference isolates in every laboratory the figures were 2.4
to 20.1 and 3.5 to 7.5 percent, and with 10 to 40 farms of ten isolates the test
with farms as units showed one in 1.9 to 5.7 percent. A change of the MIC that
is zero on average over laboratories but varies between them in one group only
is a difference of the shares above the outer concentrations, and the test
reports it.

\code{share_shown} is \eqn{(\theta_{cat}-1/2)/(\theta-1/2)}, the share of the
difference a category comparison would show. With \code{n_boot} above 0 it is
missing when the limits for \eqn{\theta} include 1/2, because a ratio to a
difference that may be zero carries no information. With \code{n_boot = 0} there
are no such limits and it is always returned. It can lie below 0 or above 1 when
the MICs rise in one part of the plate and fall in another; it is then no share
of a difference. The printed result gives it only when \code{readings_differ} is
true, it lies between 0 and 100 percent, the categories do not show a
difference in the other direction and the index of the MICs points the same way as
the largest difference.

\code{planning} answers a different question and rests on an assumption the
other quantities do not need. Under a small proportional-odds shift, the rank
information a tabulation keeps is \eqn{1-\sum_j p_j^3} (Whitehead 1993), so
\code{information_kept} is that quantity for the categories divided by the
same for the readings, summed over strata. \code{isolates_equivalent} turns it
into a number of fully read isolates and \code{multiplier} into the factor by
which a category-based study would have to grow. \code{readings_vs_exact}
compares the panel itself with an exact measurement. The columns
\code{effect_*}, \code{null_*} and \code{observed_*} hold, for the readings
and for the categories, the terms of the stratified rank comparison of the two
groups: the ordering index minus a half, its variance when the groups do not
differ and its variance at the distributions as observed, all for independent
isolates. \code{design_effect_readings} and \code{design_effect} are the
variance of the index of the readings and of the categories over the resampled
clusters divided by the last of these (1 without resampling).
\code{\link{mic_information_ladder}} turns them, or the terms of the scan in
\code{scan}, into the number of isolates a comparison of the categories needs.

The concentration in \code{best} maximises \code{share_shown} in these data
and is therefore chosen after seeing them; it suggests where a reported
proportion would carry the comparison, and is not a proposed breakpoint.
}
\value{
A list of class \code{mic_category_check} with \code{table} (one row per
scheme: the two indices with percentile limits, \code{readings_differ} and
\code{categories_differ} with their p-values, \code{share_shown} and its limits, \code{untested}
breakpoints, retained and dropped strata), \code{within} (one row per category),
\code{profile} (every tested concentration used as the only cut),
\code{planning}, \code{scan} (the terms of the scan at each concentration, for
\code{\link{mic_information_ladder}}), \code{best}, the group labels, the resampling settings,
and \code{clusters_contributing}, the number of clusters that add to the comparison
(\code{NA} without clusters of several isolates). \code{cluster_column} and
\code{strata_columns} are the names of the columns used; \code{tested} lists every
concentration that some plate tests. The printed result names the concentrations that
are not compared because not every plate (with strata: not every plate of one stratum)
tests them, and says so when the percentages of all isolates together run against the comparison
within the strata. The printed result says in words
whether the MICs differ and whether the categories show that difference, do not
show it or show one in the other direction, with both p-values and the percentages of isolates above the
breakpoints. It also says when the number of clusters
is too small for a p-value below the level.
}
\examples{
d <- data.frame(arm=rep(c("a","b"),each=4),
    mic=rep(c("<=1","2","4",">4"),2), panel="P", site=rep(letters[1:4],2),
    count=c(40,20,20,20,10,20,35,35))
x <- import_mic_table(d,list(P=c(1,2,4)),"mic","panel",
    default_unit="mg/L",count="count")
r <- mic_distribution_report(x,bounds~arm,data.frame(arm=c("a","b")),
    "Example","Drug",single_pair=TRUE,aft=FALSE)
mic_category_check(r, list("R >= 4"=2), cluster=d$site, n_boot=0L)
}
\references{Whitehead J. (1993). \doi{10.1002/sim.4780122404}.}
\seealso{\code{\link{mic_cutoff_scan}}, \code{\link{mic_order_index}}, \code{\link{mic_panel_power}}}
