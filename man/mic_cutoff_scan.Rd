\name{mic_cutoff_scan}
\alias{mic_cutoff_scan}
\alias{print.mic_cutoff_scan}
\title{Compare two groups at every concentration of the plate}
\description{
For each concentration of the plate, compares the percentage of isolates with an MIC
above it in two groups, and gives one p-value for the largest of these
differences that allows for having looked at every concentration. A clinical
breakpoint or an epidemiological cut-off is one of the concentrations, so a
difference that susceptible and resistant categories show is part of what this
comparison looks at.
}
\section{When to use}{
You want to know whether two groups of isolates differ anywhere on the plate, including a change in a small resistant fraction that a comparison of medians or of ranks passes over, and at which concentration they differ most.
}
\usage{
mic_cutoff_scan(bounds, group, breakpoint = NULL, strata = NULL,
                n_perm = 9999L, conf.level = .95, seed = NULL, cluster = NULL,
                margin = NULL)
\method{print}{mic_cutoff_scan}(x, ...)
}
\arguments{
\item{bounds}{MIC bounds in mg/L from \code{\link{mic_to_interval}}, one row per isolate.}
\item{group}{The group of each isolate; exactly two groups. For a factor the
first level is the reference, otherwise the first value in sorted order.}
\item{breakpoint}{Optional concentrations at which the two categories are also
compared alone, for example a clinical breakpoint. When all isolates lie on
one side of it, their proportion is given and there is nothing to test.}
\item{strata}{Optional stratum of each isolate, for example the laboratory.
Group labels are then permuted within strata and the comparison is made
within strata, each on the concentrations its own plate decides.}
\item{n_perm}{Number of permutations of the group labels, at least 999.}
\item{conf.level}{One minus it is the level at which \code{differ} is set.}
\item{seed}{Optional seed; the random number state is restored afterwards.}
\item{cluster}{Optional cluster of each isolate, for example the laboratory or
the farm. When a cluster holds several isolates, the cluster and not the
isolate is the unit: the difference is judged against its variation between
clusters. When all isolates come from one cluster, the isolate is the unit and
the result holds for that cluster alone; the \code{sentence} says so.}
\item{margin}{Optional whole number of twofold dilutions. With
\code{margin = 1} the scan also says whether the difference is larger than a
shift of every MIC by one dilution.}
\item{x}{A \code{mic_cutoff_scan}.}
\item{...}{Passed to \code{print.data.frame}.}
}
\details{
A concentration is used when every MIC tells on which side it lies, that is, when each MIC
is known to be at or below it or above it. An MIC of \code{>2} does not
decide 4 mg/L; with such MICs 4 mg/L is left out and listed in
\code{undecided}. Without \code{strata}, plates of different range are
therefore compared on the concentrations they share, and not at all when they
share none.

With \code{strata} the rule is applied within each stratum: a stratum takes
part at every concentration that all of its own MICs decide. Laboratories
that use plates of different range are then each compared on their own plate,
and their results are combined at each concentration over the laboratories
whose plate decides it. \code{isolates} and \code{strata} in \code{table} give
the number of isolates and of strata that take part at each concentration. A
stratum whose MICs come from several plates takes part at the
concentrations those plates share.

At each concentration the number of isolates of the comparison group above it
is set against the number expected when group labels are exchangeable, and the
difference is divided by its standard deviation under that exchange. With
\code{strata} the differences and variances are summed over strata, which is
the Mantel-Haenszel statistic (Mantel and Haenszel 1959); a stratum that holds
one group only adds nothing. The scan takes the largest absolute statistic over
the concentrations. Its p-value is the proportion of label permutations, within
strata if given, whose largest statistic is at least the observed one
(Westfall and Young 1993), so the choice of concentration is paid for.
\code{p_adjusted} applies the same reference distribution to each
concentration and shows at which concentrations the groups differ when all were
tried; \code{p_single} is the p-value of one concentration fixed in advance,
and is what \code{breakpoints} reports.

The groups can come from laboratories of different MIC levels in different
proportions. The plain percentages of all isolates may then hide or reverse the
difference that every laboratory shows. When they point the other way, or give
less than half or more than twice of the difference within strata, the sentence
gives the percentages within strata and names the plain ones beside them. Each
stratum has the weight \eqn{m(n-m)/n} in both groups, with \eqn{m} of its
\eqn{n} isolates in the comparison group, so the difference has the direction of
the statistic.

Permuting labels within strata keeps each stratum's own level of MICs and its
own mix of the two groups, so a difference between laboratories is not taken
for a difference between groups. It treats the isolates of one stratum as
exchangeable between the groups.

\subsection{The cluster as the unit}{
Isolates of one laboratory or farm are read alike. When a change differs from
one laboratory to another, permuting isolates within laboratories takes the
change of the laboratories that happen to hold most isolates for a change in
all. With \code{cluster}, each cluster adds its observed minus expected number
above each concentration, and the sum is divided by the root of its variance:
the sum of the squares of these contributions, but never less than the sampling
variance of the isolates. The floor matters when one group is small. Most
clusters then add the same small amount by chance, and their squares alone
would stand for no variation at all. When clusters hold both groups, the
reference values come from the same statistic after permuting the group labels
within strata. When every cluster holds one group only, they come from random
signs given to whole clusters (wild cluster score test), with normal noise for
what the variance between clusters lacks to the sampling variance. With
\eqn{k} clusters no p-value below \eqn{2^{1-k}}, the chance that all of them
lean the same way by accident, is given, so at least six are needed at the 5\%
level; the \code{sentence} says so when there are fewer. Use \code{strata = laboratory, cluster = laboratory} when each
laboratory holds both groups. The test is that of
\code{\link{mic_category_check}} with \code{cluster}.
}
\subsection{Larger than the reproducibility of the test}{
Two MICs of one isolate often differ by one twofold dilution. With
\code{margin}, the lower group is moved up by \code{margin} dilutions and the
scan asks, one sided, whether the other group still has more isolates above
some concentration; both directions are asked and the smaller p-value is
doubled. A positive answer means that above some concentration one group holds
more isolates than the other holds above the concentration \code{margin}
dilutions lower. A common difference of up to \code{margin} dilutions
does not give this, and a small subpopulation far above the rest does. A
negative answer does not show that the difference is small.
}
}
\value{
A \code{mic_cutoff_scan}: \code{table} with one row per concentration
(\code{cutoff}, the proportions above it \code{above_reference} and
\code{above_comparison}, their \code{difference}, the standardized
\code{statistic}, \code{p_single}, \code{p_adjusted}, and the numbers of
\code{isolates} and \code{strata} that take part; the proportions are those of the
isolates that take part, and \code{within_reference} and
\code{within_comparison} are the proportions compared inside the strata that hold
both groups, each stratum weighted alike in both, see Details); \code{p_value} of the
scan and \code{differ}; \code{cutoff}, the concentration reported: among
those at which the difference is shown, or else those with the largest
statistic, the one where the groups differ most; \code{breakpoints}, the comparison at each requested breakpoint
alone, with \code{status}: \code{"compared"}; \code{"one side"} when all isolates
lie on one side of it, where \code{differ} is \code{FALSE} and there is no p-value;
\code{"separate"} when no stratum holds both groups with isolates on both sides,
\code{"one group"} when only one group was read on plates that decide it, and
\code{"undecided"} when no stratum has plates that all decide it, with \code{differ}
missing in these three (\code{in_scan} is \code{TRUE} when a concentration of the
table divides the isolates in the same way);
\code{groups}, \code{n}, the number of \code{strata}, the number of
\code{clusters} that hold both groups (\code{NA} without \code{cluster}),
\code{beyond}, with \code{margin} the p-value, the direction, the
concentration and the two proportions of the comparison beyond the margin, the
\code{undecided} concentrations, the settings and \code{sentence}, one sentence for a report.
}
\references{
Mantel N, Haenszel W (1959). Statistical aspects of the analysis of data from
retrospective studies of disease. \emph{Journal of the National Cancer
Institute} 22, 719-748.

Westfall PH, Young SS (1993). \emph{Resampling-Based Multiple Testing}. Wiley.
}
\seealso{\code{\link{mic_category_check}}, \code{\link{mic_information_ladder}},
\code{\link{mic_order_index}}, \code{\link{mic_quantile_bounds}}}
\examples{
plate <- c(0.25, 0.5, 1, 2, 4, 8)
before <- rep(c("<=0.25", "0.5", "1", "2", "4", "8", ">8"), c(60, 80, 40, 15, 3, 1, 1))
after <- rep(c("<=0.25", "0.5", "1", "2", "4", "8", ">8"), c(58, 78, 40, 8, 2, 4, 10))
bounds <- mic_to_interval(c(before, after), panel = plate)
year <- factor(rep(c("before", "after"), each = 200), levels = c("before", "after"))
mic_cutoff_scan(bounds, year, breakpoint = 4, n_perm = 1999L, seed = 1L)

# eight laboratories, each with both years
lab <- rep(rep(paste0("L", 1:8), 25), 2)
mic_cutoff_scan(bounds, year, strata = lab, cluster = lab, margin = 1,
                n_perm = 999L, seed = 1L)
}
