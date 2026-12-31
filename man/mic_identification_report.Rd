\name{mic_identification_report}
\alias{mic_identification_report}
\alias{print.mic_identification_report}
\title{The contrast, the branch of the reporting rule, and what the categories
show, in one call}
\description{
Compose the outputs a comparison of MICs is written up from: the
contrast with a cluster-robust interval, the fit diagnostics that decide
whether that interval may be quoted, the split of the difference into the part
a susceptibility category comparison carries and the part inside the
categories, and the limits the MICs support without a model.
}
\section{When to use}{
You want one statement of what to report for a comparison, with a sentence ready for the report.
}
\usage{
mic_identification_report(model, profiles = NULL, contrast = c(1L, 2L),
                          group = NULL, uncertainty = "auto",
                          conf.level = .95, mixture = NULL,
                          mixture_ratio = NULL, fit = NULL, category = NULL,
                          bounds = NULL, fit_groups = NULL,
                          residual_cut = 3, expected_floor = 1,
                          min_share = .5)
\method{print}{mic_identification_report}(x, ...)
}
\arguments{
\item{model}{A \code{\link{fit_micsurv}} model, with \code{profiles}, or a
\code{\link{cluster_contrast}} result computed earlier. The second form takes
parts fitted at different times or under different versions of the package.}
\item{profiles}{Predictor profiles, as for \code{\link{cluster_contrast}}.
Required with a fitted model, ignored with a contrast.}
\item{contrast}{Two distinct row indices of \code{profiles}: reference,
comparison.}
\item{group}{Optional name of the predictor that separates the two arms.}
\item{uncertainty}{One method named in the contrast table, whose row is
reported. By default the bias-reduced cluster-robust interval
(\code{"cluster_cr2"}, the laboratory as the unit) when the model was fitted
with two or more clusters, and the interval of the model (\code{"model"}, the isolate
as the unit) when it was not. Of a contrast calculated earlier without a
\code{"cluster_cr2"} row, the first row.}
\item{conf.level}{Confidence level, when the contrast is computed here.}
\item{mixture}{A \code{\link{mic_tail_mixture}} fit on the same design, the
condition it raised when it refused, or \code{NULL} when the tail was not
assessed. The three are distinguished: a refusal because no eligible MIC
lies above its top well says that a second component is not needed.}
\item{mixture_ratio}{The two-component ratio for this contrast, when the
mixture was fitted on another design or is not supplied. Taken from the
mixture's own coefficients when omitted.}
\item{fit}{A \code{\link{mic_fit_table}} result, or \code{NULL} when the fit
was not checked cell by cell.}
\item{category}{A \code{\link{mic_category_check}} result, or \code{NULL}.}
\item{bounds}{A \code{\link{mic_quantile_bound_ci}} result carrying a
\code{ratio} row, a \code{\link{mic_quantile_bounds}} result, or
\code{NULL}. The ratio row of the 0.5 quantile decides whether the MICs
fix the comparison at all. Without such a row, the range that the MICs leave
for the ratio of the two medians is read from the MICs of the model, also
for a contrast from \code{\link{cluster_contrast}} (see Details). Only for a
contrast from elsewhere are the MICs not at hand, and the sentence says that
this was not checked.}
\item{fit_groups}{Groups of the fit table to judge the fit on, usually the two
arms of the contrast. By default every group counts, which in a table split by
a predictor with several levels brings in cells from arms the contrast does not
compare.}
\item{residual_cut}{A cell of the fit table counts as misplaced when its
standardized residual exceeds this value.}
\item{expected_floor}{A cell also counts as misplaced when MICs are
observed where the model expects fewer than this many. This catches the top of
the plate, where the expected count is a fraction of one and the cell is the
one an upper quantile would be read from.}
\item{min_share}{With categorical predictors held equal: the proportion of the
isolates that must lie in levels in which both medians are on the plate for
the ratio to count as fixed by the MICs.}
\item{x}{Result of \code{mic_identification_report}.}
\item{...}{Options for printing the evidence table.}
}
\details{
No quantity here is computed anew. Each is produced by the function the
\code{evidence} table names for it, and this function adds the decision, taken
from stated tests rather than from the analyst's judgement:
\enumerate{
\item \emph{Report the ratio of medians and the fitted percentiles.} The fitted
curve reproduces the MICs in every cell and no second subpopulation was
needed.
\item \emph{Report the ratio of medians, without fitted percentiles.} The upper
end of the distribution is not reproduced, either because cells depart from the
fitted curve or because a second subpopulation had to be allowed for, but the
MICs fix the ratio from both sides and the second subpopulation leaves it
inside its own interval.
\item \emph{Report the limit that the MICs fix.} The comparison cannot be
estimated, or the MICs fix the ratio from one side only, or allowing for a
second subpopulation moves the ratio outside its interval. The limit is
reported in place of a single figure: more than, or less than, so many times.
A limit that does not exclude a ratio of 1 is reported with the remark that it
leaves open in which group the median was higher.
When the MICs set no limit at all, for example when both medians lie beyond
the highest concentration, no ratio is reported, and the result points to
\code{\link{mic_cutoff_scan}}, which compares the percentage of isolates above each
concentration that the plates do hold.
}
Two things separate branch 3 from branch 2, and neither is the size of the
second component. The first is identification from the measurements: when the
reference quantile sits at a panel floor, the MICs bound the ratio from one
side only, and the fitted ratio is then an extrapolation beyond the panels
whatever its interval looks like. The second is whether the component moves the
ratio, judged against the contrast's own interval rather than a fixed
percentage, because what matters is whether it moves the ratio by more than the
data already leave open.

Called without a ratio row in \code{bounds}, the function reads from the
MICs of the model what they fix without it. The MICs of the two groups,
taken together, give the range of the ratio of their medians, as
\code{\link{mic_quantile_bound_ci}} does. When the model holds categorical
predictors equal, for example laboratories that read plates of their own, the
fitted ratio is a ratio within their levels. The medians are then also read
within each level that holds both groups, and the ratio counts as fixed by the
MICs only when the levels in which both medians lie on the plate hold at
least \code{min_share} of the isolates. Otherwise no ratio is reported, even
when the pooled MICs place both medians on a plate.

When two groups are compared without other predictors, the fitted ratio and the
range from the MICs speak of the same quantity. A fitted ratio outside that
range is then reported together with it (\code{ratio_outside_bounds}).

A thinly supported component (\code{thin_support}) is a statement about the
tail. It withholds the quantiles, as a fitted component does, and leaves a
ratio it does not move where it was.
}
\value{
A list of class \code{mic_identification_report} with \code{sentence} (one
sentence that can go into a report as it stands: the ratio with its interval,
or the limit, and the proportion of the difference the categories show when a
category check is supplied), \code{table} (one row:
the labels, the branch with its decision, reason and sentence, the ratio and interval,
withheld in branch 3 but kept as \code{ratio_as_fitted}, and the proportion shown by the categories
when one is supplied), \code{verdict} (the branch and the four tests behind
it), \code{evidence} (one row per decisive quantity, with the function that
produced it), \code{contrast}, \code{misfit} (the cells not reproduced, worst
first), \code{category}, \code{bounds}, \code{within} (the levels held equal
in which both medians lie on the plate, and the proportion of the isolates they
hold) and the settings.

The sentence names the two groups by the predictors that differ between them.
When the model holds other predictors equal and has no interaction between
them and the groups, the ratio is the same at each of their levels; the
sentence then names these predictors once, after the interval ("with
laboratory held equal"). \code{table} keeps the full labels in
\code{reference_label} and \code{comparison_label}, the short ones in
\code{reference_short} and \code{comparison_short}, and the predictors held
equal in \code{held_fixed}. With such an interaction the ratio belongs to the
level given and the full labels are used. A limit comes from the MICs of
the two groups alone, so its sentence names no predictor as held equal.
}
\examples{
d <- data.frame(arm = rep(c("a", "b"), each = 60),
    mic = c(rep(c("<=1", "2", "4"), c(30, 20, 10)),
            rep(c("<=1", "2", "4", ">4"), c(10, 20, 25, 5))),
    panel = "P", site = rep(letters[1:6], 20))
d$bounds <- mic_to_interval(d$mic, panel = c(1, 2, 4))
m <- fit_micsurv(bounds ~ arm, d, cluster = site, n_boot = 0L)
p <- data.frame(arm = c("a", "b"))
mic_identification_report(m, p, uncertainty = "cluster_sandwich",
                          fit = mic_fit_table(m, panels = list(P = c(1, 2, 4))))
}
\seealso{\code{\link{cluster_contrast}}, \code{\link{mic_tail_mixture}},
\code{\link{mic_fit_table}}, \code{\link{mic_category_check}},
\code{\link{mic_quantile_bounds}}}
