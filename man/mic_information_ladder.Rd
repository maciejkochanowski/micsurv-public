\name{mic_information_ladder}
\alias{mic_information_ladder}
\alias{print.mic_information_ladder}
\title{What exact MICs, MICs from a plate and categories are each worth for a comparison}
\description{
Sets the result of the survival analysis beside the information that each way
of recording an MIC keeps. For the difference found between two groups it gives
the chance that a study of this size shows it, and the number of isolates
needed to show it, from exact MICs, from the MICs read on the plates and from each set
of susceptibility categories.
}
\section{When to use}{
You want to tell a programme what keeping the MICs is worth: how many isolates show a difference from the MICs and from categories. Also when you plan a study and have MICs of the two groups that show the difference you expect.
}
\usage{
mic_information_ladder(model, profiles, category, contrast = c(1L, 2L), group = NULL,
                       uncertainty = "auto", conf.level = .95, power = .8,
                       min_group = 5, criterion = c("scan", "rank"))
\method{print}{mic_information_ladder}(x, ...)
}
\arguments{
\item{model}{A fit from \code{\link{fit_micsurv}}.}
\item{profiles}{Data frame with the two predictor profiles to compare, as for
\code{\link{cluster_contrast}}.}
\item{category}{The result of \code{\link{mic_category_check}} for the same two
groups. It supplies the shares of information and the terms of the comparison.}
\item{contrast}{Rows of \code{profiles}: reference, then comparison.}
\item{group}{Passed to \code{\link{cluster_contrast}}.}
\item{uncertainty}{Interval of the fitted ratio, one of the methods of
\code{\link{cluster_contrast}}. By default \code{"cluster_cr2"} (the laboratory as
the unit) when the model was fitted with two or more clusters, and \code{"model"} when it
was not. Its standard error is the starting point.}
\item{conf.level}{Confidence level; one minus it is the two-sided test level.}
\item{power}{Power for \code{isolates_needed}, above 0.5 and below 1.}
\item{min_group}{Smallest number of isolates that \code{isolates_needed} may
leave in the smaller of the two groups.}
\item{criterion}{The comparison behind \code{isolates_needed} and
\code{power}: \code{"scan"}, the largest difference over the concentrations, as
in \code{\link{mic_cutoff_scan}}, or \code{"rank"}, the rank comparison.}
\item{x}{A \code{mic_information_ladder}.}
\item{...}{Unused.}
}
\details{
A dilution reading is an interval-censored observation of the MIC, and a
susceptibility category is the same observation cut at the breakpoints only.
Under proportional odds, which is the log-logistic survival model, data
grouped into cells with pooled proportions \eqn{p_j} keep the share
\eqn{1 - \sum p_j^3} of the information about a shift (Whitehead 1993).
\code{\link{mic_category_check}} computes that share for the plate readings
against an exact MIC and for each set of categories against the readings, on
the two groups as observed and within the adjustment strata. This function
states every rung as the same comparison on a coarser record.

With \code{criterion = "scan"} the comparison is that of
\code{\link{mic_cutoff_scan}}, which also decides \code{readings_differ} and
\code{categories_differ} in \code{\link{mic_category_check}}: the largest
difference in the share of isolates above a concentration. The readings are
compared at every concentration of the plate and pay for the choice; the
categories are compared at their breakpoints. When a difference lies on the
breakpoint the categories can therefore need slightly fewer isolates than the
readings, and when it lies elsewhere they need more, or no number suffices. The
differences at the concentrations are jointly normal in large samples, with a
covariance that follows from the two distributions as observed. The critical
value comes from their covariance without a difference, and the number of
isolates is the size of study at which the largest standardized difference, in
the direction found, reaches it with the requested power. The categories have to
show the difference that the MICs show: when the groups differ the other way at
every breakpoint, no number suffices. With one breakpoint
this is the usual sample-size formula for two proportions. That approximation is
too favourable when a small group or a rare reading leaves few isolates on one
side of a concentration. Where a study of the size found would leave fewer than
ten isolates of the smaller group expected there, the size is taken from at
least 1,500 studies of different size, drawn from the two distributions as
observed, with the isolates of each group spread over the strata in the
proportions of this study, and each judged by the permutation test itself (the draws are the same
at every call; a call can take several seconds). Clusters enter through the
variance they add at each concentration. Where the study found would hold fewer
than 200 clusters, the size is taken from drawn studies made of whole clusters of
the data, each judged by the cluster test of \code{\link{mic_category_check}}, and never holds fewer than
the six clusters that this test needs at the 5 percent level. How much an exact MIC would
help the scan is not fixed by plate readings, so that number is left out.

With \code{criterion = "rank"} the comparison is the rank comparison of the two
groups, the score test of the log-logistic survival model. For the
plate readings and for each set of categories \code{\link{mic_category_check}}
returns its effect \eqn{d} (the ordering index minus a half), its variance
\eqn{V_0} when the groups do not differ and \eqn{V_1} at the two distributions
as observed, stratified as the check is, and the ratio \eqn{D} of the variance
of the index over resampled clusters to \eqn{V_1}. A study then has to be
\eqn{D (z_{\alpha/2}\sqrt{V_0} + z_\beta\sqrt{V_1})^2 / d^2} times its size
to show the difference with power \eqn{1-\beta}. For an exact MIC the number
for the readings is multiplied by the share \eqn{v} that the readings keep.

\code{power} in the table is the chance that a two-sided test at level
\code{1 - conf.level} shows the difference that was found in a study of the
present size, and \code{isolates_needed} the number of isolates, in the present
proportions and with the present clustering, that shows it with the requested
power. \code{needed_low} and \code{needed_high} are that number at the limits
of the difference: the simultaneous limits over the concentrations compared, or
the limits of the index for the rank comparison. There is no upper number when
the comparison shows no difference. \code{kept_of_exact} and
\code{kept_of_reading} are Whitehead's shares.
They describe the record itself; the numbers of isolates also depend on where
the difference lies relative to the breakpoints, so a set of categories that
keeps some information can still need very many isolates when the two groups
differ little across its breakpoints. The sentence states the difference that the
numbers belong to: with the scan criterion the shares of isolates above the
concentration at which the readings of the two groups differ most, with the rank
criterion the ratio of MICs. The fitted model supplies that ratio with its interval;
\code{\link{mic_identification_report}} says whether the readings determine it.

The numbers of the scan criterion for 80 percent power were checked on 265
comparisons of surveillance data that show a difference (15 to 130 from each of
four data sets): 2,000 studies of the stated size were drawn from the two
distributions of each comparison and judged by the permutation test. With at
least 30 isolates in the smaller group, 75.2 to 83.5 percent of the studies
showed the difference on the readings (145 comparisons) and 75.6 to 83.6 percent
at the breakpoint (150 comparisons). With 6 or 7 isolates in the smaller group a
single isolate changes the chance by many points, and it was 61 and 65 percent
in the two lowest cases. Within laboratories the numbers were checked in the same way
on 65 comparisons of \emph{Mycobacterium tuberculosis}, most of them with a small group
spread over several laboratories: 75.6 to 85.8 percent of the studies showed the
difference on the readings (28 comparisons) and 72.8 to 84.0 percent at the breakpoint
(33 comparisons); the others need no more than the smallest study that is ever
stated. With farms of ten isolates as clusters (four
designs of 18 to 122 farms, 4,000 studies each) 79.9 to 81.8 percent of the
studies showed the difference on the readings and 75.6 to 83.5 percent at the
breakpoint. For the rank criterion, in a simulation of two equal
groups with a true ratio of MICs of 1.3, 2 or 4, the numbers were followed by 80
to 89 percent power: survival regression on exact MICs and on plate readings,
the rank-sum test on readings, on one breakpoint in the body, the upper part or
the tail of the distribution, and on three categories (21 analyses, 2,000
replicates each; Additional file 2 of the accompanying article).
}
\value{
A list of class \code{mic_information_ladder} with \code{table} (one row for
exact MIC, one for the plate reading, one for each scheme: \code{kept_of_exact},
\code{kept_of_reading}, \code{isolates_equivalent} with its limits,
\code{multiplier}, \code{power}, \code{isolates_needed} with
\code{needed_low} and \code{needed_high}),
\code{sentence} (one sentence for a report), \code{difference} (with the scan
criterion the concentration at which the readings differ most, the share of
isolates above it in each group and the isolates on plates that test it), the
fitted \code{ratio} with its interval and method, \code{ratio_note} (a sentence
when the plates do not fix that ratio, otherwise \code{NULL}), \code{difference_note}
(filled when the percentages of all isolates together run against the comparison within the
strata), \code{left_out} (a sentence that names the tested concentrations that are not
compared, otherwise \code{NULL}), \code{breakpoints}
of each scheme and the settings.

The printed result starts with the difference and the numbers of isolates, each
with its limits beside it. The ratio calculated by the model is followed by its
note. The row for an exact MIC is printed only when it has a number of isolates,
that is with \code{criterion = "rank"}.
}
\references{
Whitehead J (1993). Sample size calculations for ordered categorical data.
\emph{Statistics in Medicine} 12, 2257-2271.
}
\seealso{\code{\link{mic_category_check}}, \code{\link{mic_cutoff_scan}}, \code{\link{cluster_contrast}},
\code{\link{mic_identification_report}}}
\examples{
d <- read.csv(system.file("extdata", "narms_ecoli_gentamicin_2010_2014.csv",
                          package = "micsurv"))
d <- d[d$plate == "CMV2AGNF" & d$year \%in\% 2011:2012, ]
x <- import_mic_table(d, list(CMV2AGNF = 2^(-2:4)), "MIC_mg_L", "plate", "operator",
                      default_unit = "mg/L", source = "FDA", count = "n")
x$data$year <- factor(x$data$year)
both <- data.frame(year = factor(c("2011", "2012")), product_code = "GB", state = "GA")
r <- mic_distribution_report(x, bounds ~ year + product_code + state, both,
                             "Escherichia coli", "Gentamicin", single_pair = TRUE)
check <- mic_category_check(r, list("S<=4, I 8, R>=16" = c(4, 8)), n_boot = 0L)
fit <- fit_micsurv(bounds ~ year + product_code + state, x$data, count = n, n_boot = 0L)
mic_information_ladder(fit, both, check, uncertainty = "model")
}
