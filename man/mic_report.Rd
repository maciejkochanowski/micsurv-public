\name{mic_report}
\alias{mic_report}
\alias{print.mic_report}
\title{Report a comparison of two groups of isolates}
\description{
Compares the MICs of two groups of isolates, such as two years, and answers the
seven questions of a surveillance report: did the plate measure the MIC, can the
groups be compared, by how many dilutions do the MICs differ, at which
concentration, did all MICs rise or did isolates with high MICs become more
common, could the test or one laboratory have made the difference, and did the
change last. \code{\link{write_mic_report}} writes the result as one HTML file
with figures. The app of the package (\code{\link{run_micsurv_app}}) calls the
same functions and writes the same file.
}
\section{When to use}{
At the end of an analysis, to put the results of \code{\link{mic_compare}},
\code{\link{mic_identification_report}} and \code{\link{mic_series_scan}} for one
antibiotic into a report that can be read without R.
}
\usage{
mic_report(x, group, reference = NULL, comparison = NULL, drug = NULL,
           antibiotic = NULL, laboratory = NULL, control = NULL,
           breakpoint = NULL, organism = NULL, margin = 1L, n_perm = 9999L,
           conf.level = .95, seed = 1L, title = NULL, author = NULL,
           date = Sys.Date(), isolate = NULL)
\method{print}{mic_report}(x, ...)
}
\arguments{
\item{x}{The result of \code{\link{read_mic_table}} or \code{\link{import_mic_table}}, or a data frame with a
column \code{bounds} of MIC intervals. With a count column in the import, every
row counts as that many isolates.}
\item{group}{Name of the column with the groups, such as years. It may hold
more than two; the others are then used to follow the change into later
periods.}
\item{reference, comparison}{The two groups compared. By default the last two
groups in their order (factor levels, numeric or sorted order).}
\item{drug, antibiotic}{The antibiotic reported and the name of the column that
holds antibiotics. With one antibiotic in the data both may be left out. The
other antibiotics in the data are compared as in \code{\link{mic_compare}}.}
\item{laboratory}{Name of the laboratory column. Strongly advised: with it the
laboratory is the unit of every comparison, as long as there are enough of them
(see Details).}
\item{control}{Optional results of a control strain, a data frame with the same
columns and a column \code{bounds}, or an import. With a count column in the
import, every row counts as that many results.}
\item{breakpoint}{Optional breakpoint or ECOFF, given as the highest MIC that is
not resistant: 4 when an isolate is resistant at an MIC \eqn{\ge}{>=} 8 mg/L.}
\item{organism}{Name of the organism for the title. Taken from an organism
column with one value when left out.}
\item{margin, n_perm, conf.level, seed}{As in \code{\link{mic_compare}}. The seed
is used by every permutation test, so that the report is the same on every run.}
\item{title, author}{Optional title and author of the report.}
\item{date}{Date printed on the report. Give it to obtain the same file on
another day.}
\item{isolate}{Optional name of the column that names the isolates, to count
repeated results. A column named \code{isolate}, \code{isolate_id},
\code{strain}, \code{sample_id} or \code{id} is found without it. Not used when
one row stands for several isolates.}
\item{...}{Not used.}
}
\details{
The comparison at every tested concentration comes from \code{\link{mic_compare}},
the ratio of the MICs from \code{\link{fit_micsurv}} (log-logistic, with the
laboratory held equal) and \code{\link{mic_identification_report}} with a CR2
interval when laboratories are given. When the group holds more than two
periods, \code{\link{mic_series_scan}} compares every period with the one
before, and the report states whether the change from \code{reference} to
\code{comparison} held in the periods after it. The answers are written from
these results; the report contains every number they rest on.

With \eqn{k} laboratories as the units no p value can fall below
\eqn{2^{1-k}}{2^(1-k)}, 0.062 for five. Where this lies above
\code{1 - conf.level}, the isolates are the units instead and are compared within
the laboratories. The result then holds for these laboratories; the report says
so and gives the number of laboratories needed for a statement about
laboratories in general, six at the default level. \code{\link{mic_compare}}
always keeps the laboratory as the unit.

Groups that follow each other in time are recognised by their names, which begin
with a year, or by an ordered factor. For other groups, such as host species, the
report has no answer on whether a change lasted.

The section on the data counts, in both groups, the results left out, the
isolates of laboratories that hold one group only and repeated results of one
isolate. It points out a share of missing results that differs by five points or
more between the groups, names of laboratories that differ only in case or
punctuation, and a breakpoint that is not a tested concentration. Nothing is
removed: repeated results all count until the user keeps one per isolate.

MICs that cannot be compared, because they could not be read or have no group,
laboratory or antibiotic, are counted by reason at the top of the report.
MIC50 and MIC90 come from \code{\link{mic_quantile_bounds}}, the statement on the
plates that the groups share from \code{\link{mic_panel_comparability}}, and the
share of isolates in a group with higher MICs from \code{\link{mic_tail_mixture}},
when its model can be fitted.
}
\value{
A \code{mic_report}: \code{answers}, a list of seven questions with
\code{question}, \code{answer}, \code{flag} (a change worth attention) and
\code{detail}; \code{conclusion}, the finding in plain words; \code{summary}, a
table with the isolates, MIC50, MIC90 and percentages of both groups;
\code{checks}, the table and the remarks on the data; \code{few}, \code{NULL} or the
number of laboratories when they are too few to be the units;
\code{left_out}, the number of MICs left out with the reasons; \code{compare}, the \code{\link{mic_compare}} result;
\code{model}, the \code{\link{mic_identification_report}} or \code{NULL} with
\code{model_error}; \code{distribution}, the numbers of isolates at every
recorded MIC; \code{laboratories}, the percentage above the concentration of the
largest difference in every laboratory; \code{years} and \code{series} for more
than two periods; \code{plates}; \code{settings}; \code{fingerprint}, an MD5
checksum of the MICs compared; and the versions of micsurv and R.
}
\seealso{\code{\link{write_mic_report}}, \code{\link{run_micsurv_app}}, \code{\link{mic_compare}}}
\examples{
mics <- read_mic_table(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv",
                                   package = "micsurv"),
                       value = "reading", panel = "plate", count = "n",
                       laboratory = "laboratory")
report <- mic_report(mics, group = "year", laboratory = "laboratory",
                     breakpoint = 4, n_perm = 999L, seed = 1L)
report
\donttest{
write_mic_report(report, file.path(tempdir(), "micsurv-report.html"))
}
}
