\name{mic_compare}
\alias{mic_compare}
\alias{print.mic_compare}
\title{Compare two groups and report what else moved}
\description{
One call from a file of MICs to sentences for a report. The two groups are
compared at every concentration of the plate with the laboratory as the unit,
and the difference is compared with the reproducibility of the test. For a
control strain and for the other antibiotics in the data the report
says whether they changed too, and whether their MICs rule out that the
test moved by one twofold dilution.
}
\section{When to use}{
A surveillance table shows a difference between two years, regions or herds and you have to say whether it holds across laboratories, whether it is more than one dilution, and whether the test itself moved.
}
\usage{
mic_compare(data, group, drug = NULL, antibiotic = NULL, laboratory = NULL,
            control = NULL, breakpoint = NULL, margin = 1L, n_perm = 9999L,
            conf.level = .95, seed = NULL)
\method{print}{mic_compare}(x, ...)
}
\arguments{
\item{data}{A data frame with a column \code{bounds} of MIC intervals, such as
the \code{data} part of \code{\link{import_mic_table}}. Rows without an MIC are
left out, and the report counts them by group.}
\item{group}{Name of the column that holds the two groups compared. For a factor
the first level is the reference, otherwise the first value in sorted order.}
\item{drug, antibiotic}{The antibiotic compared and the name of the column that
holds antibiotics. Both or neither. The other antibiotics in \code{data} are
used as controls.}
\item{laboratory}{Name of the laboratory column; see \code{cluster} in
\code{\link{mic_cutoff_scan}}. Without it, or when all isolates come from one
laboratory, isolates are the units, and the report says so.}
\item{control}{Optional results of a control strain tested in the same runs, a
data frame with the same columns. In most cases ten to twenty results per
group are enough to rule out a shift of one dilution; see Details.}
\item{breakpoint}{Optional concentrations of interpretive categories, each given as
the highest MIC below the category: 4 when an isolate is resistant at an MIC
>4 mg/L, which on a twofold series is the same as \eqn{\ge}{>=} 8 mg/L. The report
gives the comparison at each of them.}
\item{margin}{Number of twofold dilutions of the reproducibility comparison and
of the shift that the controls are asked to rule out, or \code{NULL}.}
\item{n_perm, conf.level, seed}{As in \code{\link{mic_cutoff_scan}}.}
\item{x}{A \code{mic_compare}.}
\item{...}{Passed to \code{print.data.frame}.}
}
\details{
Without \code{control} the report of a difference says that a shift of the test
itself is not excluded.

The control strain and the other antibiotics say what else differed between the
two groups. A control strain whose MICs move in the same direction means
that a change of the test is not excluded. Other antibiotics moving the same
way can follow from the test, from the sampled population or from resistance to
several drugs. The function names no cause. The comparisons of the controls are
not adjusted for their number.

A control that shows no change is evidence only when its MICs could have
shown one. The report therefore asks a second question: can it be ruled out that
the test moved every MIC by \code{margin} dilutions or more? One group is
moved by the margin and compared with the other, one sided, in both directions,
and the shift is ruled out when both p-values are below \code{1 - conf.level}.
With few results of the control strain the report says that they do not rule it out. In a
simulation from the results of a control strain for 13 antimycobacterial drugs,
none of which had moved, ten results per group ruled out a shift of one
dilution in at least 80 percent of the studies for 9 of the drugs, and twenty in
at least 90 percent for 12. For the thirteenth nearly all MICs lay at the
lowest concentration of the plate, and no number of results ruled it out. When
at least half of the results of the control strain lie beyond an end of the plate, the report
says so.

The control strain asks about the test in the laboratories that read it. Its
MICs are compared within laboratories and each MIC is a unit, so a
control read in one laboratory can show that the test moved there. Isolates of
the other antibiotics are compared with the laboratory as the unit, like those of
the antibiotic compared.
}
\value{
A \code{mic_compare}: \code{scan}, the \code{\link{mic_cutoff_scan}} of the
antibiotic compared; \code{control}, the comparison of the control strain with
\code{n_reference}, \code{n_comparison}, \code{n_outside} (MICs at or below the
lowest concentration of the plate or above the highest), \code{differ}, \code{direction},
\code{p_value}, \code{shift_excluded} (is a shift of \code{margin} dilutions
ruled out) and \code{p_shift}; \code{others}, one row per other antibiotic with
\code{p_value}, \code{differ}, \code{direction}, \code{same_direction},
\code{shift_excluded} and \code{p_shift};
\code{laboratories}; and \code{sentence}.
}
\seealso{\code{\link{mic_cutoff_scan}}, \code{\link{mic_series_scan}}}
\examples{
plate <- c(0.25, 0.5, 1, 2, 4, 8)
labels <- c("<=0.25", "0.5", "1", "2", "4", "8", ">8")
one <- function(n, year, drug) data.frame(reading = rep(labels, n), year = year, drug = drug)
d <- rbind(one(c(12, 16, 8, 2, 1, 1, 0), "2019", "A"), one(c(2, 4, 10, 16, 6, 1, 1), "2020", "A"),
           one(c(12, 16, 8, 2, 1, 1, 0), "2019", "B"), one(c(12, 16, 8, 2, 1, 1, 0), "2020", "B"))
d$laboratory <- paste0("L", seq_len(nrow(d)) \%\% 8 + 1)
d$bounds <- mic_to_interval(d$reading, panel = plate)
control <- data.frame(reading = c(rep(c("0.5", "1", "2"), c(2, 9, 1)), rep(c("0.5", "1", "2"), c(3, 8, 1))),
                      year = rep(c("2019", "2020"), each = 12), drug = "A", laboratory = "L1")
control$bounds <- mic_to_interval(control$reading, panel = plate)
mic_compare(d, group = "year", antibiotic = "drug", drug = "A", laboratory = "laboratory",
            control = control, breakpoint = 4, n_perm = 999L, seed = 1L)
}
