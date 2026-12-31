\name{mic_prediction_check}
\alias{mic_prediction_check}
\title{Compare predictions of recorded dilution categories on matched folds}
\description{
Evaluate probability predictions from three interval regressions, two
cumulative logistic regressions and training-cell frequencies. Report full
data predictions separately from held-out errors.
}
\section{When to use}{
You want to know which method best predicts the MICs of isolates it has not seen, and whether a curve does better than simple counting.
}
\usage{
mic_prediction_check(report, folds = 5L, repeats = 10L, seed = 1L, splits = NULL,
  smoothing = FALSE)
}
\arguments{
\item{report}{A \code{\link{mic_review}}, \code{\link{mic_distribution_report}}
or \code{\link{mic_contrast_report}} with two groups, documented panels and
identifiable additive predictors. Use replicated discrete covariate profiles.}
\item{folds}{Number of folds, at least two.}
\item{repeats}{Number of repeated partitions, at least one.}
\item{seed}{Nonnegative random seed, or NULL to use the current generator.}
\item{splits}{Optional numeric matrix of nonnegative integer test counts,
one row per returned category, with folds nested within repeats. Each repeat
must account for all observations exactly once. For unclustered data only.}
\item{smoothing}{If TRUE, also evaluate two training-cell smoothing rules
on the same partitions and retain the held-out probabilities. Disabled by
default.}
}
\details{
Prediction requires an additive formula with an intercept and untransformed
predictors. Interactions, transformed terms and offsets are unsupported.
This applies to both immediate and subsequent prediction checks. Recreate
older reports if the original terms or factor coding cannot be recovered
from the same reviewed cohort.

The proportional odds model (PO) uses shared ordered cutpoints on the union
of the grids. PO-G uses separate cutpoints by group and common effects of the
remaining predictors. Each reading contributes the probability of its
original interval. Unobserved ends are open. The first cutpoint and slopes
are bounded by 30 in absolute value and increments lie between 1e-7 and 30.
Boundary fits may indicate sparse categories. Interpret fitted probabilities
at documented wells only.

In each PO and PO-G training sample, quantitative adjustment columns are
centered and scaled by the mean and root mean square deviation weighted
by the positive training frequencies. The same transform is applied to
both interval endpoints and the prediction matrix. Group indicators and
categorical contrasts keep their coding. The full-data fit uses a separate
transform. Constant or dependent columns do not support estimation.

The same folds are used for all methods. Split frequencies within each
profile-panel cell or hold out entire clusters across cells and arms. Training
cells must remain represented. Compute squared errors for binary outcomes
at each tested well. First average over the wells on each record, then over
records, then over repeats. The shared-grid score uses only common wells.
Prediction loss is per observation even when standardization weights differ.
Smaller Brier losses indicate better category predictions in represented
cells. Folds and repeats overlap and do not provide independent replicates.
A failed fold removes that method from the paired summary. If any interval
straddles a tested well on its own panel, report available model fits without
a validation ranking. Prediction cannot certify a latent median or a change
in measurement scale.

With \code{smoothing=TRUE}, two additional benchmarks mix each training
cell's empirical CDF with that of all other profiles in the same group
on the same named panel. The weight on other profiles is
\eqn{10/(n+10)} for \code{shrink10}, where \eqn{n} is the cell's training
count. For \code{shrinkLOO}, one shared weight between zero and one
minimizes the native-grid Brier score after leaving out each training
record in turn. A flat objective gives zero weight to other profiles.
Each training cell needs at least two records for \code{shrinkLOO}.
Smoothing is unavailable for clustered data, cells with no other
profile on the same panel or unresolved well outcomes. These benchmarks
do not select or replace a primary model.
}
\value{
A list with \code{summary}, \code{by_threshold}, \code{iterations},
full-data \code{calibration}, \code{contrasts} and \code{fits}, collapsed
\code{categories}, \code{splits}, settings and any \code{failures} or
\code{unavailable} reason. Fold zero denotes the full data fit. The observed
contrast is omitted when membership at the well is unresolved.

Printed, the result names the method that predicted best and the methods without
a clear difference from it. A method counts as clearly worse if its error is at
least 1 percent larger and larger in every repeat. This is a description of the
isolates at hand, not a test, because the repeats use the same isolates.
\code{cluster} names the column whose isolates were left out together. The
names stand for: \code{empirical}, counted percentages of the other isolates of
the same group on the same plate; \code{PO}, proportional-odds model; \code{PO-G},
proportional-odds model with separate cutpoints by group.

\code{fold_diagnostics} records the PO and PO-G status, covariate rank
(including group and intercept), maximum absolute projected gradient,
optimizer code and boundary indicators for each fit. A projected gradient
above 0.001 fails the fit. \code{gaps_at_floor} counts cutpoint spacings
within 1e-6 of the minimum. \code{other_limits} counts remaining parameters
within 1e-6 of either bound. \code{scaling} records quantitative columns'
training centers and scales by fold.

When requested, \code{held_out} gives fold-wise predictions and observed
counts. \code{smoothing} reports the extra methods separately, including
their \code{summary}, \code{iterations}, \code{calibration}, \code{held_out},
\code{weights} by block and fold, and any \code{failures} or
\code{unavailable} reason. The six default methods retain their own summaries.
}
\examples{
d <- data.frame(arm=rep(c("a","b"),each=4), panel="P",
    mic=rep(c("<=1","2","4",">4"),2), n=c(40,20,20,20,10,20,35,35))
x <- import_mic_table(d,list(P=c(1,2,4)),"mic","panel",
    default_unit="mg/L",count="n")
r <- mic_review(x,bounds~arm,data.frame(arm=c("a","b")),
    "Example","Drug",single_pair=TRUE,B=0)
mic_prediction_check(r,folds=2,repeats=1)
}
