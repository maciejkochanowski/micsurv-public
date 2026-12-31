\name{mic_fit_table}
\alias{mic_fit_table}
\alias{print.mic_fit_table}
\title{Observed and fitted MIC readings by panel cell}
\description{Count the readings in each cell of each tested panel and compare
them with the counts the fitted model expects there.}
\section{When to use}{
You want to see, well by well, whether the fitted curve reproduces the readings.
}
\usage{
mic_fit_table(model, panels = NULL, by = NULL, panel = NULL)
\method{print}{mic_fit_table}(x, ...)
}
\arguments{
\item{model}{An object returned by \code{\link{fit_micsurv}}.}
\item{panels}{Optional named list of tested concentration grids, as supplied to
\code{\link{import_mic_table}} or \code{\link{mic_to_interval}}. Each analysis
row is assigned to the panel whose limits match its recorded panel limits.
Default reconstructs each grid from the observed interval endpoints.}
\item{by}{Default pools the analysis. Otherwise a fitted predictor column name,
\code{"cluster"} for a cluster fit, or a vector of group labels aligned with the
analysis or original input rows.}
\item{panel}{The panel of every analysis row, when several panels have the same
limits and different concentrations between them: a fitted predictor column name
(a laboratory, for example) or a vector of labels aligned with the analysis or
original input rows. The labels are names of \code{panels}.}
\item{x}{A fit table.}
\item{...}{Passed to \code{print}.}
}
\details{
A cell is one interval between tested concentrations: \code{(0,g1]} for a
reading at or below the lowest well, \code{(g[k-1],g[k]]} for an ordinary
dilution reading and \code{(gK,Inf)} for growth at the highest well. The
expected count of a cell is the sum over the rows of that group of their fitted
probability of the cell, so each row contributes through its own panel and its
own linear predictor, and rows read on different panels are never pooled into
one cell.

The Pearson sum is descriptive. The parameters were fitted on the same
readings and the cells pool predictor profiles, so it is not a chi-squared
statistic with nominal degrees of freedom and no p-value is reported. The
per-cell standardized residuals are the part to read: a model that fits the
body of a distribution and misses one tail cell by many standard deviations
reports an adjusted ratio that no quantile of the fit supports.

Without \code{panels} the grid of a panel contains only the endpoints that
were observed on it, so a well that no reading touched is absent and its
expected count is folded into the neighbouring cell. Supply \code{panels} when
the documented grid matters.
}
\value{Object of class \code{mic_fit_table}. \code{table} holds one row per
group, panel and cell with its limits, observed and expected counts, Pearson
contribution and standardized residual. \code{summary} gives the cell count,
reading count, Pearson sum and largest absolute standardized residual for each
group and panel. \code{panels} returns the grids used and
\code{reconstructed_panels} states whether they were reconstructed. Printing it
says first whether the model reproduces the MICs, by the rule that
\code{\link{mic_identification_report}} uses (a standardized residual above 3 in
absolute value, or readings where fewer than one is expected), and then lists the
isolates observed and expected at each MIC. Of a table with more than 60 rows it
shows 60, the marked ones before the others.}
\examples{
d <- data.frame(arm = rep(c("early", "late"), each = 60),
  mic = c(rep(c("<=1", "2", "4", ">4"), c(30, 20, 7, 3)),
          rep(c("<=1", "2", "4", ">4"), c(10, 20, 20, 10))))
fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d)
mic_fit_table(fit, by = "arm")
}
\seealso{\code{\link{turnbull_diagnostic}}, \code{\link{mic_contrast_report}}}
