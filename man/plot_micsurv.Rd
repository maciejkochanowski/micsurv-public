\name{plot_micsurv}
\alias{plot_micsurv}
\alias{plot.micsurv}
\title{Plot fitted MIC curves, ratios, MIC50 and MIC90, and the check against the MICs}
\description{Draw one plot with base graphics on the active device.}
\section{When to use}{
You want the figures: fitted curves, a forest plot of effects, percentiles.
}
\usage{
plot_micsurv(model, type = c("curves", "forest", "turnbull_check", "quantiles"),
             newdata = NULL, by = NULL, probs = c(0.5, 0.9),
             conf.level = 0.95, main = NULL, uncertainty = "auto")
\method{plot}{micsurv}(x, ...)
}
\arguments{
 \item{x, ...}{\code{plot(x, ...)} is \code{plot_micsurv(x, ...)}.}
 \item{uncertainty}{Method for the forest and quantiles plots. With
 \code{"auto"} a fit that names laboratories or herds gets an interval that
 counts these as units: the CR2 one, or the cluster bootstrap when the fit has
 refits. Explicit choices are listed in \code{\link{summary.micsurv}}.}
 \item{model}{A fitted \code{micsurv} model. For a
 \code{\link{mic_scale_sensitivity}} result, the plot compares conditional
 ratios with intervals from the normal approximation, using the probabilities and confidence level
 from that result. Use its \code{plot} method for profile intervals.}
 \item{type}{\code{"curves"}: percentage of isolates with an MIC above each
 concentration, calculated by the model. \code{"forest"}: ratios of MICs with
 their intervals, or the MICs of the groups in mg/L for a formula without an
 intercept. \code{"turnbull_check"}: the curve calculated by the model
 beside the percentages from the MICs alone (the Turnbull estimate).
 \code{"quantiles"}: MIC50, MIC90 or other \code{probs} with their intervals.}
 \item{newdata}{Predictor profiles for curves and quantiles. With no
 profiles the curves plot averages over the analysis population, and the
 quantiles plot shows each distinct fitted design profile.}
 \item{by}{Grouping variable for the Turnbull comparison, as in
 \code{turnbull_diagnostic}.}
 \item{probs}{Probability levels for the quantiles plot.}
 \item{conf.level}{Pointwise confidence level for the forest or quantiles plot.}
 \item{main}{Optional plot title.}
}
\details{The left margin of the forest and quantiles plots is widened to hold the
row labels, and restored afterwards. Percentages are drawn; the returned data
hold fractions. The Turnbull plot compares probabilities at observed finite
concentrations. Open symbols in the quantile plot mark point estimates
outside the reported concentration range. In the forest plot they mark ratios that
the plates do not fix (see \code{fixed_by_plate} in \code{\link{tidy_micsurv}}). See the returned data for the
actual ranges and their source.}
\value{Invisibly returns the plotted data frame, or the complete diagnostic
list for \code{"turnbull_check"}.}
\note{On effect and quantile plots a cross marks each point without a finite
interval; a starred row denotes partial refits. The returned data include the
method and row-specific reason. The uncertainty selection applies to these
two plot types; the curves are point estimates.}
\seealso{\code{\link{turnbull_diagnostic}}, \code{\link{predict_mic_quantiles}},
\code{\link{tidy_micsurv}}}
\examples{
d <- data.frame(mic = c("<=1", "2", "2", "4", "4", "8", ">8"))
m <- fit_micsurv(mic_to_interval(mic, panel = c(1,2,4,8)) ~ 1, d)
plot_micsurv(m, "turnbull_check")
}
