\name{micsurv-package}
\alias{micsurv-package}
\alias{micsurv}
\docType{package}
\title{Survival Analysis of Minimum Inhibitory Concentrations}
\description{Estimate how minimum inhibitory concentration (MIC) varies
between years, host species or regions after accounting for the other factors
in the model. The analysis uses the dilution panel for each isolate, including
the limits of readings such as \code{"<=0.25"} and \code{">64"} mg/L.
It requires no clinical breakpoint or susceptible/resistant classification.}
\details{
For one organism and antimicrobial, use \code{\link{import_mic_table}} to
match laboratory readings to documented panels, or \code{\link{mic_to_interval}}
to interpret a vector of readings. Use \code{\link{fit_micsurv}} to fit an
accelerated failure time (AFT) regression with the desired predictors.
\code{summary(fit)} displays the fitted formula and effects as MIC ratios
and shifts in twofold dilutions with labelled confidence intervals.
\code{\link{tidy_micsurv}} returns those estimates in a data frame.

In the additive model below, the 2014 coefficient compares 2014 with 2010
for the same meat product and US state. An MIC ratio of 1.245 corresponds
to a 24.5 percent higher fitted median MIC and a shift of 0.317 twofold
dilutions. With a shared AFT scale, the ratio also applies to the other
conditional quantiles. The year comparison describes an association.
The model-based confidence interval assumes independent isolates.

Use \code{\link{mic_quantile_report}} to report MIC50 or MIC90 for a
specific predictor profile, its confidence interval, the fraction of documented
panels spanning the estimate and the Turnbull quantile location interval.
\code{\link{turnbull_diagnostic}} and \code{\link{plot_micsurv}} compare
observed interval-censored distributions with the fitted model.
For genuine farm or laboratory identifiers, \code{\link{cluster_contrast}}
reports replication for the selected comparison and estimates after deleting
each cluster. Whole-cluster confidence intervals depend on the independent
sampling units represented in the data.

\code{vignette("multivariable_analysis", package = "micsurv")} walks through
the NARMS example below, from raw readings to adjusted effects and MIC
quantiles. Further vignettes cover data import (\code{"laboratory_export"}),
single-year NARMS frequency tables (\code{"narms"}), panel changes
(\code{"panel_validation"}) and the two-period comparison across pig farms
(\code{"tiamulin"}).
}
\section{Functions by task}{
A dilution reading is an interval-censored observation of the MIC, so groups of
isolates are compared by survival analysis, with concentration in place of time.
The functions follow the order of an analysis.
\describe{
\item{Read the laboratory table}{\code{\link{import_mic_table}}, \code{\link{mic_to_interval}},
\code{\link{mic_resolution_report}}, \code{\link{mic_panel_comparability}}, \code{\link{mic_common_grid}}}
\item{Plan a study}{\code{\link{mic_panel_information}}, \code{\link{mic_panel_power}}}
\item{Measure the difference}{\code{\link{fit_micsurv}}, \code{\link{tidy_micsurv}},
\code{\link{cluster_contrast}}, \code{\link{mic_cluster_vcov}}, \code{\link{compare_micsurv_dist}},
\code{\link{predict_mic_quantiles}}, \code{\link{mic_quantile_report}}}
\item{Check the model against the readings}{\code{\link{mic_fit_table}}, \code{\link{turnbull_diagnostic}},
\code{\link{mic_tail_mixture}}, \code{\link{mic_tail_mixture_test}}, \code{\link{mic_scale_sensitivity}},
\code{\link{mic_median_sensitivity}}, \code{\link{mic_prediction_check}}, \code{\link{mic_panel_audit}},
\code{\link{mic_panel_bootstrap}}}
\item{State what the readings fix without a model}{\code{\link{mic_quantile_bounds}},
\code{\link{mic_quantile_bound_ci}}, \code{\link{mic_shift_bounds}}}
\item{Compare the distributions concentration by concentration}{\code{\link{mic_distribution_contrast}},
\code{\link{mic_well_report}}, \code{\link{mic_order_index}}, \code{\link{mic_ordinal_contrast}},
\code{\link{mic_geometry}}, \code{\link{mic_trajectory}}}
\item{Weigh the categories}{\code{\link{mic_category_check}}, \code{\link{mic_information_ladder}},
\code{\link{mic_cutoff_scan}}}
\item{Report}{\code{\link{mic_identification_report}}, \code{\link{mic_review}},
\code{\link{mic_contrast_report}}, \code{\link{mic_distribution_report}}, \code{\link{plot_micsurv}}}
}
Each help page begins with a section \emph{When to use}.
}
\examples{
path <- system.file("extdata", "narms_ecoli_gentamicin_2010_2014.csv",
                    package = "micsurv", mustWork = TRUE)
raw <- read.csv(path)
grid <- 2^(-2:4)
panels <- list(CMV1AGNF = grid, CMV2AGNF = grid, CMV3AGNF = grid)
imported <- import_mic_table(raw, panels, value = "MIC_mg_L", panel = "plate",
    operator = "operator", default_unit = "mg/L", source = "FDA", count = "n")
stopifnot(nrow(imported$problems) == 0L)
d <- imported$data
d$year_group <- factor(d$year, levels = 2010:2014)
fit <- fit_micsurv(bounds ~ year_group + product_code + state, d,
                   count = n, dist = "loglogistic")
effects <- tidy_micsurv(fit)
effects[effects$term == "year_group2014",
        c("term", "fold_change", "conf.low", "conf.high", "log2_shift")]
}
\keyword{package}
