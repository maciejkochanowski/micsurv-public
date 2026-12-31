\name{mic_distribution_report}
\alias{mic_distribution_report}
\alias{print.mic_distribution_report}
\alias{plot.mic_distribution_report}
\alias{summary.mic_distribution_report}
\alias{print.summary.mic_distribution_report}
\title{Audited MIC distribution and conditional AFT report}
\description{Perform standardized distribution contrasts on reviewed laboratory records and optionally retain the existing conditional accelerated failure time analysis.}
\section{When to use}{
You want the distributions and the model for a comparison in one report.
}
\usage{
mic_distribution_report(imported, formula, profiles, organism, antibiotic,
    strata = NULL, thresholds = NULL, cluster = NULL,
    count = imported$count_column, weighting = c("isolate", "cluster"),
    standardize = c("pooled", "equal"), support = c("strict", "overlap"),
    conf.level = .95, probs = c(.5, .9), aft = TRUE,
    dist = c("loglogistic", "lognormal", "weibull"),
    uncertainty = if (is.null(cluster)) "model" else "cluster_jackknife_t",
    n_boot = 0L, seed = NULL, exclude = NULL, organism_col = NULL,
    antibiotic_col = NULL, single_pair = FALSE, median_breaks_log2 = NULL,
    adjustment = c("strata", "overlap"), adjustment_formula = NULL,
    inference = c("hoeffding", "adaptive", "pinelis", "count"),
       population_quantiles = NULL,
    threshold_weights = NULL, cdf_intersection = FALSE)
\method{print}{mic_distribution_report}(x, ...)
\method{summary}{mic_distribution_report}(object, ...)
\method{print}{summary.mic_distribution_report}(x, ...)
\method{plot}{mic_distribution_report}(x, type = c("contrast", "cdf", "exceedance"), ...)
}
\arguments{
\item{imported}{Result of \code{import_mic_table()}.}
\item{formula}{Two-sided formula with bounds as response and explicit predictor names.}
\item{profiles}{Two rows containing the formula predictors, differing in exactly one comparison variable. The other profile values are relevant only to AFT; MDC standardizes over observed strata.}
\item{organism, antibiotic}{Source codes for the selected pair.}
\item{strata}{Exact adjustment columns; NULL uses all formula variables except the comparison variable. Use character(0) for an unadjusted distribution contrast.}
\item{thresholds}{Prespecified concentrations in mg/L; NULL uses the union of documented panel grids in the comparison groups. Panel grids must be fixed by the design for inference.}
\item{cluster, count, weighting, standardize, support, conf.level, probs}{As in \code{mic_distribution_contrast()}. The count argument defaults to the import's frequency column.}
\item{adjustment, adjustment_formula, inference, population_quantiles, cdf_intersection}{As in \code{mic_distribution_contrast()}.}
\item{threshold_weights}{Prespecified numeric multiplicity weights or "panel" for fixed 80/20 allocation to wells shared by every comparison panel versus other wells (uniform if either set is empty). NULL is uniform.}
\item{object}{An audited distribution report for summary.}
\item{type}{Use "contrast" for comparison minus reference, "cdf" for the two cumulative distribution functions, or "exceedance" for their complements. The last two require joint CDF inference. Earlier development builds used "cdf" for the complement.}
\item{aft}{Whether to request the existing conditional AFT analysis.}
\item{dist, uncertainty, n_boot, seed, median_breaks_log2}{AFT options passed to \code{mic_contrast_report()}; the default is a model interval without clusters and a cluster jackknife interval with clusters. These options do not control the MDC bands.}
\item{exclude, organism_col, antibiotic_col, single_pair}{Cohort review options of \code{mic_contrast_report()}.}
\item{x}{An audited distribution report.}
\item{...}{Arguments passed to the MDC print or plot method.}
}
\details{
The same measurement identity and import review are used as in the AFT report, including primary-test selection and verification of documented boundary conventions. The source MIC value and its operator cannot define design variables; the operator mapping is checked
for imports storing outcome_fields. The analyst must also exclude derived copies of the outcome.
MDC requires common observed stratum support, independent units, and a fixed threshold set; see \code{mic_distribution_contrast()}. Review stops on unresolved import problems before either analysis. Repeated isolates require cluster IDs preserving each isolate. MDC is performed independently of AFT, and an unavailable AFT fit does not invalidate MDC. Conditional AFT profiles and standardized MDC are distinct estimands. Legacy calls retain the original AFT cohort. Overlap, adaptive, Pinelis, count or joint-quantile mode restricts the AFT fit to the retained MDC cohort and provides separate marginal AFT quantiles obtained by inverting each arm's fitted CDF mixture with exactly the MDC weights. Model-based marginal intervals use the implicit quantile gradient and fitted covariance; cluster jackknife or bootstrap intervals use whole-cluster refits with the target design fixed. All deletion fits must be estimable; bootstrap requires at least 100 complete refits. These model-based or approximate cluster intervals are pointwise and not included in the simultaneous MDC family. The conditional-profile estimates remain separately labelled. Both components retain actual analysis row IDs.
}
\section{Panel coverage and design checks}{
For each marginal AFT point estimate, reference_panel_mass and comparison_panel_mass
give the arm weight on panel ranges containing that estimate, inclusive of their boundaries.
The flag extrapolated means at least one estimate falls outside at least one retained panel
range with non-negligible weight. Unknown panel coverage is NA. A successful fit does
not certify panel support, and this diagnostic does not establish model adequacy.
The summary includes the actual threshold budget, effective independent units, shared
clusters and any AFT failure message. Review the row audit for exclusions before inference.
}
\value{List of class mic_distribution_report with distribution (MDC result including original source_rows), aft (existing report or NULL), aft_status, aft_message, row_audit, analysis_data and note. aft_marginal, aft_marginal_status and aft_marginal_message carry the aligned model estimates and uncertainty when requested. The \code{design} component retains the original terms, contrasts and factor levels for prediction checks, including when AFT fitting was disabled. The summary and plots distinguish model estimates, sample identification and population-conditional inference. AFT status ok means at least one reported finite point estimate; inspect the original AFT uncertainty status separately. The row audit records the MDC cohort; the AFT component retains its own audit.

The printed report starts with the changes that the limits show, in words, followed by the percentages of isolates above each concentration. The limits hold for all concentrations together and are therefore wide; \code{\link{mic_cutoff_scan}} is the test of whether the groups differ. The ratio of MIC50 is printed as calculated by the model, with the number of isolates the model used (those of further groups in the import included, unless the settings above restrict the cohort) and, when the plates do not reach both MIC50, with the note that it rests on the shape assumed for the model.}
\examples{
d <- data.frame(mic = c("1", "2", "4", ">4"),
    plate = "P", group = rep(c("A", "B"), each = 2))
a <- import_mic_table(d, list(P = c(1, 2, 4)), "mic", "plate",
                      default_unit = "mg/L")
r <- mic_distribution_report(a, bounds ~ group,
    data.frame(group = c("A", "B")), "E. coli", "Drug",
    single_pair = TRUE, aft = FALSE)
r$distribution$table
}
\seealso{\code{\link{mic_distribution_contrast}}, \code{\link{mic_contrast_report}}}
