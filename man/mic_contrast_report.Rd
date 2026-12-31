\name{mic_contrast_report}
\alias{mic_contrast_report}
\alias{print.mic_contrast_report}
\alias{plot.mic_contrast_report}
\title{Report an adjusted comparison of laboratory MIC readings}
\description{Compare two covariate profiles for one organism and antibiotic. The AFT ratio divides the modelled median in the second profile by that in the first. All three common-scale families use the same observations.}
\section{When to use}{
You want an adjusted comparison laid out for a table, with its checks.
}
\usage{
mic_contrast_report(imported, formula, profiles, organism, antibiotic,
    dist = c("loglogistic", "lognormal", "weibull"), uncertainty = "auto",
    cluster = NULL, count = imported$count_column, n_boot = 0L,
    seed = NULL, conf.level = .95, exclude = NULL,
    organism_col = NULL, antibiotic_col = NULL, single_pair = FALSE,
    median_breaks_log2 = NULL)
\method{print}{mic_contrast_report}(x, ...)
\method{plot}{mic_contrast_report}(x, ...)
}
\arguments{
\item{imported}{Result of \code{import_mic_table()} for one organism and drug.}
\item{formula}{Two-sided formula with response \code{bounds} and explicit predictors.}
\item{profiles}{Two rows containing the formula predictors. Row one is the denominator.}
\item{organism, antibiotic}{Source values selecting the analysis pair. Comparison uses case-sensitive codes after trimming outer whitespace.}
\item{dist}{Primary AFT family, selected before inspecting results.}
\item{uncertainty}{One or more of \code{"model"}, \code{"cluster_bootstrap"}, \code{"cluster_jackknife_t"} and \code{"cluster_cr2"}. Default \code{"auto"} selects the CR2 interval with a cluster column, the percentile bootstrap when \code{n_boot} asks for refits as well, and model-based intervals without a cluster column. When all isolates come from one cluster, isolates are the units and the report says so. Naming \code{"cluster_bootstrap"} requires \code{n_boot}.}
\item{cluster, count}{Optional column names. Counts default to the frequency column recorded at import. Older import objects require specifying that column.}
\item{n_boot, seed}{Number of whole-cluster draws and optional common random seed.}
\item{conf.level}{Confidence level.}
\item{exclude}{Optional named character vector of documented reasons, named by original row number. All remaining import issues must be resolved.}
\item{organism_col, antibiotic_col}{Source column names. The report recognizes unambiguous conventional names such as organism, organism_code, antibiotic, drug and drug_source. The source drug column recorded at import is the default for this report. Reimport a saved boundary if the source drug cannot be verified. Empty source codes are excluded and recorded.}
\item{median_breaks_log2}{Optional numeric vector or named list of vectors of fixed hazard boundaries on the log2 scale for \code{\link{mic_median_sensitivity}}. Requests a side-by-side comparison of both estimators with labelled methods, status and confidence limits.}
\item{single_pair}{Explicitly confirm that any dimension with no mapped source column has already been selected. An available mapped column is always checked.}
\item{x}{A contrast report.}
\item{...}{Additional arguments to the printed table or the plot.}
}
\value{The \code{sample_quantile_ratios} give empirical bounds from ordered endpoints separately from Turnbull solution cells. The design component stores the declared grids and predictor, count and cluster metadata used by \code{\link{mic_panel_audit}} and \code{\link{mic_shift_bounds}}. The compact publication table also displays the model MIC90 and its confidence limits beside each exact-profile Turnbull cell in mg/L, and summarises the AFT family ratios and finite intervals that include one. Printing the report starts with the ratio in sentences, says when the plate does not fix it (\code{fixed_by_plate} and \code{plate_note} in \code{table}) and when a fitted MIC50 or MIC90 lies outside the tested range, and then lists the MIC50 and MIC90 of both groups for each requested method, beside the values from the MICs alone. A Turnbull cell describes dilution resolution and remains available from matching observations when the AFT fit fails. A list. \code{publication} is the short publication table. \code{panel_comparison} gives counts by comparison group, laboratory, method, version and actual concentrations across the retained cohort. For a single differing predictor it includes all represented adjustment strata. For joint changes it uses the two specified profiles. \code{analysis_data} holds the reviewed records for custom analyses. \code{median_comparison} and \code{median_sensitivity} are included when requested. \code{cohort_flow} gives source, selected, analysis and fitted counts in rows and frequency-weighted readings. \code{row_audit} records each original row, source labels, count, selection and decision. \code{table} contains one exportable row per requested interval method, with contrasts, joint predictor and panel support, exact-profile observations, cluster counts, and uncertainty notes. \code{families} and \code{family_quantiles} report sensitivity. \code{quantiles} contains the primary family's MIC50/MIC90, model estimates and empirical cells. \code{empirical_ratios} contains descriptive ratio ranges from the Turnbull cells at each probability. \code{deletions}, \code{bootstrap_failures}, \code{analysis_rows}, \code{import_problems} and \code{exclusions} document the cohort and refits. \code{comparison} holds the fitted comparison object.}
\details{Identity resolution occurs after organism and drug selection. Reimport of the same stable measurement key with identical analytical inputs keeps one copy. Conflicts stop analysis. A primary result must be chosen by a documented rule independent of its MIC. Isolate IDs are incompatible with frequency rows representing several measurements. Without reliable keys the number of unique isolates is unknown. A reviewer's explicit exclusion applies to every copy of a keyed measurement. The raw input remains available in the import object. The ratio assumes that both conditional MIC distributions differ by a single multiplier. Each empirical cell (L,R] identifies a sample quantile on the tested grid. Its endpoints are distinct from confidence limits. For each probability the descriptive multiplier range runs from the comparison lower endpoint divided by the reference upper endpoint to the comparison upper endpoint divided by the reference lower endpoint. Zero and infinity denote open limits. Profile matching uses the fitted design and offset. The descriptive screen requires at least 20 matching observations and, when identifiers are supplied, four clusters in each profile. Sample variability and censoring limit sensitivity. Overlap cannot establish a common population shift. The figure displays the empirical ranges and the primary AFT multiplier.}
\section{Exact-profile median evidence}{
For clustered reports, \code{profile_median_set} compares the two raw covariate profiles after cohort selection and primary-test reconciliation. It targets the median of an isolate drawn after choosing a cluster with equal probability within each profile. Informative cluster sizes can make this target differ from the isolate-weighted regression target. Clusters must be independent, with readings representative within each profile. Matching uses the supplied predictor values, including inputs to transformations and offsets. For each tested concentration, whole-cluster fractions certainly above or below the threshold enter fixed one-sided bounded-mean tests. Bonferroni allocation over four directions permits shared clusters across profiles. Endpoints zero and infinity denote open limits. Finite-sample coverage applies to the whole procedure, including open sets. See the worked example in the README.}
\seealso{\code{\link{mic_scale_sensitivity}} for conditional and standardized
quantile comparisons under two assumptions about spread,
\code{\link{import_mic_table}}, \code{\link{cluster_contrast}}, \code{\link{mic_quantile_report}}}
\examples{
d <- expand.grid(lab = sprintf("L\%02d", 1:6), year = c(0, 2, 4),
                 host = c("dog", "cat"), k = 1:4)
d$mic <- as.character(2^(d$k - 3 + (d$host == "cat") + (d$year == 4) +
                         (d$lab == "L03")))
d$plate <- "G"
tab <- import_mic_table(d, list(G = 2^(-4:4)), "mic", "plate",
                        default_unit = "mg/L")
mic_contrast_report(tab, bounds ~ year + host,
                    data.frame(year = c(0, 4), host = "dog"),
                    organism = "S. pseudintermedius", antibiotic = "erythromycin",
                    single_pair = TRUE)
}
