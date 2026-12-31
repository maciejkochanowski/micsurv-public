\name{compare_micsurv_dist}
\alias{compare_micsurv_dist}
\alias{plot.micsurv_comparison}
\title{Compare three AFT distributions on the same laboratory observations}
\description{Compare log-logistic, log-normal and Weibull models using a shared model frame, frequencies, profile contrast and panel ranges.}
\section{When to use}{
You want to see whether the result depends on the distribution assumed for the MICs.
}
\usage{
compare_micsurv_dist(formula, data, profiles, contrast = c(1L, 2L),
                     count = NULL, by = NULL, cluster = NULL, n_boot = 0L,
                     seed = NULL, na.action = stats::na.fail, conf.level = .95)
\method{plot}{micsurv_comparison}(x, ...)
}
\arguments{
\item{x}{A result from \code{compare_micsurv_dist}.}
\item{...}{Graphical arguments passed to the base plot.}
\item{formula,data}{As for \code{\link{fit_micsurv}}.}
\item{profiles}{Data frame of predictor profiles including any offset variables.}
\item{contrast}{Two distinct profile indices. The reported ratio is the conditional MIC for the second divided by that for the first. The default compares profile 2 to profile 1.}
\item{count}{Optional frequency column (name or bare column) or numeric vector of integer observation counts. Zero-frequency rows are omitted.}
\item{by}{Optional group column name or grouping vector for the Turnbull diagnostic. Default pools all retained observations.}
\item{cluster,n_boot,seed}{Cluster IDs, number of whole-cluster resamples and seed as for \code{fit_micsurv}. Each family uses the same resampling seed. A positive replicate count requires IDs. With IDs and \code{n_boot = 0} the intervals are the CR2 ones, which count the clusters as units and need no refits. One ID for all rows counts as none.}
\item{na.action}{Missing-value handling for the common model frame.}
\item{conf.level}{Confidence level for the contrast and conditional MIC quantiles.}
}
\value{A list with \code{table}, one row per family and profile. It reports observation and cell counts, AIC, BIC, the MIC ratio and interval for the selected contrast, MIC50 and MIC90 with intervals in mg/L, reference ranges, flags for extrapolation of points and intervals, and the fraction of documented panels spanning each point. Uncertainty methods, statuses and reasons accompany the estimates. The Turnbull columns report the greatest absolute survival difference over all examined groups and observed finite endpoints, and convergence in all groups. Failed families retain their rows, reasons and missing estimates. The result also contains \code{profiles}, \code{analysis_rows}, \code{frequency}, named \code{models} and \code{diagnostics} for inspection. The two entries in \code{contrast_rows} index the reference and comparison observations within the retained cohort. In \code{table}, \code{fixed_by_plate} is \code{FALSE} when the tested concentrations do not fix the ratio, by the rule of \code{\link{mic_identification_report}} applied to \code{plate_bounds}, and \code{plate_note} then says so; it is missing when the two profiles are no two groups of isolates, as for a trend along a number. Printing the result gives the ratio with its interval in sentences, the range over the three distributions, and the MIC50 and MIC90 of both groups.}
\details{The comparison plot returns its family rows invisibly. A label marks a family without a finite ratio. A strictly improving location direction produces \code{unbounded_contrast} for an affected comparison. A contrast invariant along all such directions is marked \code{no_finite_joint_fit}; estimates are withheld for the failed joint fit. Other failed fits retain their reason. The table carries the same exact profile support columns as \code{\link{cluster_contrast}}.

For multiple panel ranges, the overall range and the individual coverage fraction can differ. The diagnostic is descriptive. Model-based intervals assume independent observations. Counted cells preserve their original cluster IDs whenever supplied. Read the \code{cluster_status} column to determine whether the input supplies IDs.

For the ratio, \code{conf.level} records the nominal level and
\code{ratio_ci_note} explains the interval alongside \code{ratio_status}.
\code{n_clusters} counts the supplied cluster IDs. Reference, comparison
and shared group counts are reported for a single identifiable group
predictor. \code{ratio_n_contributing} counts the clusters contributing to
the design contrast.}
\seealso{For a prespecified family, pass its fitted entry from \code{models}
and the two profiles to \code{\link{mic_scale_sensitivity}} to compare
common and group-specific scales. Relative AIC alone does not establish
that any family adequately describes the observations.}
\examples{
d <- data.frame(group = rep(c("A","B"), each = 5),
                m = rep(c("<=0.5","1","2","4",">4"), 2),
                n = c(2,5,8,3,1, 1,4,7,5,2))
d$b <- mic_to_interval(d$m, panel = c(.5,1,2,4))
r <- compare_micsurv_dist(b ~ group, d, data.frame(group = c("A","B")), count = n)
r$table[c("family","profile_label","ratio","MIC90","MIC90_extrapolated")]
}

\section{Covariate support}{
\code{predictor_support} describes interpolation and extrapolation within the
categorical stratum, using retained numeric predictors in their original units.
\code{predictor_ranges} gives their observed ranges. See
\code{\link{cluster_contrast}} for definitions. The dilution-panel flags describe
the concentration axis separately.
}
