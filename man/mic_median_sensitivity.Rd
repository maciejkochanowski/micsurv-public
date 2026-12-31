\name{mic_median_sensitivity}
\alias{mic_median_sensitivity}
\title{Sensitivity analysis of an adjusted conditional median MIC ratio}
\description{Fit the interval-censored quantile regression of Frumento using the independently maintained ctqr and pch packages, which have to be installed separately. Without them \code{\link{mic_quantile_bound_ci}} gives the range that the readings allow for each MIC50 and for their ratio, with resampling limits and no assumed distribution. The two profiles, covariate design, dilution endpoints, frequency counts and cluster IDs are taken from the supplied contrast report.}
\section{When to use}{
You want a second estimate of the ratio of medians that assumes no distribution, and a warning when the median is an unsteady summary.
}
\usage{mic_median_sensitivity(report, breaks_log2, conf.level=NULL,
    uncertainty=c("cluster_bootstrap","cluster_jackknife_t"), n_boot=999L, seed=1L)}
\arguments{
\item{report}{A report from \code{\link{mic_contrast_report}}.}
\item{breaks_log2}{Boundaries of the concentration steps within which the auxiliary distribution of the MICs is held simple: at least three increasing numbers, the log2 of concentrations in mg/L, chosen from the plate and not from the results. For a plate from 0.25 to 4 mg/L, \code{log2(c(0.25, 0.5, 1, 2, 4))} or \code{-2:2}. The first must not lie above the lowest finite limit of the MICs and the last not below the highest; known offsets are subtracted first. In statistical terms these are the hazard boundaries of the nuisance conditional distribution. Supply a vector for one grid, or a list of vectors with distinct nonempty names to compare several grids.}
\item{conf.level}{Confidence level. By default use the level of the original report.}
\item{uncertainty}{How the interval is obtained. \code{"cluster_bootstrap"} (default) draws whole independent units (farms, laboratories) with replacement, refits both stages in each draw and takes percentile limits. \code{"cluster_jackknife_t"} is the delete-one-unit interval of earlier versions. A median of dilution readings moves in steps of a dilution when a unit is left out, so the delete-one variance of a median is unreliable and can give limits many orders of magnitude apart; it is kept for comparison with earlier results.}
\item{n_boot}{Number of resamples of whole units, at least 99.}
\item{seed}{Nonnegative integer for the resampling, or \code{NULL} for the current stream. With a seed the caller's random state is restored on exit.}
}
\value{A list with the median regression table, whole-unit deletion estimates, hazard boundaries and package versions. The ratio divides the comparison median by the reference median. An available point estimate is retained when a cluster interval is unavailable. With several grids, \code{table} and \code{deletions} identify each grid by name in \code{grid}.}
\details{The table gives the ratio with its interval, the number of resamples requested and fitted, and \code{deletion_low} and \code{deletion_high}: the smallest and largest ratio obtained when one unit is left out, which shows how far a single farm or laboratory moves the median. \code{median_stable} is \code{FALSE} when that range exceeds one dilution; this happens when the median of a group lies between two populations, and the \code{reason} then recommends the share of isolates above a concentration as the steadier summary. A draw that loses one of the two groups or fails to fit is left out of the limits; if fewer than 90 percent of the draws fit, no interval is returned (\code{bootstrap_failed}). In a simulation with 60 farms and readings on a twofold plate (150 replicates, Additional file 2 of the accompanying article), the nominal 95 percent bootstrap interval contained the true ratio in 142 replicates when each period held one population and in 136 when the two medians lay in different populations; the delete-one interval contained it in 138 and 131, and in the second setting its limits reached thirteen orders of magnitude apart. In the 24-herd stress benchmark with changing panels, technical retests and a rare host-period cell, nominal 95 percent intervals from both estimators undercovered even among returned intervals. Inspect exact-profile cluster counts and uncertainty on every contrast. The median has its own regression equation. Results still depend on the nuisance distribution and the linear conditional median specification. Choose boundaries using the measurement design before assessing results. A delete-one-cluster jackknife with a t critical value refits both stages for every supplied grid. Each interval describes its own prespecified grid. Reporting the most favorable result across grids would invalidate its nominal uncertainty. A missing ID, insufficient replication, failed deletion or degenerate variance withholds the cluster CI. Use individual measurement records. If a positive frequency exceeds one, the table reports individual_records_required. The external estimator uses the physical row count when handling open ends, and case weights can change its answer. The original AFT report continues to support frequency tables directly.}
\references{Frumento P. A quantile regression estimator for interval-censored data. The International Journal of Biostatistics, 19, 81--96. \doi{10.1515/ijb-2021-0063}.}
\seealso{\code{\link{mic_contrast_report}}, \code{\link{mic_quantile_bound_ci}}}
\examples{
if (requireNamespace("ctqr", quietly = TRUE) &&
    requireNamespace("pch", quietly = TRUE)) {
    set.seed(312)
    d <- data.frame(lab = rep(1:8, each = 32), period = rep(0:1, 128),
                    host = rep(rep(c("A", "B"), each = 2), 64), plate = "A")
    latent <- rnorm(nrow(d)) + .7 * d$period + .3 * (d$host == "B")
    d$mic <- ifelse(latent <= -2, "<=0.25",
                    ifelse(latent > 2, ">4", 2^ceiling(latent)))
    tab <- import_mic_table(d, list(A = 2^(-2:2)), "mic", "plate",
                            default_unit = "mg/L")
    report <- mic_contrast_report(tab, bounds ~ period + host,
        data.frame(period = 0:1, host = "A"), "S. pseudintermedius",
        "erythromycin", single_pair = TRUE, cluster = "lab",
        uncertainty = "cluster_jackknife_t")
    s <- mic_median_sensitivity(report, c(-2.5, -.5, 1.5, 2.5),
                                n_boot = 99L, seed = 5L)
    s$table[c("ratio", "conf.low", "conf.high", "status")]
}
}
