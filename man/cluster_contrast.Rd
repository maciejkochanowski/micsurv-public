\name{cluster_contrast}
\alias{cluster_contrast}
\title{Compare two MIC profiles and inspect the influence of each cluster}
\description{
Estimate the ratio of corresponding conditional MIC quantiles for a comparison
profile divided by a reference profile. Refit the AFT model after omitting
each observed cluster to show how individual clusters affect the ratio.
}
\section{When to use}{
Isolates come from a few laboratories, farms or sampling occasions and the interval of the ratio has to allow for that.
}
\usage{
cluster_contrast(model, profiles, contrast = c(1L, 2L), group = NULL,
                 uncertainty = "auto", conf.level = .95)
}
\arguments{
  \item{model}{A fitted \code{\link{fit_micsurv}} model. Supply observed
  cluster IDs at fitting time for cluster-based uncertainty and influence
  diagnostics. A fit with \code{n_boot = 0} is sufficient for the jackknife.}
  \item{profiles}{A data frame of predictor profiles using the same variables
  and factor levels as the fitted model. The two selected rows define the
  comparison.}
  \item{contrast}{Two distinct row indices in \code{profiles}. The first
  selects the reference profile and the second selects the comparison profile.}
  \item{group}{Optional name of a fitted predictor column also present in
  \code{profiles}. Count independent clusters observed at each of its two
  selected values and in both. By default the function uses the sole differing
  categorical or binary predictor when unambiguous. Counts are missing when
  the group is ambiguous or cluster IDs are unavailable.}
  \item{uncertainty}{One or more distinct methods. \code{"auto"} alone selects
  \code{"cluster_cr2"} when the fit has cluster IDs and no refits,
  \code{"cluster_bootstrap"} when it has cluster IDs and refits
  (\code{n_boot} above zero), and \code{"model"} otherwise. When all rows have
  one ID, for example one laboratory, isolates are the units: \code{"auto"} gives
  the interval of the model, and the printed result says so. Explicit choices are \code{"cluster_bootstrap"},
  \code{"cluster_jackknife_t"}, \code{"cluster_sandwich"},
  \code{"cluster_cr2"}, and \code{"model"}.
  The sandwich method is the cluster-robust covariance of
  \code{\link{mic_cluster_vcov}} with \code{t(G-1)} limits; it is consistent as
  the number of clusters grows and downward biased with few clusters.
  \code{"cluster_cr2"} is the bias-reduced form of the same covariance with
  Satterthwaite degrees of freedom, reported in \code{df}; in an unbalanced
  design those degrees of freedom fall well below \code{G-1} and its interval
  is the wider one. The degrees of freedom allow the contrast to vary between
  clusters, for example a change that is larger in some laboratories than in
  others: the variance of that variation is estimated from the cluster
  contributions and lowers \code{df} below \code{df_working}, the degrees of
  freedom under the working model alone; \code{df} is never above
  \code{df_working}, and with no such variation the two are equal. The model method uses a
  model-based Wald interval and assumes independent observations.}
  \item{conf.level}{A single finite confidence level strictly between 0 and 1.}
}
\details{
\code{n_reference_profile} and \code{n_comparison_profile} count the retained observations with exactly matching design row and offset, weighted by frequencies. \code{held_fixed} names unchanged profile predictors. \code{profile_support} is \code{both_observed}, \code{reference_model_only}, \code{comparison_model_only} or \code{both_model_only}. These describe exact matches. Continuous predictors can have no exact matches even when an estimate interpolates between observed values. All analysis rows may inform the adjusted contrast. Cluster counts by group have a separate meaning.

The log ratio is the difference of the two AFT linear predictors, including
offsets. Because the model has a common scale, this ratio is the same at each
conditional MIC quantile. The group label describes observed support. In an
adjusted model the selected rows of \code{profiles} determine the contrast.

Each deletion removes an entire independent cluster and preserves frequency
counts, offsets and the fitted design coding on the remaining analysis rows.
If a nuisance level disappears, an independent set of columns is used after
checking that the contrast remains estimable. For instance, dropping all of a
third group can leave the contrast between the other two groups estimable.

The percentile bootstrap uses the joint coefficient draws stored in the
model and therefore needs positive \code{n_boot}. Its reported number of
successful refits is the number of complete full-design draws. It returns a
partial-refit status when only a subset of draws was usable and the bootstrap
interval could be calculated.

For \eqn{G} independent clusters, let \eqn{b_g} be the natural-log contrast
after deleting cluster \eqn{g}, and \eqn{\bar b} the mean of these deletion
estimates. The jackknife variance is
\eqn{(G-1)\sum_g(b_g-\bar b)^2/G}. Limits on the natural-log scale are
centred on the full-data contrast using the square root of this variance and
a Student t critical value with \eqn{G-1} degrees of freedom. This
small-sample approximation requires independent replication and a finite
estimate after every deletion. Effectively constant deletion estimates give
unavailable limits. Coverage depends on the number, balance and overlap of
the independent clusters.

In the paired log-normal simulations at a shift of 0.5 twofold dilutions,
four laboratories each measuring both groups yielded 2,200 percentile
intervals in 2,200 studies. Of these nominal 95\% intervals, 1,754 covered
the true ratio (79.7\%). With eight laboratories and the rarer group
present in one or two of them, jackknife intervals were available in
2,447 of 4,800 studies (51.0\%). Of the returned intervals, 2,263 covered
the true ratio (92.5\%), or 47.1\% of all studies. These frequencies refer
to the specified simulation designs. The full scenario results are in
\code{system.file("extdata", "cluster_ci_validation.csv", package="micsurv")}.
}
\value{
A list with four data frames and \code{plate_bounds}, the range of the ratio of
medians that the readings allow without the model, which
\code{\link{mic_identification_report}} reads (\code{NULL} when it cannot be read).
\code{words} and \code{unit} name the two groups and the column of the units for
the print, which gives the ratio, the same number in twofold dilutions, the
interval and the number of units in sentences. \code{group_words} names the groups
in which the units were counted, without the predictors held equal.
\describe{
  \item{\code{table}}{One row per requested uncertainty method, retaining the
  reference and comparison indices and labels. \code{reference_short} and
  \code{comparison_short} name the two profiles by the predictors that differ
  between them; they equal the full labels when the model has an interaction
  between those predictors and the ones held fixed, because the ratio then
  belongs to the level given. \code{estimate} is the natural-log
  contrast and \code{std.error} its standard error. \code{ratio} and
  \code{fold_change} are the exponentiated contrast, with \code{conf.low} and
  \code{conf.high} on the ratio scale. \code{log2_shift}, \code{log2.low} and
  \code{log2.high} give the corresponding shift and limits in units of twofold
  dilutions. \code{df} is reported for an available jackknife t or
  cluster-robust interval.

  \code{fixed_by_plate} is \code{FALSE} when the tested concentrations do not fix
  the ratio, by the rule of \code{\link{mic_identification_report}}, and
  \code{plate_note} then says so in a sentence. It is missing when the two
  profiles cannot be looked up among the readings, as for a trend along a number
  or a group without isolates, and the print says that this was not checked.

  \code{n_clusters}, \code{n_reference_clusters}, \code{n_comparison_clusters}
  and \code{n_shared_clusters} count actual clusters in the analysis set.
  The three group counts use observed values of the specified or inferred
  group predictor. \code{group_count_note} explains missing group counts.
  \code{n_contributing}, \code{n_essential} and \code{max_design_share}
  summarize replication of the specified design contrast. \code{n_requested}
  and \code{n_successful} refer to the selected resampling method.

  \code{conf.level} is the nominal confidence level. \code{status} describes
  interval availability and \code{ci_note} gives a short interpretation for
  that row. The note highlights four or fewer contributing clusters, or a
  group present in at most two clusters. These are reporting cues drawn
  from the simulation designs. They do not determine whether an interval is
  computed or certify coverage in larger samples. Cluster IDs should represent
  independent sampling units.

  \code{deletions_ok}, \code{deletions_failed}, \code{min_deletion_ratio} and
  \code{max_deletion_ratio} summarize the deletion fits. Deletion ranges
  are descriptive, distinct from confidence limits. \code{max_abs_change_log2}
  measures the largest absolute change from the full-data fit in twofold
  dilutions. \code{largest_change_log2} and \code{ratio_after_largest} give
  the corresponding signed change and deletion ratio. Opposing directions
  in a tie make these single-valued summaries missing. All tied IDs and
  their before-and-after values appear in \code{largest_influence_clusters}
  and \code{largest_influence_details}. \code{direction_changes} counts
  strict reversals across ratio one among successful deletions.}
  \item{\code{deletions}}{One row per original cluster with its ID, deletion
  estimate, ratio, shift, signed changes on the natural-log and log2 scales,
  direction-change flag, largest-influence flag, status and reason. Missing
  estimates retain their row. A deletion can be \code{ok}, \code{nonestimable},
  \code{unbounded_location}, \code{scale_boundary}, \code{scale_unresolved}
  or \code{fit_failed}. \code{n_omitted} counts all removed observations
  using their frequencies. \code{shared} indicates whether the deleted
  cluster was in both selected groups, or is missing for ambiguous groups.
  Without cluster IDs the table has zero rows.}
  \item{\code{failures}}{Every failed cluster deletion and failed bootstrap
  draw stored in the model, with the corresponding cluster or replicate
  number and the fitting error.}
  \item{\code{influence}}{Rows from \code{deletions} tied for the largest
  absolute change in log ratio, with \code{full_ratio} for comparison.
  Ties and directions near ratio one use square-root machine precision.
  When all deletions fail this table has zero rows.}
}
The method-specific \code{status} and \code{reason} explain missing limits.
Examples include \code{no_cluster_id}, \code{unreplicated},
\code{too_few_refits}, \code{deletion_failed} and \code{degenerate_draws}. The
last one also marks the sandwich and CR2 methods when all clusters have the same
readings: there is then no variation between clusters to measure.
The full-data estimate remains in the table when a method cannot return an
interval.
}
\examples{
d <- expand.grid(lab = 1:4, group = c("A", "B"), k = 0:3)
d$mic <- 2^(d$k + c(-1, 0, 1, 2)[d$lab] * (d$group == "B"))
fit <- fit_micsurv(mic_to_interval(mic, dilution_factor = 2) ~ group,
                   d, dist = "lognormal", cluster = lab)
profiles <- data.frame(group = c("A", "B"))
cluster_contrast(fit, profiles)
z <- cluster_contrast(fit, profiles, uncertainty = "cluster_jackknife_t")
z$table[, c("ratio", "conf.low", "conf.high", "n_clusters", "status", "ci_note")]
z$influence[, c("cluster", "full_ratio", "ratio", "change_log2")]
}
\seealso{\code{\link{fit_micsurv}}, \code{\link{compare_micsurv_dist}},
\code{\link{tidy_micsurv}}}
\keyword{models}
\section{Support for the reported comparison}{
A cluster whose deletion allows the requested log ratio to diverge is identified in
\code{pivotal_clusters}. Both cluster methods retain the full-data point estimate
and withhold its standard error and interval with status \code{cluster_dependent_location}.
The percentile interval excludes no such deletion by conditioning on successful refits.

The fields \code{reference_predictor_support} and \code{comparison_predictor_support}
describe the original numeric predictor coordinates within the matching categorical
stratum. The corresponding \code{*_predictor_ranges} give observed minima and maxima
after omission and positive-frequency filtering. Exact coordinates are \code{observed}.
Unseen coordinates inside the joint convex hull are \code{interpolation} and those
outside it are \code{extrapolation}. A missing stratum is \code{unobserved_stratum}.
Unsupported inputs or numerically inconclusive geometry give \code{unavailable} or
\code{unresolved}. These flags describe geometry. Sparse interiors still warrant review.
}
