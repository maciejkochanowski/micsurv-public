\name{mic_distribution_contrast}
\alias{mic_distribution_contrast}
\alias{print.mic_distribution_contrast}
\alias{plot.mic_distribution_contrast}
\title{Standardized contrasts of MIC exceedance distributions}
\description{Compare MIC exceedance probabilities at prespecified concentrations without fitting a common-shift model or substituting values for censored observations.}
\section{When to use}{
You want the size of the change in the percentage of isolates above each concentration, with limits that hold for all concentrations together. To test whether the groups differ use \code{\link{mic_cutoff_scan}}.
}
\usage{
mic_distribution_contrast(data, group, reference, comparison,
    thresholds, strata = NULL, cluster = NULL, count = NULL,
    weighting = c("isolate", "cluster"), standardize = c("pooled", "equal"),
    support = c("strict", "overlap"), conf.level = .95, probs = c(.5, .9),
    adjustment = c("strata", "overlap"), adjustment_formula = NULL,
    inference = c("hoeffding", "adaptive", "pinelis", "count", "cluster_bootstrap"),
       population_quantiles = NULL, n_boot = 999L, seed = NULL,
    threshold_weights = NULL, intervals = NULL, cdf_intersection = FALSE)
\method{print}{mic_distribution_contrast}(x, ...)
\method{plot}{mic_distribution_contrast}(x, ...)
}
\arguments{
\item{data}{Data frame with a bounds data frame as a column, one row per independent measurement or frequency cell. Use \code{mic_distribution_report()} for audited laboratory imports.}
\item{group}{Name of the comparison column.}
\item{reference, comparison}{Two distinct observed group values, in that order.}
\item{thresholds}{Distinct finite positive concentrations in mg/L. Prespecify the set from the study design, not from observed MIC outcomes.}
\item{strata}{Optional character vector of adjustment column names. Exact strata require replicated values; overlap adjustment permits continuous covariates without categorization.}
\item{cluster}{Optional column name for independent sampling-unit identifiers. Identical IDs across groups or strata refer to the same unit. Without this argument, or when all rows have one ID and equal isolate weights, every represented observation is assumed independent; the printed result says so.}
\item{count}{Optional frequency column name. Counts must be nonnegative integers. With clusters, each frequency cell belongs to one cluster.}
\item{weighting}{Equal isolate weight within each group-stratum, or equal cluster weight within each group-stratum with isolate weight within cluster.}
\item{standardize}{Common pooled target weighted by isolate counts or cluster-stratum memberships, respectively, or equal weight for each supported stratum.}
\item{support}{Require every observed stratum in both groups (strict), or explicitly restrict to the common support (overlap).}
\item{conf.level}{Simultaneous confidence level, strictly between zero and one.}
\item{probs}{Distinct quantile probabilities strictly between zero and one.}
\item{adjustment}{Exact stratification (legacy default), or outcome-blind logistic overlap weighting.}
\item{adjustment_formula}{Optional one-sided formula with an intercept and prespecified covariate transformations, for overlap adjustment only. Must use the specified adjustment variables; with NULL strata the formula supplies them. The default uses additive terms.}
\item{inference}{Prespecify bounded-difference bands, a fixed mixture of e-values, a design bound based on Pinelis, equal-weight count inversion, or a studentized cluster bootstrap. See below for restrictions on the count method and on the bootstrap band.}
\item{n_boot, seed}{Number of whole-cluster draws for \code{inference=\"cluster_bootstrap\"} and an optional common random seed.}
\item{population_quantiles}{Request joint group CDF bands and their quantile inversion. NULL requests these bands for all methods except the default Hoeffding calculation and the cluster bootstrap.}
\item{threshold_weights}{Optional positive numeric multiplicity weights, aligned with the supplied thresholds before sorting. The default allocates uniformly. Fix these using the study design, before examining MIC outcomes.}
\item{intervals}{Optional data frame with finite positive \code{left} and \code{right} endpoints in mg/L for prespecified (left,right] intervals. Duplicate pairs are removed.}
\item{cdf_intersection}{If TRUE, intersect direct contrast limits with consequences of both simultaneously covered group CDFs. Requires \code{population_quantiles=TRUE}.}
\item{x}{A MIC distribution contrast.}
\item{...}{Arguments passed to print or the initial plot.}
}
\details{
At concentration c, the observed indicator that L is at least c bounds the latent MIC exceedance indicator from below; the indicator that U exceeds c bounds it from above. Apply the same nonnegative standardization weights to both indicators. The difference of the comparison lower and reference upper endpoints and the difference of the comparison upper and reference lower endpoints are sharp sample-compatible contrast limits at each threshold (not simultaneous feasible combinations of all pointwise limits).

For a requested (a,b], the interval (L,U] is certainly inside if L is
at least a and U is at most b. Membership is possible if U exceeds a and
L is below b. The same weights and independent units give simultaneous
limits for the direct difference in membership probabilities.
For K thresholds and M intervals each interval receives 1/(K+M) of the
contrast budget, with K/(K+M) allocated across thresholds in the original
proportions. The CDF budget is unchanged. The \code{intervals} table gives
sample bounds for each group and the difference, the number of ambiguous
observations, simultaneous limits and direction. The intervals can overlap.

With exact strata, both groups use identical stratum weights. With overlap weighting, the base weights are counts or equal cluster-membership weights within each arm. Fit a logistic model for the comparison-group indicator using only covariates and base weights. Reference observations receive their fitted comparison probability times their base weight; comparison observations receive its complement times the base weight. Normalize independently in each arm. Reject unsupported joint categorical cells and marginal numeric ranges within each cell under strict support; overlap support explicitly removes these rows. Report fitted score ranges, raw and fitted-term standardized mean differences, effective independent-unit counts and maximum weights. Nonconverged or separated models stop; no outcome-based selection is used. Balance of fitted means does not establish equality of the entire covariate distribution.

The inferential target is the difference of expected latent exceedance indicators for the two fixed weighted arm-specific designs, conditional on the full group, covariate, count and cluster design. In overlap mode it is not an unconditional population overlap estimand, and the two weighted empirical covariate distributions need not be identical. It is not necessarily a causal effect or an unconditional superpopulation contrast. Panel assignment and the threshold grid must not be selected using the outcomes; independent sampling units and valid measurement intervals are required. No independent censoring assumption is needed for the bounds.

For each independent unit j, let a_j be the sum of its absolute row weights across both arms and all strata. For unclustered frequency cells each observation has weight equal to its row weight divided by its count. A bounded-difference inequality, with Bonferroni allocation over both directions and all K thresholds, adds the margin sqrt(sum(a_j^2) * log(2*K/(1-conf.level))/2) to the sample upper bound and subtracts it from the sample lower bound. Clip to [-1,1]. These simultaneous confidence bands are conservative, including when a cluster occurs in both groups. They target fixed-design expectations, not uncertainty in the empirical standardization weights. A result is directional only when the simultaneous band excludes zero. Sampling with few or highly unequal independent units may yield wide intervals; the method does not invent precision.

For \code{inference="pinelis"}, let V be the sum of squared unit range widths
and eta the one-sided error allocation. Use the smaller of the original
margin and
\eqn{\sqrt{V}(t + [E\{(Z-t)_+^5\}/\eta]^{1/5})/2}
over a fixed grid of t from -4 to 7 by 1/16, with standard normal Z.
The comparison follows from Pinelis (2006). It requires no normality
assumption on MIC. A table of upper moment bounds generated by rational
arithmetic and an outward check on the fifth root protect the calculation.
For allocations below 1e-12 use the original margin.

For \code{inference="count"}, both groups must have the same size N
and equal weights 1/N per independent observation. The implementation
requires exact strata with equal arm totals in every retained stratum,
no cluster column and N at most one billion. Equal-stratum standardization
also requires equal retained stratum sizes. Otherwise the design bound
from Pinelis is used and the method label records this fallback.
Combine comparison events with reference non-events. The resulting k
successes in m = 2N independent indicators need not have identical
success probabilities. A one-sided lower bound on their average probability
is the smaller of (k-1)/m and the eta quantile of Beta(k,m-k+1),
with zero for k=0. The cap enforces the condition for the binomial upper
tail comparison of Hoeffding (1956). Map the result back by doubling it
and subtracting one. The opposite endpoint uses complementation.
The per-group calculation uses m=N. The count and design bounds each
induce upper tails of the same count for a fixed one-sided null. These
tails are nested, allowing the tighter bound after numerical safeguards.
Use extreme compatible counts for uncertain membership.

For \code{cdf_intersection=TRUE} only consequences of the same joint
confidence family enter the intersection. For group CDF bounds L and U
tightened by monotonicity, the probability of (a,b] lies between
max(0,L(b)-U(a)) and U(b)-L(a). Subtract opposite endpoints across groups.
Intervals lacking either CDF threshold keep their direct limits. An empty
intersection returns the direct limits with a warning. A full linear program
using other constraints may give tighter projections.

The adaptive alternative uses a fixed mixture of positive e-values. For independent unit j, let its lower-bound score Y_j be in [-A_j,C_j], where A_j and C_j are its unsigned weights in the two arms. For center b_j=q(C_j-A_j) and a positive stake lambda smaller than the inverse maximum possible negative centered score, the product of factors 1+lambda*(Y_j-b_j), multiplied by exp(-lambda*(delta-sum(b_j))), has expectation at most one under the null that the expected score sum is at most delta. Independence is conditional on the full fixed design; the score variables need not be identically distributed. Invert a fixed mixture of these e-values for each one-sided bound. The same calculation with one arm's weights set to zero supplies group bands. No choice of the narrower inference method is made after seeing outcomes.

For \code{inference="cluster_bootstrap"} each draw resamples whole clusters
with replacement and rebuilds the design weights from the resampled readings,
because the target is defined by the observed design; a cluster drawn twice
enters as two units. For the 2k endpoint statistics, a lower and an upper
endpoint at each of k thresholds, the critical value is the conf.level quantile
of the largest standardized deviation max_j |b*_j - b_j| / se_j over draws, or
a Bonferroni-adjusted t(G-1) quantile over the informative components when that
is larger, so one critical value covers every threshold simultaneously. The t
floor is a small-sample safeguard: with ten clusters the bootstrap quantile
alone covered 86.5 per cent of simultaneous targets at a nominal 95 per cent in
the package's own simulation, while the floor restores the nominal level and
still leaves the band several times narrower than the bounded-difference bands.
The object records both critical values. Studentizing matters
because endpoint variances differ by an order of magnitude between a threshold
in the body of the distribution and one in its tail. A threshold whose draws
show no spread carries no bootstrap information: it keeps the distribution-free
Pinelis bound, the table column band_source records which rule produced each
row, and the error budget is then split in half between the two parts. The band
covers the exceedance contrasts only, so population_quantiles, cdf_intersection
and interval contrasts are not available with it. Coverage is asymptotic in the
number of clusters, unlike the bounded-difference methods, which hold in finite
samples.

If population_quantiles is TRUE, half the familywise error budget is assigned to direct contrasts and half to both CDFs jointly, divided over thresholds and directions. Invert the monotonically tightened CDF bounds on the supplied grid; limits remain zero or Inf when not bounded by the data. The resulting quantiles and ratios are jointly covered for the fixed-design conditional expected CDF mixtures. They do not account for random design or propensity-model uncertainty in an unconditional superpopulation target.

The separate sample quantiles remain inverse weighted empirical CDF bounds, not population confidence intervals. The reported identification interval is in mg/L and weighted numerical calculations use double precision. For descriptive quantiles select the first normalized cumulative mass at least as large as the requested probability.
The frequency column must be distinct from group, strata and cluster. The caller must ensure
that all design variables and transformations are independent of the recorded outcomes.
}
\section{Adaptive resolution}{
The nonnegative e-value mixture uses five design centres (0, 0.1, 0.5,
0.9 and 1) and seven stake fractions (0.02, 0.05, 0.1, 0.2, 0.4,
0.65 and 0.9). Omit a centre with zero worst negative deviation.
The smallest midpoint stake is capped at twice the reciprocal root sum
of squared independent-unit ranges. This prevents a fixed nonzero
inversion gap on large designs. It changes no calculation with at most
2500 units. The mixture uses a fixed sample size and cannot be selected
by inspecting the observed directions.
}
\section{Quantile and ratio endpoints}{
Each group quantile has an open lower bound and a closed finite upper bound.
Both finite ratio bounds are open. Thus a ratio lower bound of one implies
an increase and an upper bound of one implies a decrease. See lower_open,
upper_closed (quantiles), upper_open (ratios), direction and log2_width.
Unrepresentable divisions return the full positive range and status numeric_limit.
A finite interval may still include both substantial decreases and increases.
}
\section{Balance and sampling units}{
The effective_units table uses each arm's inverse sum of squared unit masses.
A shared cluster contributes to both arms and is a single unit in the contrast.
In overlap mode, smd_ok checks all audited absolute standardized differences against
0.1. joint_support crosses the categorical cells with exact numeric values up to
four distinct values, otherwise pooled frequency-weighted quartile bins with
ties kept together. overlap_mass sums the lesser arm weight per cell.
unmatched_reference and unmatched_comparison are masses in one-arm cells.
balance_ok requires smd_ok and at least one shared joint cell. Partial overlap
merits review even when this flag is true. These screens do not alter weights or
prove multivariate positivity, particularly for sparse or high-dimensional designs.
Use factors for numeric category codes. Examine important interactions directly.
The design must exclude all MIC-derived fields. Imported mappings can detect
direct references while available. Copies, transformations or lost attributes
require separate review.
}
\references{
Pinelis I (2006). On normal domination of (super)martingales.
\doi{10.1214/EJP.v11-371}.

Hoeffding W (1956). On the distribution of the number of successes in
independent trials. \doi{10.1214/aoms/1177728178}.
}
\value{Object of class mic_distribution_contrast. The field \code{inference_used} identifies the design-eligible method. For an intersection, \code{intersection} records the status, original direct bounds, numbers tightened and unmatched. \code{raw_levels} stores the original comparison codes.  The table contains thresholds, group-specific lower and upper sample exceedance bounds, delta_lower and delta_upper (comparison minus reference), identified, simultaneous ci_lower and ci_upper, and direction. All probabilities and differences are proportions. quantiles contains weighted sample quantile bounds for each group. strata lists the counts, units, support and target weight for each observed stratum. rows, row_weights and row_status retain original input row indices, weights and dispositions. Counts, independent cluster counts, confidence method and margin are returned separately. The plot displays thin confidence segments, thick sample-compatible segments and points for fully determined sample contrasts. With joint CDF inference, cdf, population_quantiles and population_ratios contain the joint group bands and inverted intervals. confidence_budget records the actual allocation. margin and hoeffding_margin always report the reference Hoeffding margin. adjustment_diagnostics describes the fixed weighting design. \code{cluster} is the name of the cluster column.

The printed result starts with the changes that the limits show, in words, and gives percentages of isolates and percentage points. The limits hold for all concentrations together and are therefore wide, so a change can be real although its limits include no change; \code{\link{mic_cutoff_scan}} is the test of whether the groups differ. A range stands where the plates do not decide on which side of a concentration an isolate lies. MIC50 and MIC90 are printed from the MICs alone.}
\examples{
d <- data.frame(group = rep(c("A", "B"), each = 3))
d$bounds <- mic_to_interval(c("1", "2", ">4", "2", "4", ">4"),
                            panel = c(1, 2, 4))
z <- mic_distribution_contrast(d, "group", "A", "B", c(1, 2, 4))
z$table
z$quantiles
}
\seealso{\code{\link{mic_quantile_bounds}}, \code{\link{mic_distribution_report}}}
