\name{mic_panel_power}
\alias{mic_panel_power}
\alias{mic_panel_information}
\alias{print.mic_panel_power}
\title{Plan a comparison of the spread of MICs on two dilution panels}
\description{
Plan a study of whether the MICs of one group lie further apart than those of
the other (their spread). This is not a plan for a study of whether one group
has higher MICs. Calculate the expected information about the spread from two
prespecified panels and the group sizes for a two-sided check of it. Optionally estimate
warning rates at the specified sample sizes by simulating and refitting tables.
}
\section{When to use}{
\itemize{
\item \code{mic_panel_power}: You are planning a study of the spread of MICs and need the number of isolates per group. For a shift of the MICs with equal spread it gives no number; \code{\link{mic_information_ladder}} gives the number of isolates for a shift, from MICs of the two groups that are already at hand.
\item \code{mic_panel_information}: You are choosing a plate and want to know how much one isolate on it tells about the spread of the MICs, and which percentage of the isolates it leaves below and above the tested range.
}
}
\usage{
mic_panel_information(panels, location, scale)
mic_panel_power(panels, location, scale, n, target = c(.8, .9),
                alpha = .05, studies = 0L, B = 999L, seed = NULL,
                allocation = 1, rule = c("joint", "recommended"),
                check_null = FALSE, false_alarm_limit = alpha,
                scenarios = NULL)
\method{print}{mic_panel_power}(x, ...)
}
\arguments{
\item{panels}{List with two complete, increasing concentration grids in mg/L,
reference first. Each must include at least two wells, including unoccupied ones.
The names of the list, if given, name the plates in the printed result.}
\item{location}{Two planned medians on the log2 concentration scale.
For example, zero corresponds to a median of 1 mg/L.}
\item{scale}{Two positive logistic scales for log2 MIC. These are scale
parameters, distinct from standard deviations.}
\item{n}{One common sample size or two group sizes, integers of at least two.}
\item{target}{Vector of target powers strictly between alpha and one.}
\item{alpha}{Two-sided warning level from 1e-12 up to, but excluding, one.}
\item{studies}{Number of independent simulated studies. Zero skips simulation.}
\item{B}{Bootstrap refits within each simulated study. Integer at least 99.
Choose a value large enough to resolve the requested level.}
\item{seed}{Optional nonnegative integer for simulation. If supplied, restore
the caller's random state on exit.}
\item{allocation}{Planned comparison size divided by the reference size. Positive. The supplied n specifies actual sizes for simulation regardless of allocation.}
\item{rule}{Use the historical joint rule or the release recommendation. The joint row refers to the specified rule.}
\item{check_null}{With unequal scales and positive studies, repeat simulation at equal scales using the first scale for both groups. If seeded, the control uses the preceding seed modulo the maximum integer.}
\item{false_alarm_limit}{Largest acceptable upper limit for the simulated control rate. Specify before simulation.}
\item{scenarios}{Optional data frame of additional design assumptions with
numeric columns \code{location_ref}, \code{location_cmp}, \code{scale_ref}
and \code{scale_cmp}. Fix the rows in advance. The same n, simulation
budget and control settings apply to each row.}
\item{x}{Object returned by \code{mic_panel_power}.}
\item{...}{Arguments passed to data frame printing.}
}
\details{
Assumes independent groups, independent observations and one recorded grid per
group. Supply assumptions from a design scenario or external information.
Power calculated from the fitted effect in the same data is not evidence
of adequate precision. The parameters specify a logistic distribution for
log2 MIC. Exact category probabilities include the first category and overflow.

For log scale, subtract the squared cross-information divided by location
information from the scale information in each group. Denote the result per
observation by J. Sum 1/(n J) over groups for the first-order variance of the
difference in log scales. A two-sided normal approximation supplies power and
balanced group sizes for the focused spread check. Equal scales give infinite
sample size for power above alpha. Degenerate information stops the
primary calculation and is reported as unresolved in additional scenarios.
At fixed total size the optimal reference fraction is proportional to the
inverse square root of its information. The two nearest feasible integers
are compared, retaining at least two observations per group. These are
candidates for the spread alternative. They need separate simulation
before recommending a design, particularly if mixtures are of interest.

The joint candidate uses a working spread threshold of two thirds of alpha
and rounds up to a multiple of five. It is a starting point for simulation.
It does not specify the actual critical value of the joint statistic.
To check that candidate, pass it as \code{n} in a new call with positive
\code{studies}. This simulates the original grid-specific multinomial laws
and refits the common-scale model in each bootstrap draw as in
\code{\link{mic_panel_bootstrap}}. With equal scales these rates estimate
false alarms. Monte Carlo intervals describe simulation noise only.
For one alternative and its control, the relevant tails of the two exact
95 percent intervals each spend 2.5 percent error. Require the lower
power bound strictly above the target and the upper false-alarm bound
strictly below the limit for confirmation. These per-scenario limits do
not adjust for screening multiple parameter values or targets. Specify
one primary design or adjust for multiplicity externally. A failed
study precludes confirmation and contributes to the upper limit only.
Additional scenario i uses the primary seed minus twice i modulo the
largest integer if a seed is supplied.
}
\value{
\code{mic_panel_information} gives a data frame with the number of wells, the planned
parameters, \code{first_fraction} (the fraction of isolates at the bottom of the
range, with an MIC at or below the lowest concentration), \code{overflow_fraction}
(the fraction above the highest concentration) and the expected efficient
information per observation for natural log scale in each group, followed by
\code{plate} (the name given in \code{panels}, otherwise the group),
\code{lowest_mg_L}, \code{highest_mg_L} and the planned \code{MIC50_mg_L}. The printed
result gives the fractions as percentages of isolates and compares the plates in words.

\code{mic_panel_power} gives the information table, sizes, settings,
\code{approx_spread} at the specified n, \code{balanced} with
\code{spread_n} and \code{joint_candidate_n} per group, and a null indicator.
\code{allocated} gives candidate group sizes for the requested ratio.
\code{fixed_total} compares the supplied allocation, near balance and the
integer minimum-variance allocation at the same total sample size.
\code{resolution} and \code{reachable} describe the simulation budget.
If requested, \code{sensitivity} gives the assumptions, availability
status and full result or reason for each additional scenario.
The planning variance uses reciprocal information divided by group size
in each arm. The reference candidate is rounded up to a multiple of five
and the comparison size is rounded up. With positive studies the actual
sizes are simulated. The optional \code{assessment} compares the lower
exact power limit with each target. Confirmation requires both adequate
power and an upper exact control limit within the specified tolerance.
Without controls, confirmation is missing. The assessment status distinguishes
confirmation, an interval wholly outside the limits, inconclusive precision,
missing controls and numerical failure. The simulation table records failed
studies and the rate is missing if any study fails.
\code{simulation} gives counts, rates and exact 95 percent
Monte Carlo intervals at the supplied n. \code{trials} stores all simulated
p-values for the spread, Bonferroni and joint procedures.
The printed result names what is planned, gives powers and rates as percentages
and speaks of false alarms only after a simulation. With equal spread
\code{balanced} and \code{allocated} hold infinite sizes, which are not printed.
}
\examples{
grids <- list(old = 2^(0:4), new = 2^(-3:3))
mic_panel_information(grids, c(0, .5), c(.8, 1.2))
plan <- mic_panel_power(grids, c(0, .5), c(.8, 1.2), n=75)
plan$balanced
\dontrun{
mic_panel_power(grids, c(0, .5), c(.8, 1.2),
    n=plan$balanced$joint_candidate_n[1], studies=1000, B=999, seed=221)
}
}
