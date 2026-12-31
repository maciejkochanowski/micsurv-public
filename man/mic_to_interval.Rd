\name{mic_to_interval}
\alias{mic_to_interval}
\title{Convert dilution-panel MIC readings to interval bounds}
\description{
Convert reported minimum inhibitory concentrations (MICs) to lower and upper
bounds. For a plain reading, the lower bound depends on the panel used for
that sample. The output preserves input order and records censoring and
row-level diagnostics.
}
\section{When to use}{
You want each reading turned into the interval it stands for, which is the form survival analysis needs.
}
\usage{
mic_to_interval(x, scale = c("raw", "log2"), dilution_factor = NULL,
                panel = NULL, ge = c("error", "previous"),
                invalid = c("error", "report"))
}
\arguments{
  \item{x}{A numeric or character vector, a factor, or an object of class
  \code{"mic"} with a character representation of the readings. Factors are
  read through their labels. Each reading contains a positive finite number,
  optionally preceded by \code{<=}, \code{>}, or \code{>=}. The corresponding
  Unicode signs for \code{<=} and \code{>=} are also accepted. Text may use a
  decimal point or decimal comma and may include a unit. Numeric readings and
  unitless text are interpreted in mg/L. Accepted units are mg/L and ug/mL
  (including both Unicode forms of the micro symbol in place of \code{u}).
  Lowercase \code{l} is also accepted in these units. \code{NA}, empty text,
  and whitespace-only text are missing readings.}
  \item{scale}{Return bounds on the concentration scale in mg/L
  (\code{"raw"}, default), or their base-2 logarithms (\code{"log2"}).}
  \item{dilution_factor}{Optional finite scalar greater than one. In the
  absence of a panel, the preceding concentration is inferred by dividing the
  reading by this factor. Supply it when the applicable readings are known
  to have a preceding dilution. A supplied panel takes precedence.}
  \item{panel}{Optional numeric vector of tested concentrations shared by all
  readings, or a list of numeric vectors with one panel per element of
  \code{x}, in the same order. Each panel must be nonempty and contain finite,
  positive, strictly increasing concentrations in mg/L. When a panel is
  supplied, the reported concentration for every nonmissing, otherwise valid
  reading must occur on its panel, including thresholds in qualified readings.}
  \item{ge}{How to interpret \code{>=}. By default (\code{"error"}) it is
  ambiguous. Use \code{"previous"} only for a documented reporting convention
  that places the latent MIC above the previous tested concentration with no
  known upper bound.}
  \item{invalid}{With \code{"error"} (default), stop at the first invalid
  reading and identify its position and issue. With \code{"report"}, keep
  all rows and record invalid readings in the result. Invalid function
  arguments or malformed panels produce an error in either mode.}
}
\details{
For a plain reading at concentration \eqn{c} preceded on the panel by
\eqn{p}, the bounds are \eqn{(p,c]}. At the lowest concentration of a
supplied panel, the bounds are \eqn{(0,c]}. Without a panel, the function
requires an explicit dilution factor to interpret a plain reading.

A reading of \code{<=c} gives \eqn{(0,c]} and \code{>c} gives an interval
with lower bound \eqn{c} and no upper bound. The threshold may lie anywhere
on the supplied panel. A unique match within floating-point roundoff is
accepted. The operator \code{<} is unsupported.

With \code{ge = "previous"}, a reading of \code{>=c} has lower bound
\eqn{p} and no upper bound. If \eqn{c} is the first concentration in a
supplied panel, the preceding concentration is unknown and the reading is
flagged. If a panel is unavailable, an explicit dilution factor is needed
to infer \eqn{p}.
}
\value{
A data frame with one row per element of \code{x} and seven columns.
\describe{
  \item{\code{raw}}{The original reading as character text.}
  \item{\code{left}, \code{right}}{Numeric lower and upper interval bounds.
  An unbounded lower end is represented by 0 on the raw scale and
  \code{-Inf} on the log2 scale. An unbounded upper end is \code{Inf} on
  either scale. Both bounds are \code{NA_real_} for missing or invalid rows.}
  \item{\code{censoring}}{One of \code{"interval"}, \code{"left"},
  \code{"right"}, \code{"missing"}, or \code{"invalid"}.}
  \item{\code{issue}}{A character diagnostic code, or \code{NA_character_}
  for valid and missing readings.}
  \item{\code{panel_min}, \code{panel_max}}{Lowest and highest supplied
  panel concentration in mg/L, also for log2 outputs. Missing when the
  panel was unspecified. These limits follow the measurement under row
  subsetting and are used to flag extrapolation.}
}
The \code{"scale"} attribute records the requested output scale. The
\code{"unit"} attribute is \code{"mg/L"}, the concentration unit before
any logarithmic transformation.

The following diagnostic codes identify the cause of an invalid reading.
\describe{
  \item{\code{invalid_format}}{The text has an unsupported syntax or operator.}
  \item{\code{unsupported_unit}}{A parsed unit is outside the accepted set.}
  \item{\code{nonpositive_or_nonfinite}}{The concentration is zero, negative,
  or nonfinite, including \code{NaN}.}
  \item{\code{off_panel}}{The concentration cannot be matched to a tested
  concentration on the supplied panel.}
  \item{\code{ambiguous_ge}}{A \code{>=} reading requires a reporting
  convention.}
  \item{\code{no_previous}}{A \code{>=} reading requires a predecessor at
  the lowest concentration of the supplied panel.}
  \item{\code{panel_required}}{The preceding concentration is needed and
  neither a panel nor a dilution factor was supplied.}
  \item{\code{bounds_precision}}{The inferred preceding concentration or the
  requested log2 transformation cannot yield valid, strictly ordered bounds
  at machine precision.}
}
}
\examples{
panels <- list(c(1, 2, 4, 8), c(1, 4, 8), c(4, 8, 16))
bounds <- mic_to_interval(c(4, 4, 4), panel = panels)
stopifnot(identical(bounds$left, c(2, 1, 0)),
          identical(bounds$right, c(4, 4, 4)),
          identical(bounds$censoring, c("interval", "interval", "left")))

mic_to_interval(c("<=0,25 mg/L", ">16", NA), scale = "log2")

# Inspect the default ambiguity diagnostic without stopping the example.
audit <- mic_to_interval(">=4", panel = c(1, 4, 8), invalid = "report")
stopifnot(identical(audit$issue, "ambiguous_ge"))
mic_to_interval(">=4", panel = c(1, 4, 8), ge = "previous")
}
\keyword{manip}
