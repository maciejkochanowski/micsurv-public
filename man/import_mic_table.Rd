\name{import_mic_table}
\alias{import_mic_table}
\title{Import laboratory MIC columns with a panel dictionary}
\description{Convert original readings to dilution intervals and audit individual rows and censoring by stratum.}
\section{When to use}{
You have a laboratory table with MICs such as \code{<=0.25}, \code{1} or \code{>16} and want it checked against the concentrations on each plate before any analysis.
}
\usage{
import_mic_table(data, panels, value, panel, operator = NULL, unit = NULL,
                 default_unit = NULL, source = c("generic", "FDA"),
                 ge = c("error", "previous"), ge_reference = NULL,
                 by = panel, count = NULL,
                 isolate_id = NULL, measurement_id = NULL, laboratory = NULL,
                 test_method = NULL, primary = NULL, repeat_within = NULL,
                 antibiotic_col = NULL, ge_panel_wide = FALSE)
}
\arguments{
\item{data}{A laboratory data frame. Input column names must be distinct.}
\item{panels}{Named list keyed by panel ID, each element a strictly increasing numeric vector of tested concentrations in mg/L. Use the grid for the specific drug and panel version.}
\item{value,panel}{Names of the reading and panel ID columns. A reading can include the operator if no separate sign is supplied.}
\item{operator}{Optional name of a separate sign column. The empty string means an ordinary dilution reading. A missing sign in a supplied column is reported unless the value specifies it.}
\item{unit,default_unit}{Specify either the name of the unit column or one documented unit for the entire table. Supported equivalents are mg/L and micrograms/mL, including ASCII ug/mL.}
\item{source}{The FDA preset uses the NARMS Retail Meats data dictionary, interpreting equals as a reported dilution. In generic mode an equals sign requires clarification and is flagged.}
\item{ge,ge_reference}{By default greater-than-or-equal is ambiguous. To use the preceding tested dilution as a strict lower bound, specify previous and a rule table with antibiotic, panel_id, mg_L, sop and revision. Each resolved reading requires a matching source drug code. Optional laboratory and test_method columns further restrict a rule. Values match source codes exactly after trimming whitespace. Zero or multiple matching rules leave the reading unresolved.}
\item{antibiotic_col}{Name of the source drug column. Recognised headers include antibiotic, antibiotic_code, drug and drug_source. For a documented single-drug export without this field, add a constant column containing its source drug code. Without a mapping, greater-than-or-equal readings remain unresolved.}
\item{ge_panel_wide}{Set TRUE only if the documentation explicitly covers every qualifying well. Historical character references also require one known drug per documented panel.}
\item{by}{Character vector of grouping column names, e.g. panel, year, laboratory, or their combination. Use character(0) for one overall summary. Missing grouping labels are retained.}
\item{isolate_id, measurement_id}{Names of stable source identifier columns. Composite keys can span multiple columns (for example accession system and record ID). The report recognises headers isolate_id and measurement_id case-insensitively. The measurement key is scoped to the organism, drug and supplied isolate. Include the laboratory for lab-local keys.}
\item{laboratory, test_method}{Optional source columns describing the laboratory and measurement method. Headers laboratory and test_method are recognised automatically. Supply the actual recorded method.}
\item{primary}{Optional logical column naming the prespecified primary test. Each retained isolate needs exactly one primary when repeated tests occur. Select independently of the MIC. Reports document every secondary determination.}
\item{repeat_within}{Optional condition columns defining separately intended measurements within an isolate, e.g. laboratory in a paired comparison. Each condition needs one primary per isolate. Inference for repeated isolates requires an enclosing cluster and cluster intervals.}
\item{count}{Optional name of a nonnegative integer frequency column. Invalid counts cause an error naming the offending row.}
}
\value{A list. \code{group_audit} records distinct nonmissing values,
missing rows and collisions of displayed numeric labels in each summary
column. Group membership is assigned from the original values. The ge_audit table records each greater-than-or-equal row, its source fields, drug code, matched procedure and revision, status and final endpoints. \code{data} contains all original columns, a one-based \code{.mic_row} identifier, and the \code{bounds} response accepted by \code{fit_micsurv}. \code{problems} lists row, original value, operator, unit, panel and reason; a row can have multiple issues. \code{summary} reports input cells, observations, valid observations, missing and invalid observations, and counts and fractions of each censoring type. Fractions use the sum of valid frequencies within the stratum. Empty denominators produce missing fractions.

The columns of \code{summary} are: \code{cells}, the number of rows of the table; \code{observations}, the number of isolates (the sum of \code{count}, or the number of rows without it); \code{valid}, isolates with a readable MIC; \code{left}, MIC at or below the lowest concentration of the plate; \code{interval}, MIC inside the tested range; \code{right}, MIC above the highest concentration; \code{missing}, no MIC recorded; \code{invalid}, an MIC that could not be read; and \code{frac_left}, \code{frac_interval}, \code{frac_right}, the same three as fractions of \code{valid}. The \code{explanation} column of \code{problems} gives each reason in words. The warning about MICs that could not be read counts isolates when \code{count} is given.

\code{panels}, \code{source}, \code{ge}, \code{ge_reference}, and \code{default_unit} record the dictionary and conventions used.

Printed, the result says how many isolates have an MIC inside the tested range, gives the summary with counts and percentages, and lists the rows that could not be read, with the reason. The result can be passed to \code{\link{mic_panel_comparability}} to check whether a change of plate allows a comparison.}
\details{Zero-frequency rows remain in the audit and contribute zero observations to the summary. Positive-frequency invalid readings must be resolved before model fitting. The first ordinary dilution on a panel is left-censored. Source documentation and the drug-specific panel for the bundled NARMS example are in \code{extdata/narms_source.md}.}
\examples{
d <- data.frame(m = c("1","1"), op = c("=",">="), plate = "A", unit = "mg/L")
audit <- import_mic_table(d, list(A = c(.25,.5,1,2)), "m", "plate",
                          "op", "unit", source = "FDA")
audit$data$bounds
audit$problems
audit
}
