\name{read_mic_table}
\alias{read_mic_table}
\title{Read a file of MICs and the tested concentrations}
\description{
Reads the MICs of a laboratory from an Excel workbook or a text file, together
with the concentrations tested on every plate, and passes them to
\code{\link{import_mic_table}}. The app (\code{\link{run_micsurv_app}}) reads its
files with this function.
}
\section{When to use}{
At the start of an analysis, when the MICs are in a file, have one column per
antibiotic, or were tested over a range that depends on the antibiotic.
}
\usage{
read_mic_table(file, plates = NULL, value = "mic", panel = NULL,
               antibiotic = NULL, laboratory = NULL, count = NULL,
               operator = NULL, wide = NULL, sheet = 1, plate_sheet = 1,
               encoding = "windows-1250", ge = c("error", "previous"))
}
\arguments{
\item{file}{Path of the file with the MICs, or a data frame. Files ending in
\code{.xlsx} or \code{.xls} are read with the package readxl; text files may be
separated by commas, semicolons or tabs, and their numbers may have a decimal
comma.}
\item{plates}{The tested concentrations: a path or a data frame with the columns
\code{plate} and \code{mg_L}, one row per concentration, and \code{antibiotic} when
the range depends on the antibiotic; or a named list with the concentrations of
every plate. Left out when the column \code{panel} lists the concentrations,
such as \code{0.25 0.5 1 4}. With one plate the column \code{plate} is not
needed.}
\item{value}{Name of the column with the MICs, such as \code{<=0.25}, \code{0.5} or
\code{>4}.}
\item{panel}{Name of the column with the plate. Left out when all isolates were
tested on one plate.}
\item{antibiotic, laboratory}{Names of the columns with the antibiotic and the
laboratory.}
\item{count}{Name of the column with the number of isolates, when one row stands
for several.}
\item{operator}{Name of the column with the sign, when the sign and the number
are in two columns.}
\item{wide}{Names of the columns that hold the MICs of one antibiotic each. The
result then has one row per isolate and antibiotic, with the columns
\code{antibiotic} and \code{mic}; an empty cell means not tested.}
\item{sheet, plate_sheet}{Name or number of the sheet with the MICs and of the
sheet with the concentrations, in Excel workbooks.}
\item{encoding}{Encoding of a text file that is neither UTF-8 nor UTF-16. The
default is the one that Excel uses for CSV files in Central Europe.}
\item{ge}{How a result with \eqn{\ge}{>=} is read. Some instruments write
\eqn{\ge}{>=}8 for an isolate that grew in every well of a plate that ends at 8 or
4 mg/L. With \code{"previous"} such a result is read as above the concentration
before it, >4; the text of the file is kept in the column
\code{mic_as_recorded}. Only results at the last concentration of the plate or
one dilution above it are resolved. With \code{"error"}, the default, they are
listed as unreadable, because laboratories use the sign in different ways.}
}
\details{
No row is dropped without a message. A file that cannot be read to its end, a
line with more columns than the first line and a concentration that is not a
number stop the reading with the line or row named. MICs that cannot be read stay
in the result, are listed in \code{problems} and are counted in a warning.
A result such as <0.25, where 0.25 mg/L is the lowest concentration of the plate,
is read as <=0.25, which holds the MIC whether the sign means below or at most;
the text of the file is kept in the column \code{mic_as_recorded}.
Completely empty rows are skipped. All concentrations are in mg/L.
}
\value{The result of \code{\link{import_mic_table}}.}
\seealso{\code{\link{import_mic_table}}, \code{\link{mic_report}}}
\examples{
folder <- system.file("extdata", "app_example", package = "micsurv")
mics <- read_mic_table(file.path(folder, "mics.csv"), file.path(folder, "plates.csv"),
                       panel = "plate", laboratory = "laboratory", count = "isolates")
mics

# one column per antibiotic, with a range for each of them
isolates <- data.frame(year = c(2024, 2025), ampicillin = c("<=2", "8"),
                       gentamicin = c("1", NA))
tested <- data.frame(antibiotic = rep(c("ampicillin", "gentamicin"), c(4, 3)),
                     mg_L = c(2, 4, 8, 16, 0.5, 1, 2))
read_mic_table(isolates, tested, wide = c("ampicillin", "gentamicin"))$data
}
