\name{write_mic_report}
\alias{write_mic_report}
\alias{mic_report_html}
\title{Write the report as one HTML file}
\description{
Writes the result of \code{\link{mic_report}} as one self-contained HTML file:
the seven answers, five figures drawn as SVG, the tables they rest on, the
methods and the R code that repeats the report. The file needs no internet
connection and no other file, opens in any web browser and prints on A4 paper
(or to PDF) from the browser.
}
\usage{
write_mic_report(x, file = NULL)
mic_report_html(x)
}
\arguments{
\item{x}{A \code{mic_report}.}
\item{file}{Path of the file. By default a file in the working directory named after
the antibiotic and the two groups, such as
\code{micsurv-erythromycin-2020-vs-2019.html}.}
}
\details{
The file depends only on the report and on the version of micsurv: the same
data, settings and \code{date} give a byte-identical file, whether it is written
in R or by the app (\code{\link{run_micsurv_app}}).
}
\value{
\code{write_mic_report} returns the path of the file, invisibly.
\code{mic_report_html} returns the HTML as one character string.
}
\seealso{\code{\link{mic_report}}}
\examples{
d <- read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
                          package = "micsurv"), colClasses = "character")
d <- d[rep(seq_len(nrow(d)), as.integer(d$n)), names(d) != "n"]
plates <- lapply(split(d$plate, d$plate), function(s) as.numeric(strsplit(s[1], " ")[[1]]))
mics <- import_mic_table(d, plates, value = "reading", panel = "plate", default_unit = "mg/L")
report <- mic_report(mics, group = "year", reference = "2017", comparison = "2018",
                     breakpoint = 8, n_perm = 999L, seed = 1L)
f <- write_mic_report(report, file.path(tempdir(), "micsurv-report.html"))
file.exists(f)
}
