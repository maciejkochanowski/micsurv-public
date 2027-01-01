\name{run_micsurv_app}
\alias{run_micsurv_app}
\title{Open the micsurv app}
\description{
Opens the app of the package in a web browser. The app reads a table of MICs,
lets the user choose the columns, the antibiotic, the two groups and the
breakpoint, and writes the report of \code{\link{mic_report}}. It runs the same
functions as R, so the downloaded report is identical to the one written by
\code{\link{write_mic_report}} with the same settings, and the app shows the R
code that writes it.
}
\usage{
run_micsurv_app(launch.browser = interactive(), port = NULL, host = "127.0.0.1")
}
\arguments{
\item{launch.browser}{Open a browser window; see \code{\link[shiny]{runApp}}.}
\item{port, host}{Port and address of the app; see \code{\link[shiny]{runApp}}.
The default address serves only this computer.}
}
\details{
The app reads files with \code{\link{read_mic_table}}: text files and, with the
package readxl, Excel workbooks. Its templates are in
\code{system.file("extdata", "template", package = "micsurv")}. The app needs the
package shiny. The data stay on the computer that runs the
app. Three examples from the package can be opened without a file.
}
\value{Called for the app; returns when the app is closed.}
\seealso{\code{\link{mic_report}}}
\examples{
if (interactive()) run_micsurv_app()
}
