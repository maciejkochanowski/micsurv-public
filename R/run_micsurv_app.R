# The app of the package: the same import, comparison and report as in R, from a web browser.
run_micsurv_app <- function(launch.browser = interactive(), port = NULL, host = "127.0.0.1") {
    if (!requireNamespace("shiny", quietly = TRUE))
        stop("The app needs the package shiny: install.packages(\"shiny\").", call. = FALSE)
    app <- system.file("app", package = "micsurv")
    if (!nzchar(app)) stop("The app is missing from the installation of micsurv.", call. = FALSE)
    shiny::runApp(app, launch.browser = launch.browser, port = port, host = host)
}
