# The micsurv app in the browser (shinylive on GitHub Pages). The workflow
# .github/workflows/app-pages.yml writes the address of the package repository
# into REPOSITORY. The app itself is the one installed with the package.
library(shiny)
pkg <- "micsurv"
if (!requireNamespace(pkg, quietly = TRUE))
    webr::install(pkg, repos = c("REPOSITORY", "https://repo.r-wasm.org/"))
# Excel workbooks need readxl; without it the app reads text files
if (!requireNamespace("readxl", quietly = TRUE)) try(webr::install("readxl", repos = "https://repo.r-wasm.org/"))
shiny::shinyAppDir(system.file("app", package = pkg))
