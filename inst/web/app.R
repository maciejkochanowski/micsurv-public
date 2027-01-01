# The micsurv app in the browser (shinylive on GitHub Pages). The workflow
# .github/workflows/app-pages.yml writes the address of the package repository
# into REPOSITORY. The app itself is the one installed with the package.
library(shiny)
library(readxl)  # Excel workbooks
pkg <- "micsurv"
repository <- "REPOSITORY"
# lpSolve first, from the same repository: see the workflow
if (!nzchar(system.file(package = "lpSolve"))) webr::install("lpSolve", repos = repository)
# webR replaces requireNamespace(), so the folder of the package is looked for
if (!nzchar(system.file(package = pkg)))
    webr::install(pkg, repos = c(repository, "https://repo.r-wasm.org/"))
shiny::shinyAppDir(system.file("app", package = pkg))
