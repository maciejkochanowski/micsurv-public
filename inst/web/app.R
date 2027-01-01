# The micsurv app in the browser (shinylive on GitHub Pages). The workflow
# .github/workflows/app-pages.yml writes the address of the package repository
# into REPOSITORY. The app itself is the one installed with the package.
library(shiny)
library(readxl)    # Excel workbooks
library(survival)  # needed by micsurv
pkg <- "micsurv"
# only from this repository, which also holds the other package that micsurv needs
# in the build that works in a browser (see the workflow)
webr::install(pkg, repos = "REPOSITORY")
shiny::shinyAppDir(system.file("app", package = pkg))
