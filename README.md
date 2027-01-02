# micsurv

micsurv compares the minimum inhibitory concentrations (MIC) of two groups of
isolates, or of a series of years, and words the result for a report. Every MIC
is used as the interval that the plate measured: 4 mg/L means above 2 and up to
4 mg/L, and >16 mg/L has no upper end.

Version 0.7.2. The analyses are those of 0.6.24; 0.7.0 added the HTML report and
the app, 0.7.1 reads Excel workbooks and every usual text file, and 0.7.2 checks the
data and gives a result for a few laboratories too.

micsurv comes in two forms from this one source: the R package and an app for
the web browser. Both write the same report, one HTML file with the seven
answers, the figures, the tables and the R code that repeats it. The user
manual with screenshots of both is in [manual/](manual/micsurv-manual.md).

## Install

```r
install.packages(c("remotes", "shiny", "readxl"))
remotes::install_github("maciejkochanowski/micsurv")
```

or from the source archive:

```r
install.packages(c("survival", "lpSolve", "shiny", "readxl"))
install.packages("micsurv_0.7.2.tar.gz", repos = NULL, type = "source")
```

## The report

```r
library(micsurv)
mics <- read_mic_table("mics.xlsx", "plates.xlsx", panel = "plate",
                       antibiotic = "antibiotic", laboratory = "laboratory")
report <- mic_report(mics, drug = "erythromycin", group = "year", reference = "2019", comparison = "2020",
                     laboratory = "laboratory", breakpoint = 4, seed = 1)
write_mic_report(report)
```

`read_mic_table()` reads Excel workbooks and text files; templates are in
`system.file("extdata", "template", package = "micsurv")`. The same report, from a
web browser:

```r
micsurv::run_micsurv_app()
```

Without R, the same app runs in the browser at
<https://maciejkochanowski.github.io/micsurv/>. The data stay on your computer. The
workflow `.github/workflows/app-pages.yml` publishes it with shinylive.

## One comparison in the console

```r
library(micsurv)
plate <- list(p = c(0.25, 0.5, 1, 2, 4, 8))
mics <- import_mic_table(isolates, plate, value = "MIC", panel = "plate",
                         laboratory = "laboratory", default_unit = "mg/L")
mic_compare(mics$data, group = "year", antibiotic = "drug", drug = "Erythromycin",
            laboratory = "laboratory", control = control_strain, breakpoint = 4)
```

`isolates` holds one row per MIC. `control_strain` holds the results of a quality
control strain in the same columns, with a `bounds` column. The report says

1. at which tested concentration the percentage of isolates with a higher MIC
   differs, with the laboratory as the unit;
2. whether the difference is larger than a shift of every MIC by one twofold
   dilution;
3. whether the control strain and the other antibiotics in the data changed
   too, and whether the control strain was tested often enough
   to rule out that the test moved by one dilution. In most cases ten to twenty
   results per group are enough. Where the MIC of the control strain lies at the
   lowest concentration of the plate, no number is, and the report says so.

It names no cause.

## Seven questions

| Question | Function |
|---|---|
| For how many isolates did the plate measure the MIC? | `import_mic_table()` |
| Can two years be compared if the plate has changed? | `mic_panel_comparability()` |
| By how many dilutions do the MICs differ, and may that be reported? | `mic_identification_report()` |
| At which concentration did isolates increase? | `mic_cutoff_scan()` |
| Did all MICs rise, or did a group with high MICs grow? | `mic_tail_mixture()` |
| Could the test or one laboratory have made the difference? | `mic_compare()` |
| Did the change last? | `mic_series_scan()` |

With fewer than six laboratories that hold both groups no p-value below 0.05
exists for the comparisons with the laboratory as the unit, and the result says
so.

## MICs as they are written

`import_mic_table()` and `mic_to_interval()` read `<=0.25`, `0.5` and `>16`,
with or without units in mg/L. The rounded labels 0.12, 0.06, 0.03, 0.015,
0.008, 0.004, 0.002 and 0.001 stand for the twofold dilutions of a plate written
in full. An MIC that cannot be read is never guessed: it is listed in
`$problems` and a warning gives the count.

## Help

Each function has a help page with a "When to use" section and a runnable
example. `vignette("start_with_your_own_MIC_data", package = "micsurv")` goes
through a laboratory export.
