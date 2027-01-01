---
title: "micsurv: user manual for the R package and the app"
subtitle: "Additional file 3"
---

# What micsurv does

micsurv compares the minimum inhibitory concentrations (MICs) of two groups of isolates, usually two years, and writes a report. The report answers seven questions in plain sentences: did the plate measure the MIC, can the groups be compared, by how many dilutions do the MICs differ, at which concentration, did all MICs rise or did isolates with high MICs become more common, could the test or one laboratory have made the difference, and did the change last. Every answer is backed by a figure or a table in the same report.

The tool comes in two forms built from one source code, the repository github.com/maciejkochanowski/micsurv. The R package is for analysts who work in R; the app is for those who prefer a web browser. The app calls the same functions as the package, so the two write the same report: with the same data and settings the two HTML files are identical byte for byte. This manual shows both on the same example, the erythromycin MICs of *Staphylococcus pseudintermedius* from dogs in 2019 and 2020, and ends with a guide to reading the report.

# Installing

micsurv needs R 4.1 or later. The packages survival and lpSolve are installed with it; the app also needs shiny, and readxl reads Excel workbooks.

From GitHub:

```r
install.packages(c("remotes", "shiny", "readxl"))
remotes::install_github("maciejkochanowski/micsurv")
```

From the source archive (for example the one in Additional file 2), in the folder that holds it:

```r
install.packages(c("survival", "lpSolve", "shiny", "readxl"))
install.packages("micsurv_0.7.1.tar.gz", repos = NULL, type = "source")
```

The app can then be opened with `micsurv::run_micsurv_app()`. Where the repository publishes it on GitHub Pages, the same app also runs in a web browser without R; it is then loaded into the browser at the first visit, which takes a minute, and the data stay on the computer of the user.

# Preparing the data

micsurv reads the MICs from an Excel workbook or a text file, as the laboratory keeps them. The quickest start is the template, which the app offers for download and the package keeps in `system.file("extdata", "template", package = "micsurv")`: a workbook with one sheet for the MICs and one for the tested concentrations. Text files may be separated by commas, semicolons or tabs and may have a decimal comma, so a CSV file saved by a Polish or German Excel is read as it is.

The table of MICs has one row per result, or one row per combination of results with a column giving the number of isolates. Its columns may have any names; they are assigned to their roles when the file is read.

| Column | Content | Needed |
|---|---|---|
| MIC | The MIC as recorded, with its sign: `<=0.25`, `0.5`, `>4` | yes |
| sign | The sign, when it stands in its own column | no |
| plate | The name of the plate, or the list of its concentrations, such as `0.25 0.5 1 4` | when there are several plates |
| group | The year, host species, region or other group | yes |
| laboratory | The laboratory that tested the isolate | strongly advised |
| antibiotic | The antibiotic, when the table holds several | when there are several |
| number of isolates | How many isolates a row stands for | when rows are counts |
| organism | The species, used in the title | no |

Many laboratories keep one row per isolate and one column per antibiotic. Such a table is read as well: the columns with the MICs are named, and an empty cell means that the antibiotic was not tested.

The tested concentrations of every plate are needed, because they decide what a result means: 4 mg/L read on a plate that tests 2 and 4 mg/L stands for any value above 2 and up to 4 mg/L, and >4 mg/L on a plate that ends at 4 mg/L has no upper limit. The concentrations are given in a second table, a file or a sheet named Plates, with the columns `plate` and `mg_L` and one row per concentration. On most plates the range depends on the antibiotic; the column `antibiotic` is then added. When the plate column of the MICs already lists the concentrations, no second table is needed. Plates may differ between laboratories and years.

The group is the value compared, so a comparison of years needs a column with the year rather than the date of isolation.

The breakpoint (or the ECOFF) is given as the highest MIC that is not resistant: 4 mg/L when isolates with an MIC of 8 mg/L or more are resistant. Results of a quality control strain, if any, go into a second table with the same columns.

The package holds the files of the example in this layout, `mics.csv` and `plates.csv`, in the folder `system.file("extdata", "app_example", package = "micsurv")`. Their first rows look like this:

```
laboratory,year,antibiotic,plate,mic,isolates
Alabama / NAHLN,2019,erythromycin,ERY-01,<=0.25,13
Alabama / NAHLN,2019,erythromycin,ERY-01,0.5,9

plate,mg_L
ERY-01,0.25
ERY-01,0.5
```

# Part A. The R package

## Step 1: read the MICs and the plates

`read_mic_table()` reads the MICs and the tested concentrations and is told which column holds what. It turns every MIC into an interval and checks it against the concentrations of its plate. Printing the result shows how many MICs lie inside the tested range of their plates and how many are known only as a limit, plate by plate, and lists any result that could not be read (Fig. A1).

```r
library(micsurv)
folder <- system.file("extdata", "app_example", package = "micsurv")
mics <- read_mic_table(file.path(folder, "mics.csv"), file.path(folder, "plates.csv"),
                       value = "mic", panel = "plate", laboratory = "laboratory",
                       antibiotic = "antibiotic", count = "isolates")
mics
```

![Fig. A1. Reading the MICs in the R console. The import reports, for every plate, how many isolates lie at or below its lowest concentration, inside its tested range and above its highest concentration.](img/r-01-import.png){width=100%}

An Excel workbook is read in the same way; `sheet` and `plate_sheet` name the sheets. For a table with one column per antibiotic, `wide` names these columns:

```r
mics <- read_mic_table("isolates.xlsx", "isolates.xlsx", plate_sheet = "Plates",
                       panel = "plate", laboratory = "laboratory",
                       wide = c("ampicillin", "gentamicin"))
```

A file that cannot be read to its end stops with the line named. A single MIC that cannot be read, such as a typing error, is listed under `mics$problems` and counted in a warning. A result such as ≥8 is ambiguous on most plates and is listed there too; the help page of `import_mic_table()`, which works on data already in R, explains how to resolve it with the laboratory's procedure (`ge = "previous"`).

## Step 2: make the report

`mic_report()` compares the two groups and answers the seven questions; printing it shows the conclusion and the answers in the console (Fig. A2). `write_mic_report()` writes the full report as one HTML file, which opens in any web browser.

```r
report <- mic_report(mics, group = "year", reference = "2019", comparison = "2020",
                     laboratory = "laboratory", breakpoint = 4, seed = 1,
                     organism = "Staphylococcus pseudintermedius",
                     date = "2026-12-31")
report
write_mic_report(report, "micsurv-report.html")
```

![Fig. A2. The conclusion and the seven answers in the R console, and the call that writes the HTML report.](img/r-02-report.png){width=100%}

The arguments that matter most are these. `group` names the column with the groups and `reference` and `comparison` the two groups compared; if the column holds more groups, such as later years, they are used to answer whether the change lasted. `laboratory` makes the laboratory the unit of every comparison, which protects against a difference that belongs to one laboratory. `breakpoint` adds the comparison of the percentages resistant. `seed` fixes the permutations, so that a report can be repeated exactly, and `date` fixes the date printed on it. `n_perm` (9,999 by default) sets the number of permutations; 999 gives a quick first look. With several antibiotics in one table, `antibiotic` names the column and `drug` the antibiotic reported, and the other antibiotics are then compared as well.

## Step 3: go further

The report is built from functions that can also be used one by one, for example `mic_compare()` (the comparison at every concentration), `mic_identification_report()` (whether a ratio of MICs may be reported), `mic_series_scan()` (a series of years) and `mic_category_check()` (what S/I/R shows). The object returned by `mic_report()` keeps their results (`report$compare`, `report$model`, `report$series`), and each function has a help page with examples, such as `?mic_report`.

# Part B. The app

## Opening the app

In R, `micsurv::run_micsurv_app()` opens the app in the web browser. The window has the steps on the left and the results on the right (Fig. B1). Three examples from the package can be opened without a file; they are a quick way to see a finished report.

![Fig. B1. The app after opening. Left: the three steps (data, columns, comparison). Right: the status line and the tabs Report, Data and R code.](img/app-01-start.png){width=100%}

## Step 1: data

Choose "Your own file" and upload the table of MICs, an Excel workbook or a text file; then upload the table of tested concentrations (Fig. B2). The second file is not needed when the workbook has a sheet named Plates or when the plate column lists the concentrations. The links under the two fields download the templates. The status line at the top right says at once how many MICs were read and how many of them lie inside the tested range of their plates. MICs that could not be read are counted in a red line above it, with the most frequent reason, and the tab Data lists them.

![Fig. B2. The example files uploaded. The status line confirms that 2,941 MICs were read.](img/app-02-own-file.png){width=100%}

## Step 2: columns

The app guesses the columns from their names; check them and correct any that are wrong (Fig. B3). When the file has one column per antibiotic, choose this at the top of the step and mark the columns with the MICs. The laboratory column is optional but strongly advised. Choose the column with the number of isolates when one row stands for several isolates. The tab Data shows the import report, the same as in R, and the first rows of the file (Fig. B4).

![Fig. B3. The columns of the file assigned to their roles.](img/app-04-columns.png){width=100%}

![Fig. B4. The tab Data: the import report and the first rows of the file.](img/app-03-data-tab.png){width=100%}

## Step 3: comparison

Choose the antibiotic, the reference group and the compared group, and enter the breakpoint as the highest MIC that is not resistant (Fig. B5). Results of a control strain can be uploaded in a file with the same columns. Permutations, seed, organism, title, author and date are optional; the defaults give a reproducible report. Press "Make the report".

![Fig. B5. The comparison: 2020 against 2019, breakpoint 4 mg/L, 9,999 permutations, seed 1.](img/app-05-comparison.png){width=100%}

## Step 4: the report

After a few seconds the report appears in the tab Report (Figs B6 and B7). It is the same file that "Download the report (HTML)" saves. "Download the R code" saves the R script that repeats every step in R, and the tab R code shows it (Fig. B8). Running this script in the folder with the uploaded files writes a file identical to the downloaded one; for this example both have the MD5 checksum b8689c4c1f31909f8b3873c24e7a9375, as does the file written in Part A.

![Fig. B6. The report in the app.](img/app-06-report.png){width=100%}

![Fig. B7. The seven answers further down the same report.](img/app-07-report-answers.png){width=100%}

![Fig. B8. The tab R code: the calls that the app ran, ready to be repeated in R.](img/app-08-code.png){width=100%}

# Reading the report

The report is one HTML file with no outside links, so it can be sent by e-mail, archived or printed. Printed from the browser (File, Print, Save as PDF) it fits A4 paper. It has the following parts.

The header gives the antibiotic and the organism, the two groups with their numbers of isolates, the number of laboratories, the breakpoint, whether a control strain was given and the date (Fig. R1). MICs that could not be compared, because they could not be read or have no year, laboratory or antibiotic, are counted with the reason just below the conclusion.

![Fig. R1. The header of the report.](img/report-00.png){width=100%}

The first section, Result, states the finding in plain words. The table below it gives both groups side by side: the isolates, MIC50 and MIC90, the percentage of MICs inside the tested range, the percentage resistant, and the percentage above the concentration at which the groups differ most, the last two with their p values. Figure 1 of the report shows the MICs of both groups, and the seven questions follow with one answer each (Fig. R2). The MIC at which the groups differ most is coloured, and so are the answers that point to a change.

![Fig. R2. The result: the conclusion, the two groups side by side, their MICs and the seven answers.](img/report-01.png){width=75%}

Where do the MICs differ? shows, for every tested concentration, the percentage of isolates with a higher MIC in each group, in the laboratories whose plates tell it, with a p value that allows for the number of concentrations (Fig. R3). The table below the figure gives the same percentages, their difference, and the difference within laboratories, which is free of a change in the share of each laboratory.

![Fig. R3. The comparison at every tested concentration.](img/report-02.png){width=100%}

Is it one laboratory? shows the percentage above the concentration of the largest difference in every laboratory that holds both groups, so that a change carried by one laboratory stands out (Fig. R4).

![Fig. R4. The comparison in every laboratory.](img/report-03.png){width=100%}

By how many dilutions? gives the ratio of the MICs from a survival model only where the plates measured both MIC50; otherwise it says why the ratio is not reported and shows it for the record, beside the range that the MICs themselves allow (Fig. R5).

![Fig. R5. The ratio of the MICs.](img/report-04.png){width=100%}

When the data hold more than two periods, Did it last? shows every period and states whether the change held in the periods after it. Further sections list the other antibiotics in the data and the control strain when they are given, and The plates counts the isolates at or below, inside and above the tested range of their plates and says which plates the two groups share. How this report was made describes the methods and gives the R code, the versions of micsurv and R, the seed and a checksum of the MICs compared, so that anyone can repeat the report (Fig. R6).

![Fig. R6. The methods and the code that repeats the report.](img/report-06.png){width=100%}

# When something goes wrong

| Message | What to do |
|---|---|
| The plate … does not list concentrations | Give the table of tested concentrations with the columns `plate` and `mg_L`, or put the concentrations in the plate column. |
| … MICs could not be read and will be left out | The tab Data, or `mics$problems` in R, lists the rows with the reason. A concentration "not on the plate" usually means that the concentrations belong to another antibiotic: add the column `antibiotic` to the table of plates. |
| Line … has … columns, but the first line names … | In a file separated by commas a decimal comma must stand in quotation marks. Save the file from Excel as a workbook instead. |
| A quotation mark is not closed | Open the file, find the single quotation mark and remove it. |
| The column … holds dates | Add a column with the year and choose it as the group. |
| An MIC written with ≥ could not be read | Check the laboratory's procedure and resolve it with `ge = "previous"` in R (see `?import_mic_table`). |
| group must hold at least two groups | Check the group column and the antibiotic chosen. |
| Not reported: both MIC50 were measured in only … laboratories | Not an error: the plates did not measure the MIC50, so the report compares percentages instead of giving a ratio. |
| No laboratory given: isolates are the units | Add the laboratory column if the data have one. |
