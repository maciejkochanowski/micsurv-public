---
title: "micsurv: user manual for the R package and the app"
subtitle: "Additional file 3"
---

# What micsurv is for

A laboratory tests the same bacterium every year and wants to know whether its susceptibility has changed. The usual answer is a percentage of resistant isolates. That percentage moves only when isolates cross the breakpoint, so it is silent about everything that happens below it. The MICs, which the laboratory has already measured, tell more.

The example used in this manual shows how much more. In 2019 and 2020, 38 laboratories tested 2,941 isolates of *Staphylococcus pseudintermedius* from dogs against erythromycin. The percentage resistant was 40.6% and then 39.0%, and MIC50 and MIC90 were the same in both years. By these measures nothing happened. Yet in the 34 laboratories whose plates could tell, the isolates with an MIC above 0.25 mg/L went from 52.9% to 60.1%: among isolates that are not resistant, the MICs had risen. micsurv finds such a change, tests it, and writes it up in a report of a few pages that a colleague can read without statistics.

The report answers seven questions, in the order in which a microbiologist would ask them:

1. Did the plate measure the MIC, or only a limit such as ≤0.25 or >4?
2. Can the two groups be compared on the plates that were used?
3. By how many dilutions do the MICs differ?
4. At which concentration do they differ?
5. Did all MICs move, or did isolates with high MICs become more common?
6. Could the test, or a single laboratory, have made the difference?
7. Did the change last?

The groups are often two years, but they may as well be two host species, two regions or two farms.

micsurv comes as an R package, for those who work in R, and as an app for the web browser, for those who do not. Both are built from one source code, github.com/maciejkochanowski/micsurv, and the app calls the functions of the package. With the same data and settings they therefore write the same file, byte for byte. Choose whichever suits you; a colleague can repeat your result with the other.

# How it works

An MIC is the lowest concentration that stopped growth, and a plate holds only some concentrations. An MIC of 4 mg/L on a plate with 2 and 4 mg/L means that the isolate grew at 2 and not at 4, so the true value lies between them. A result of >4 mg/L says that the isolate grew in the last well, and nothing more. micsurv keeps every result as what it is, an interval or a limit. No number is invented for ≤0.25 or >4, and no isolate is thrown away because its MIC fell outside the plate.

The two groups are then compared at every concentration of the plate. At each of them the question is simple: what percentage of isolates has a higher MIC? The breakpoint is one of these concentrations, and the others show what happens above and below it. Looking at several concentrations gives chance several opportunities, so the report uses one p value that allows for all of them. It comes from permutations: the group labels are exchanged thousands of times, and the observed difference is set against the differences that arise by chance alone.

Laboratories differ in their patients, plates and habits. If one laboratory with many resistant isolates sends twice as many in the second year, the overall percentage rises although nothing changed in any laboratory. micsurv therefore compares the groups within laboratories and then combines the laboratories. With six or more laboratories that hold both groups, the laboratory is also the unit of the test, so the result speaks for laboratories in general. With two to five, the isolates are the units and the result speaks for these laboratories; the report says which of the two applies.

Finally, repeated tests of one strain commonly differ by one dilution. The report says whether the difference is larger than that, and results of a quality control strain, when you have them, show whether the test itself has moved.

# Getting started

## In the browser, without installing anything

Open https://maciejkochanowski.github.io/micsurv/. The app loads in up to a minute and then works on your own computer: the MICs are not sent anywhere. Choose one of the three examples, press "Make the report", and you have seen what the tool does. Part B explains the steps.

## In R

micsurv needs R 4.1 or later.

```r
install.packages(c("remotes", "shiny", "readxl"))
remotes::install_github("maciejkochanowski/micsurv")
```

The packages survival and lpSolve are installed with it; shiny is needed for the app and readxl for Excel workbooks. From the source archive, in the folder that holds it:

```r
install.packages(c("survival", "lpSolve", "shiny", "readxl"))
install.packages("micsurv_0.7.2.tar.gz", repos = NULL, type = "source")
```

`micsurv::run_micsurv_app()` then opens the same app on your computer.

# Preparing the data

You need two things: the MICs, and the concentrations that were on the plates. Both can stay as the laboratory keeps them. micsurv reads Excel workbooks and text files separated by commas, semicolons or tabs, with decimal points or decimal commas, so a CSV file saved by a Polish or German Excel is read as it is. The quickest start is the template, a workbook with one sheet for the MICs and one for the plates. The app offers it for download, and the package keeps it in `system.file("extdata", "template", package = "micsurv")`.

## The MICs

The table has one row per result. Its columns may have any names, because you say which column holds what.

| Column | Content | Needed |
|---|---|---|
| MIC | The MIC as recorded, with its sign: `<=0.25`, `0.5`, `>4` | yes |
| sign | The sign, when it stands in its own column | no |
| plate | The name of the plate, or the list of its concentrations, such as `0.25 0.5 1 4` | when there are several plates |
| group | The year, host species, region or other group | yes |
| laboratory | The laboratory that tested the isolate | strongly advised |
| antibiotic | The antibiotic | when there are several |
| isolate | The number of the isolate, to find repeated results | no |
| number of isolates | How many isolates a row stands for | when rows are counts |
| organism | The species, used in the title | no |

Many laboratories keep one row per isolate and one column per antibiotic. Such a table is read as well; an empty cell means that the antibiotic was not tested.

A comparison of years needs a column with the year. If the file has only the date of isolation, add one.

## The plates

The tested concentrations decide what a result means, so micsurv asks for them. Give them in a second file, or in a sheet named Plates, with the columns `plate` and `mg_L` and one row per concentration. When the range depends on the antibiotic, as on most commercial plates, add the column `antibiotic`. When the plate column of the MICs already lists the concentrations, no second table is needed. Laboratories and years may use different plates: each isolate is judged by its own.

The example files of this manual, `mics.csv` and `plates.csv`, are in `system.file("extdata", "app_example", package = "micsurv")`:

```
laboratory,year,antibiotic,plate,mic,isolates
Alabama / NAHLN,2019,erythromycin,ERY-01,<=0.25,13
Alabama / NAHLN,2019,erythromycin,ERY-01,0.5,9

plate,mg_L
ERY-01,0.25
ERY-01,0.5
```

## The breakpoint

EUCAST writes that an isolate is resistant above a concentration (R > 4), CLSI that it is resistant at a concentration or more (R ≥ 8). On a twofold scale these two describe the same isolates. In the app you enter the number as your guideline gives it and choose the convention. In R the breakpoint is always the highest MIC that is not resistant, here 4. An ECOFF is entered in the same way as a EUCAST breakpoint.

## Results written as < or ≥

A result such as <0.25, where 0.25 mg/L is the lowest concentration of the plate, is read as ≤0.25, and the report counts these results.

Some instruments write ≥8 for an isolate that grew in every well of a plate that ends at 8 or at 4 mg/L. Others use the sign differently, so micsurv does not guess. If this is what ≥ means in your laboratory, tick the box that the app shows for such a file, or use `ge = "previous"` in R. The result is then read as above 4 mg/L, and the original text is kept.

# Part A. The R package

## Step 1: read the MICs and the plates

`read_mic_table()` takes the two files and the names of the columns. Print the result before going on, because it shows at a glance how much the plates measured (Fig. A1). In the example, 459 of the 2,941 isolates (15.6%) have an MIC inside the tested range; for the others the plate gave only a limit. This is common in surveillance, and it is the reason why an average of MICs misleads here.

```r
library(micsurv)
folder <- system.file("extdata", "app_example", package = "micsurv")
mics <- read_mic_table(file.path(folder, "mics.csv"), file.path(folder, "plates.csv"),
                       value = "mic", panel = "plate", laboratory = "laboratory",
                       antibiotic = "antibiotic", count = "isolates")
mics
```

![Fig. A1. Reading the MICs in the R console. For every plate the import reports how many isolates lie at or below its lowest concentration, inside its tested range and above its highest concentration.](img/r-01-import.png){width=100%}

An Excel workbook is read in the same way; `sheet` and `plate_sheet` name its sheets. For a table with one column per antibiotic, `wide` names these columns:

```r
mics <- read_mic_table("isolates.xlsx", "isolates.xlsx", plate_sheet = "Plates",
                       panel = "plate", laboratory = "laboratory",
                       wide = c("ampicillin", "gentamicin"))
```

No result disappears without a word. A file that cannot be read to its end stops with the line named, and a single MIC that cannot be read, such as a typing error, is counted in a warning and listed in `mics$problems` with the reason.

## Step 2: make the report

`mic_report()` compares the two groups. Printing the result gives the conclusion and the seven answers in the console (Fig. A2), and `write_mic_report()` writes the full report as one HTML file, which opens in any browser.

```r
report <- mic_report(mics, group = "year", reference = "2019", comparison = "2020",
                     laboratory = "laboratory", breakpoint = 4, seed = 1,
                     organism = "Staphylococcus pseudintermedius",
                     date = "2027-01-02")
report
write_mic_report(report)
```

![Fig. A2. The conclusion and the seven answers in the R console, and the call that writes the HTML report.](img/r-02-report.png){width=100%}

`group` names the column with the groups, and `reference` and `comparison` the two that are compared. If the column holds more years, the others show whether the change lasted. `laboratory` keeps the comparison within laboratories, and `breakpoint` adds the percentages resistant. Two arguments make the report repeatable: `seed` fixes the permutations and `date` the date printed on it. Without a file name, `write_mic_report()` names the file after the antibiotic and the groups, here `micsurv-erythromycin-2020-vs-2019.html`.

Results of a quality control strain are read with `read_mic_table()` from a file with the same columns and given in `control`.

## Several antibiotics

When the data hold several antibiotics, `antibiotic` names the column and `drug` the one reported. The others are then compared too, because a shift of the test would often move several of them together. A loop writes one report for each:

```r
for (drug in unique(mics$data$antibiotic)) {
  report <- mic_report(mics, group = "year", reference = "2023", comparison = "2024",
                       antibiotic = "antibiotic", drug = drug, laboratory = "laboratory")
  write_mic_report(report)
}
```

Breakpoints differ between antibiotics, so add `breakpoint` from a table of your own if you want the percentages resistant.

## Going further

The report is built from functions that can be used one by one: `mic_compare()` for the comparison at every concentration, `mic_identification_report()` for the ratio of the MICs, `mic_series_scan()` for a series of years and `mic_category_check()` for what S/I/R shows. Their results are kept in the report (`report$compare`, `report$model`, `report$series`), and every function has a help page with examples, such as `?mic_report`.

# Part B. The app

The window has three steps on the left and the results on the right (Fig. B1). It is the same in the browser version and in the one opened from R.

![Fig. B1. The app after opening. Left: the three steps (data, columns, comparison). Right: the status line and the tabs Report, Data and R code.](img/app-01-start.png){width=100%}

## Step 1: data

Start with an example, or choose "Your own file" and upload the MICs and the tested concentrations (Fig. B2). The line at the top right answers at once: how many MICs were read, and how many of them lie inside the tested range. MICs that could not be read are counted in a line above it with the most frequent reason, and the tab Data lists them (Fig. B3).

![Fig. B2. The example files uploaded. The status line confirms that 2,941 MICs were read.](img/app-02-own-file.png){width=100%}

![Fig. B3. The tab Data: the import report and the first rows of the file.](img/app-03-data-tab.png){width=100%}

## Step 2: columns

The app recognises the usual column names, so often there is only something to check here (Fig. B4). When the file has one column per antibiotic, say so at the top of the step and mark these columns. Name the laboratory if you can, since this is what separates a change in the bacteria from a change in who sent the isolates.

![Fig. B4. The columns of the file assigned to their roles.](img/app-04-columns.png){width=100%}

## Step 3: comparison

Choose the antibiotic and the two groups, and enter the breakpoint (Fig. B5). In the example it is entered as CLSI writes it, 8 mg/L or more, and the app shows the value it uses, 4 mg/L. A file with results of a control strain may be added. Organism, title, author and date appear in the report; permutations and seed can stay as they are. Press "Make the report".

![Fig. B5. The comparison: 2020 against 2019, resistant at 8 mg/L or more.](img/app-05-comparison.png){width=100%}

## Step 4: the report

The report appears in less than a minute (Figs B6 and B7). Three buttons above it save the work: the report as one HTML file, the comparison at every concentration as a CSV table for your own figures, and the R code. If you change a setting later, the app reminds you that the report shown was made before the change.

![Fig. B6. The report in the app.](img/app-06-report.png){width=100%}

![Fig. B7. The seven answers further down the same report.](img/app-07-report-answers.png){width=100%}

The R code (Fig. B8) is the full record of the analysis. Run in the folder with the uploaded files, it writes the same report again, so you can attach it to a paper, send it to a colleague or use it as the start of your own script.

![Fig. B8. The tab R code: the calls that the app ran, ready to be repeated in R.](img/app-08-code.png){width=100%}

# Reading the report

The report is one file without outside links. It can be sent by e-mail, archived, or printed from the browser on A4 paper (File, Print, Save as PDF).

## The result

The header says what was compared (Fig. R1).

![Fig. R1. The header of the report.](img/report-00.png){width=100%}

The first page is enough for most readers (Fig. R2). The box gives the finding in plain words. The table sets the groups side by side: isolates, MIC50, MIC90, the percentage of MICs inside the tested range, the percentage resistant, and the percentage above the concentration where the groups differ most. Figure 1 of the report shows all the MICs, and the seven answers follow. Blue marks what points to a difference.

In the example the box says that more isolates had an MIC above 0.25 mg/L in 2020, 60.1% against 52.9%, and that no difference was shown in the percentage resistant. The fifth answer draws the conclusion: the MICs rose among isolates that are not resistant. The sixth adds that they rose in 23 of 34 laboratories, so no single laboratory carries the change, and that the difference is not shown to exceed one dilution.

![Fig. R2. The result: the conclusion, the two groups side by side, their MICs and the seven answers.](img/report-01.png){width=75%}

## Where do the MICs differ?

This section shows the comparison at every concentration (Fig. R3). Read the figure from left to right: each pair of points gives the percentage of isolates whose MIC lies above that concentration. A shaded concentration is one at which a difference was shown. The table gives the same percentages, and the difference within laboratories beside the overall one. When the two differ, the laboratories contributed unequal numbers of isolates to the two groups, and the difference within laboratories is the one to trust.

![Fig. R3. The comparison at every tested concentration.](img/report-02.png){width=100%}

## Is it one laboratory?

Every laboratory with both groups has a line from the first group to the second (Fig. R4). When most lines point the same way, the change is general. When one long line stands out among short ones, look into that laboratory first.

![Fig. R4. The comparison in every laboratory.](img/report-03.png){width=100%}

## By how many dilutions?

A ratio of 2 means that the MICs are one twofold dilution higher. Such a number makes sense only when the plates measured the middle of both groups, that is both MIC50. Where they did, the report gives the ratio with its 95% confidence interval. Where they did not, as in the example, it says why, and shows the range that the MICs themselves allow (Fig. R5). The comparison of percentages above stands on its own either way.

![Fig. R5. The ratio of the MICs.](img/report-04.png){width=100%}

## Did it last?

With more than two years in the data, a figure shows all of them, and the report says whether the change held, held in part or went back. Judge the size of the change against the ups and downs between the other years in the figure: a change that stands out from them is the one to rely on. For groups such as host species the figure shows every group, without a judgement on time.

## The data and the plates

Before you act on a result, look here (Fig. R6). The table counts, for both groups, the results in the data, those left out, the laboratories, the isolates from laboratories that hold one group only, and repeated results of one isolate when the isolates are numbered. Below it the report points out what deserves a second look: results missing more often in one group, two spellings of what may be one laboratory, a breakpoint that is not on the plate. Nothing is removed silently; you decide. The next section counts the isolates at the lower end, inside and at the upper end of the plates, and says which plates the groups share.

![Fig. R6. The check of the data.](img/report-05.png){width=100%}

## How this report was made

The last section describes the methods, gives the R code, and records the versions of micsurv and R, the seed and a checksum of the MICs compared (Fig. R7). Anyone with the data can repeat the report and confirm that nothing has changed.

![Fig. R7. The methods and the code that repeats the report.](img/report-07.png){width=100%}

# Describing the result in a paper

A sentence on the result needs the two percentages, the concentration, the p value and the number of laboratories. For the example: "In the 34 laboratories whose plates all included 0.25 mg/L, the percentage of isolates with an erythromycin MIC above this concentration was 52.9% in 2019 and 60.1% in 2020 (p = 0.021, permutation test over all tested concentrations with the laboratory as the unit); no difference was shown in the percentage resistant in all 38 laboratories (40.6% and 39.0%)." Name the version of micsurv, and add the report and the R code as supplementary files.

# When something goes wrong

| Message | What to do |
|---|---|
| The plate … does not list concentrations | Give the table of tested concentrations with the columns `plate` and `mg_L`, or put the concentrations in the plate column. |
| … MICs could not be read and will be left out | The tab Data, or `mics$problems` in R, lists them with the reason. A concentration "not on the plate" usually belongs to another antibiotic: add the column `antibiotic` to the table of plates. |
| The sign >= is ambiguous | Check how your laboratory uses ≥, then tick the box in the app or use `ge = "previous"` in R. |
| Line … has … columns, but the first line names … | In a file separated by commas a decimal comma must stand in quotation marks. Save the file from Excel as a workbook instead. |
| A quotation mark is not closed | Open the file, find the single quotation mark and remove it. |
| The column … holds dates | Add a column with the year and choose it as the group. |
| There is no group … in the column … | The message lists the groups that the column holds; check the spelling. |
| No laboratory has isolates of both … and … | Each laboratory tested one group only, so a difference between groups cannot be told from one between laboratories. Add laboratories that tested both, or leave the laboratory out and compare the isolates as they are. |
| All … isolates have the same result | There is nothing to compare; a plate with a wider range would be needed. |
| Not reported: both MIC50 were measured in only … laboratories | Not an error. The plates did not measure the middle of both groups, so the report compares percentages instead of giving a ratio. |
| … is not among the tested concentrations | Check the breakpoint and its convention, EUCAST or CLSI. |
