# NARMS Retail Meats 2014

The packaged CSV contains exact measurement frequencies for *Escherichia coli* and gentamicin in two US retail meat categories in 2014. It was generated from the FDA workbook, with one distinct isolate from each included sample. The FDA archive labels this retail snapshot as last updated 2024-09-27. The source files were accessed 2026-12-10.

| Source | Location | SHA-256 of downloaded file |
|---|---|---|
| FDA NARMS Retail Meats, worksheet `Retail_Meats` | [Original XLSX](https://www.fda.gov/files/animal%20%26%20veterinary/published/cvm-narms-retail-meats_0.xlsx) | `a989afc9daa0a41b116425524b1e541fdccb09498d7897423f2fec3d3afeb336` |
| NARMS data dictionary | [Dictionary XLSX](https://www.fda.gov/media/110404/download?attachment) | `afad031dc0aaa0bc0faf4e38c7954cf78d232de6a33830c077fd5417e3212dff` |
| 2014 NARMS integrated data tables, Table 62a, PDF page 154 | [Report PDF](https://www.fda.gov/media/101395/download?attachment) | `d9edfd9b0ca7b3298cbe241041771db779bd0e1796f3f4824f871a2b613f2e81` |

The FDA lists the source workbooks, dictionary and historic reports together. [Integrated Reports/Summaries](https://www.fda.gov/animal-veterinary/national-antimicrobial-resistance-monitoring-system/integrated-reportssummaries)

## Cohort and coding

Of 16,340 records with `YEAR=2014`, 960 had `GENUS_NAME=Escherichia` and `MEAT_TYPE` equal to `GB` or `PC` (480 each). In each category 275 records had `GROWTH=NO`. All 410 positive records had `SPECIES=coli`, plate `CMV3AGNF`, a gentamicin result and distinct nonmissing isolate and sample IDs. None needed deduplication. The packaged data retain only counts by product, sign and concentration.

- `GB` covers the workbook's ground beef category, including 203 entries labelled Ground Beef and two labelled Beef Patties in `CUTS`.
- `PC` is the code present in the workbook for the 205 Pork Chop entries in `CUTS`. The dictionary lists the abbreviation PK. The analysis uses the observed workbook code, independently checked against the report totals.
- `GEN Sign` and `GEN` jointly define a reported MIC. The unshaded gentamicin cells in Table 62a identify the panel in µg/mL, numerically equal to mg/L: 0.25, 0.5, 1, 2, 4, 8 and 16. The printed 32 column is a shaded overflow category. The workbook explicitly records the corresponding sign and threshold as >16.
- The CSV retains the original operators. The R example maps `=` to a plain dilution reading. Records with `GROWTH=NO` had no recovered isolate and do not enter the MIC distribution. They are distinct from a left-censored MIC on a recovered isolate.

## Verification and reproduction

The five nonempty categories are ≤0.25, 0.5, 1, 2 and >16 mg/L. Percentages in Table 62a for these cells are 0.5, 42.0, 54.6, 2.4 and 0.5 for retail ground beef and 1.0, 31.7, 57.1, 8.3 and 2.0 for retail pork chops. Dividing the workbook counts by 205 and rounding to one decimal reproduces both published rows.

To regenerate the CSV, download the pinned workbook above and run `python rebuild_narms.py cvm-narms-retail-meats_0.xlsx frequencies.csv` with Python 3 and openpyxl (verified with 3.1.5). The installed script is located by `system.file("scripts", "rebuild_narms.py", package = "micsurv")`. It validates the source hash, expected cohort, unique IDs and observed panel before writing. The bundled CSV and all R analyses run offline. The analytic subset carries no farm or testing-laboratory IDs. Location of purchase alone does not identify a farm or testing laboratory.

## 2010–2014 trend extract

The companion CSV `narms_ecoli_gentamicin_2010_2014.csv` uses the same pinned FDA workbook, organism, drug, meat codes and inclusion rules. Each row gives the count of distinct samples with a given year, product, US state of purchase, plate, recorded sign and concentration. Of 4,760 records in the two products and selected genus, 2,670 had no recovered isolate. The 2,090 included isolates and samples all have distinct IDs. Year totals from 2010 through 2014 are 452, 361, 432, 435 and 410. All cohorts come from GA, MD, OR and TN. The 2014 extract agrees cell by cell with the earlier example after aggregation.

There were 452 CMV1AGNF, 1,103 CMV2AGNF and 535 CMV3AGNF readings. Two plates were used in 2013. The tested gentamicin range was 0.25–16 mg/L for all three versions. Table 1 in the 2010 and 2012 FDA retail meat reports and Table A1 in the 2014 integrated data tables document the ranges. The study grids use doubling dilutions throughout. [2010 FDA report](https://www.fda.gov/media/82822/download?attachment) · [2012 FDA report](https://www.fda.gov/media/91498/download?attachment) · [2014 FDA data tables](https://www.fda.gov/media/101395/download?attachment)

Rebuild with `python rebuild_narms.py cvm-narms-retail-meats_0.xlsx annual.csv --trend`. The R example uses additive product and state effects, a common scale and either categorical year or a linear year term. Annual crude summaries use the observed product and state mix. The descriptive cutoff of 1 mg/L separates observed readings unambiguously on each plate. Report it as an exceedance threshold. CIs condition on independent isolates. These data describe positive surveillance samples in four states; changing sampling, laboratory practice or sample mix can influence the year contrasts.

## Observed panel change for streptomycin

The two-period streptomycin extract uses the same source, inclusion rules and de-duplicated product/state cohorts as the gentamicin example, restricted to 2010 and 2014. It retains the workbook's STR Sign and STR fields. In 2010 plate CMV1AGNF tested 32 and 64 mg/L (FDA retail report Table 1). In 2014 CMV3AGNF tested 2, 4, 8, 16, 32 and 64 mg/L (integrated tables, Appendix A Table A1). Regenerate with `python rebuild_narms.py workbook.xlsx narms_ecoli_streptomycin.csv --panel-change`. The two grids encode the instrument bounds. Year and plate version coincide in this subset, so an independent assay-related shift cannot be estimated. Covariates refer to meat product and state of purchase. The two samples contain 452 and 410 isolates. [2010 report](https://www.fda.gov/media/82822/download) · [2014 report](https://www.fda.gov/media/101395/download)
