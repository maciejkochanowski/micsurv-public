# Two-drug FDA retail export

This is a projection of the public FDA Retail_Meats worksheet, retaining its original wide drug-specific sign and concentration fields. The 862 distinct recovered E. coli isolates are from ground beef (GB) and pork chops (PC) in 2010 and 2014. Each isolate contributes two measurements, gentamicin and streptomycin. worksheet_row is the original Excel row including its header. Units are mg/L. No farm or laboratory identifier is available. The readout is observational; plate version and year coincide in this two-period subset.

The source is the [FDA workbook](https://www.fda.gov/files/animal%20%26%20veterinary/published/cvm-narms-retail-meats_0.xlsx), SHA-256 a989afc9daa0a41b116425524b1e541fdccb09498d7897423f2fec3d3afeb336. The FDA dictionary uses '=' for a dilution reading. The plate dictionary follows Table 1 of the [2010 report](https://www.fda.gov/media/82822/download?attachment) and Appendix A, Table A1 of the [2014 tables](https://www.fda.gov/media/101395/download?attachment). The 2010 streptomycin plate has only two wells (32 and 64 mg/L). See ../narms_source.md for provenance. US government source data are credited to FDA NARMS.

To regenerate the projection from the workbook, run the installed scripts/rebuild_fda_pair.py WORKBOOK retail.csv using Python and openpyxl. From an ordinary R installation, run

```r
source(system.file("examples","fda_pair.R",package="micsurv",mustWork=TRUE))
replicate_fda_pair("fda-results")
```

This writes a short table, full diagnostics, before/after counts and original worksheet-row decisions for each antibiotic.

The 0.4.7 projection retains the original ISOLATE_ID. Within this fixed workbook and selected drug, worksheet_row identifies a measurement. Multiple workbook revisions require a version or source key in the mapping. The example records the broth microdilution method and exports the grids separately for each year.
