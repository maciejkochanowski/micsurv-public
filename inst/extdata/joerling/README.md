# Tiamulin MIC by period and farm in German swine submissions

Jessica Joerling, Stefanie A. Barth, Karen Schlez, Hermann Willems, Werner Herbst and Christa Ewers released the source measurements in 2018. They studied submitted isolates of *Brachyspira hyodysenteriae* in Germany. The S2 table supplies isolate names, years of isolation, anonymised farms of origin and reported MICs. Laboratory procedures and the tested range appear in the methods and Table 1. [Article](https://doi.org/10.1371/journal.pone.0190928) · [S2 Table](https://doi.org/10.1371/journal.pone.0190928.s005) · [Table 1](https://doi.org/10.1371/journal.pone.0190928.t001)

The source and this adapted data extract can be reused with attribution under CC BY 4.0. The authors collected the data. The micsurv example selects the tiamulin column, transcribes the published dilution labels, creates calendar periods and aggregates measurements by farm for analysis. [Source deposit and licence](https://plos.figshare.com/articles/dataset/Phylogenetic_diversity_antimicrobial_susceptibility_and_virulence_gene_profiles_of_i_Brachyspira_hyodysenteriae_i_isolates_from_pigs_in_Germany/5780334) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

## Inputs

- `isolates.csv` contains all 116 source rows in their original order, with the original isolate ID, year, farm, assigned period and original tiamulin text. One isolate (G502, farm 86) has the published missing code ND and contributes no MIC. It remains in this provenance table.
- `frequencies.csv` contains the 107 nonempty farm-by-period-by-reading cells. Their integer frequencies represent 115 isolates from 99 farms. The early period (1990–2004) has 55 isolates from 53 farms. The later period (2005–2016) has 60 isolates from 47 farms. Farm 31 appears in both periods.
- `panel.csv` gives the published concentration range of 0.016–16 µg/mL and the nominal twofold series using the authors' reported dilution labels. The lower labels are rounded in S2. µg/mL is numerically equivalent to mg/L. The encoding retains 0.016, 0.031 and 0.063 as reported, converts the decimal comma in `0,5` and preserves left and right censoring. For example, 0.063 denotes (0.031, 0.063] mg/L. The printed signs ≤0.016 and >16 each give a one-sided interval.

## Reproduction

The public DOCX snapshot is 22,242 bytes and has SHA-256 `5b5554bb624cda6ef45033f73a0efb68641028382d14eedd829bf446e58f254a`. The conversion script reads only the needed columns. It accepts a local copy with `--source` or downloads the snapshot from Figshare. Run the following from the source package using Python 3.9 or later.

```sh
python inst/scripts/rebuild_joerling.py reproduced-data
```

[Archived S2 DOCX](https://ndownloader.figshare.com/files/10204446)

## Interpretation

The reported comparison describes MIC in submitted isolates in 2005–2016 relative to 1990–2004. It uses farms of origin as the independent sampling units and assumes independence across farms. Most farms contributed isolates in only one period. The estimated ratio can reflect changes in which farms submitted isolates. Comparisons among families assess sensitivity to the assumed AFT distribution. The period split is an analytic choice made for this worked example.
