# The three comparisons of the article

Three tables of counts hold the readings of the comparisons that the article on micsurv prints. One row is one reading of one laboratory in one year, with the number of isolates (`n`). The tables hold no isolate identifiers and no recorded categories. The vignette `article_examples` runs the three comparisons from these tables.

| Table | Rows | Isolates | SHA-256 |
|---|---|---|---|
| `narms_efaecalis_pigs_tetracycline_2017_2019.csv` | 11 | 947 | `60d27928394a3a4d77d1bf7df149998c789c535841c1daefe075d5e06aaf9359` |
| `fda_dogs_spseud_erythromycin_2019_2020.csv` | 237 | 2,941 | `3861f5639ac1197c6f96b3cf2a5b48cb61289e02481a92841fb9f6abc109d327` |
| `fda_dogs_spseud_cefovecin_2023_2024.csv` | 566 | 3,769 | `1c5feeed85fe7f67e967725432d263e7720447244b1d2edc69359f7b04cd8634` |

Columns: `organism`, `antibiotic`, `laboratory` (dogs only), `year`, `plate` (the concentrations of the plate in mg/L, separated by spaces), `reading` (as recorded: `<=1`, `2`, `>32`) and `n`. Rows are sorted by laboratory, year and reading.

## Sources

| Table | Source | Location |
|---|---|---|
| Pigs | US Food and Drug Administration, National Antimicrobial Resistance Monitoring System, isolate-level data, food producing animals, cecal 2013-present (`CVM-NARMS-Cecal.xlsx`, downloaded 2026-12-21) | [Integrated Reports/Summaries](https://www.fda.gov/animal-veterinary/national-antimicrobial-resistance-monitoring-system/integrated-reportssummaries) |
| Dogs | US Food and Drug Administration, 2017-2024 Animal Pathogen AMR Data, Vet-LIRN and NAHLN laboratories (downloaded in December 2026) | [2017-2024 Animal Pathogen AMR Data](https://www.fda.gov/animal-veterinary/national-antimicrobial-resistance-monitoring-system/2017-2024-animal-pathogen-amr-data) |

The FDA states that, unless otherwise noted, the contents of its website are not copyrighted and may be used freely, and that credit to the FDA as the source is appreciated. [Website Policies](https://www.fda.gov/about-fda/about-website/website-policies), section "Linking to or Copying Information on the FDA Website", read 2026-12-24.

## Pigs: tetracycline in *Enterococcus faecalis*

The source file holds 74,701 isolate records, 2,672 of them *E. faecalis* from swine. The table holds the tetracycline readings of 2017 (306 isolates), 2018 (320) and 2019 (321), with the signs of the file (`=`, `<=`, `>`). The plate is the one that the readings of 2013 to 2023 show: every twofold concentration from 1 to 32 mg/L.

## Dogs: erythromycin and cefovecin in *Staphylococcus pseudintermedius*

The source file holds 533,831 readings, 284,118 of them for this species, from 13,461 isolates (sample number and year). It records the state and the network (Vet-LIRN or NAHLN) of each isolate. One state in one network is counted as a laboratory, which gives 50 laboratories; the column `laboratory` holds the state and the network.

- A comparison of two years keeps the laboratories that have readings in both years: for erythromycin in 2019 and 2020, 2,941 of 2,986 isolates in 38 of 41 laboratories; for cefovecin in 2023 and 2024, 3,769 of 3,827 isolates in 40 of 47 laboratories.
- The source records readings, not plates. The plate of a laboratory is taken as the concentrations found among its readings of the antimicrobial in the two years, between the largest value recorded with `<=` and the smallest value recorded with `>`. Readings below or above this range are read as `<=` and `>` of its ends. No concentration is added that no reading shows.
- A concentration written with two decimals is read as the twofold value (0.06 as 0.0625). A reading recorded with `>=` is read as `>` half its value.

## Reproduction

`115_vignette_counts.R` in Additional file 2 of the article writes the three tables from the isolate tables that the article analyses, and the scripts of its printed examples analyse the isolates in the order of these tables. A permutation p value depends on the order of the rows, so the vignette prints the p values of the article.
