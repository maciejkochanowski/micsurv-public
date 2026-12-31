# Run inside an empty analysis directory after installing micsurv.
library(micsurv)
folder <- system.file("extdata", "first_report", package="micsurv", mustWork=TRUE)
readings <- read.csv(file.path(folder,"export.csv"), fileEncoding="UTF-8")
dictionary <- read.csv(file.path(folder,"panels.csv"))
panels <- split(dictionary$mg_L, dictionary$plate)
readings$period <- factor(readings$period)
read_mic <- function(...) import_mic_table(readings, panels, value="value", panel="plate",
    unit="unit", count="isolates", by=c("plate","period"), ...)
first <- read_mic()
print(first$problems)
# Inspect the actual source record and the matching SOP before enabling this rule.
problem <- first$problems
stopifnot(nrow(problem)==1L, problem$reason=="ambiguous_ge",
          problem$panel_id=="B", problem$raw_value=="\u226516")
clean <- read_mic(ge="previous", ge_reference=data.frame(panel_id="B", mg_L=16,
    antibiotic="Gentamicin", sop="Training SOP B-16", revision="1"))
profiles <- data.frame(period=c("2014","2016"), host="Turkey", region="North")
report <- mic_contrast_report(clean, bounds ~ period + host + region, profiles,
    organism="Escherichia coli", antibiotic="Tetracycline", uncertainty="model",
    organism_col="organism", antibiotic_col="antibiotic")
print(report)
write.csv(report$publication,"adjusted-MIC.csv",row.names=FALSE, fileEncoding="UTF-8")
write.csv(report$table,"adjusted-MIC-details.csv",row.names=FALSE)
write.csv(report$cohort_flow,"cohort-counts.csv",row.names=FALSE)
write.csv(report$row_audit,"source-decisions.csv",row.names=FALSE)
write.csv(first$problems,"import-review.csv",row.names=FALSE, fileEncoding="UTF-8")
write.csv(report$quantiles,"profile-quantiles.csv",row.names=FALSE)
write.csv(report$families,"family-sensitivity.csv",row.names=FALSE)
