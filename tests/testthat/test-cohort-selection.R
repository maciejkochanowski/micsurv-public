test_that("the supplied file selects exactly the requested drug before fitting", {
    folder <- system.file("extdata","first_report",package="micsurv")
    d <- read.csv(file.path(folder,"export.csv"),fileEncoding="UTF-8")
    grid <- read.csv(file.path(folder,"panels.csv"))
    panels <- split(grid$mg_L,grid$plate)
    imp <- import_mic_table(d,panels,"value","plate",unit="unit",count="isolates")
    p <- data.frame(period=c(2014,2016),host="Turkey",region="North")
    run <- function(x,...) mic_contrast_report(x,bounds~period+host+region,p,
        "Escherichia coli","Tetracycline",...)
    z <- run(imp)
    expect_equal(z$cohort_flow$observations,c(544,272,272,272))
    expect_equal(z$cohort_flow$records,c(96,48,48,48))
    expect_equal(z$row_audit$row,seq_len(nrow(d)))
    expect_equal(z$row_audit$stage,ifelse(d$plate=="A","model","outside_pair"))
    expect_equal(z$analysis_rows,which(d$plate=="A"))
    expect_equal(z$publication$MIC_ratio,z$table$ratio)
    expect_lte(ncol(z$publication),19)
    expect_match(z$publication$limitation,"independent observations")
    isolates <- d[rep(seq_len(nrow(d)),d$isolates),,drop=FALSE]
    individually <- run(import_mic_table(isolates,panels,"value","plate",unit="unit"))
    expect_equal(individually$cohort_flow$records, c(544,272,272,272))
    expect_equal(individually$table$ratio,z$table$ratio,tolerance=1e-8)
    expect_equal(individually$table$conf.high,z$table$conf.high,tolerance=1e-8)
    ref <- run(import_mic_table(d[d$plate=="A",],panels,"value","plate",unit="unit",count="isolates"))
    expect_equal(z$table$ratio,ref$table$ratio)
    expect_equal(z$table$conf.high,ref$table$conf.high)
    # A problem with the other drug must not invalidate the selected analyses.
    expect_equal(imp$problems$row,96)
    imp$data$ab_local <- imp$data$antibiotic
    imp$data$antibiotic <- NULL
    expect_error(run(imp),"antibiotic_col")
    expect_equal(run(imp,antibiotic_col="ab_local")$publication,z$publication)
    imp$data$ab_local[1] <- NA_character_
    imp$data$isolates[2] <- 0L
    zz <- run(imp,antibiotic_col="ab_local",exclude=c("3"="Duplicate"))
    expect_equal(zz$row_audit$stage[1:3],c("missing_pair_code","zero_frequency","user_excluded"))
    expect_equal(zz$row_audit$reason[3],"Duplicate")
    expect_equal(sum(zz$row_audit$observations[zz$row_audit$stage=="model"]),zz$table$n)
    expect_error(run(imp,antibiotic_col="missing"),"antibiotic_col")
    expect_error(run(imp,organism_col="ab_local",antibiotic_col="ab_local"),"different")
    imp$data$ab_local <- "Other"
    expect_error(run(imp,antibiotic_col="ab_local"),"No source records")
})
