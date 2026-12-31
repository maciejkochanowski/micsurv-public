test_that("a second FDA import leaves the cohort, ratio and both limits unchanged", {
    path <- system.file("extdata","fda_export",package="micsurv")
    d <- read.csv(file.path(path,"retail.csv"),check.names=FALSE)
    plates <- subset(read.csv(file.path(path,"panels.csv")),drug=="Gentamicin")
    d$year <- factor(d$YEAR)
    run <- function(dat) {
        i <- import_mic_table(dat,split(plates$mg_L,plates$plate),"GEN","PLATE",
             operator="GEN Sign",source="FDA",default_unit="mg/L",
             isolate_id="ISOLATE_ID",measurement_id="worksheet_row")
        mic_contrast_report(i,bounds~year+MEAT_TYPE+STATE,
            data.frame(year=c("2010","2014"),MEAT_TYPE="GB",STATE="GA"),
            "Escherichia coli","Gentamicin",single_pair=TRUE)
    }
    a <- run(d)
    b <- run(rbind(d,d))
    expect_equal(a$table$n,862)
    expect_equal(b$table$n_unique_isolates,862L)
    expect_equal(b$table$n_duplicate_imports,862L)
    expect_equal(b$table[c("ratio","conf.low","conf.high")],a$table[c("ratio","conf.low","conf.high")])
    expect_equal(b$table$ratio,1.23319418,tolerance=1e-7)
    expect_equal(b$row_audit$duplicate_of[863:1724],1:862)
    expect_match(b$publication$limitation,"same tested concentrations")
})

test_that("the measurement key never silently resolves conflicts or real retests", {
    d <- data.frame(strain=rep(1:24,each=2),assay=rep(c("a","b"),24),
        keep=rep(c(TRUE,FALSE),24),lab="L1",group=rep(0:1,each=24),panel="A",
        mic=rep(c(".25","1","2","4","1","2"),8))
    fit <- function(d,primary="keep",assay="assay",within=NULL,cluster=NULL,method="model") {
        i <- import_mic_table(d,list(A=2^(-2:2)),"mic","panel",default_unit="mg/L",
            isolate_id="strain",measurement_id=assay,primary=primary,repeat_within=within)
        mic_contrast_report(i,bounds~group,data.frame(group=0:1),"org","drug",
            single_pair=TRUE,cluster=cluster,uncertainty=method)
    }
    z <- fit(rbind(d,d))
    expect_equal(z$table$n,24)
    expect_equal(z$table$n_secondary_tests,24)
    expect_equal(z$table$n_duplicate_imports,48)
    expect_equal(sum(z$row_audit$technical_repeat),24)
    expect_equal(z$table$n_distinct_source_readings,48)
    expect_error(fit(d,NULL),"Repeated isolate")
    d2 <- rbind(d,d[1,]);d2$mic[nrow(d2)] <- "2"
    expect_error(fit(d2),"Conflicting records")
    d2 <- d;d2$keep[1] <- FALSE
    expect_error(fit(d2),"exactly one")
    d2 <- d;d2$assay[1] <- NA_character_
    expect_error(fit(d2),"Missing identity")
    d2 <- d;d2$lab[d2$assay=="b"] <- "L2";d2$keep <- TRUE
    expect_error(fit(d2,within="lab"),"whole-cluster")
    expect_error(fit(d2,within="lab",cluster="lab",method="cluster_jackknife_t"),"one independent cluster")
    expect_error(fit(d,assay="strain"),"distinguish")
})

test_that("optional median comparison retains both CI methods and unavailable estimates", {
    skip_if_not_installed("ctqr");skip_if_not_installed("pch")
    path <- system.file("extdata","first_report",package="micsurv")
    d <- read.csv(file.path(path,"export.csv"),fileEncoding="UTF-8")
    grid <- read.csv(file.path(path,"panels.csv"))
    imp <- import_mic_table(d,split(grid$mg_L,grid$plate),"value","plate",unit="unit",count="isolates")
    r <- mic_contrast_report(imp,bounds~period+host+region,data.frame(period=c(2014,2016),
        host="Turkey",region="North"),"Escherichia coli","Tetracycline",median_breaks_log2=c(-8,0,8))
    expect_equal(r$median_comparison$AFT_low,r$table$conf.low)
    expect_equal(r$median_comparison$median_status,"individual_records_required")
    expect_equal(r$median_comparison$median_low,NA_real_)
    expect_equal(r$median_comparison$median_method,"cluster_bootstrap")
})
