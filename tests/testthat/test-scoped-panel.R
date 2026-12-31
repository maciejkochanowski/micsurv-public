test_that("a procedure applies only to its documented source measurements", {
    d <- data.frame(mic=c(">=16",">=8","16",">=16",">=16",">=16","<=8",">=16"),
        sign=c("","",">=","","","","",""), drug=c("G","G","G","T","G","G","G","G"),
        plate=c("B","B","B","B","A","B","B","B"), lab=c(rep("X",5),"Y","X","X"),
        technique=c(rep("M",7),"N"))
    rules <- data.frame(panel_id="B",mg_L=16,sop="B-16",revision="1",
                        antibiotic="G",laboratory="X",test_method="M")
    grid <- list(A=c(4,8,16),B=c(4,8,16))
    apply <- function(ref,...) import_mic_table(d,grid,"mic","plate",operator="sign",
        default_unit="mg/L",ge="previous",ge_reference=ref,laboratory="lab",
        test_method="technique",...)
    a <- apply(rules)
    expect_equal(a$problems$row,c(2L,4L,5L,6L,8L))
    expect_equal(a$data$bounds$left[c(1,3,7)],c(8,8,0))
    expect_equal(a$data$bounds$right[c(1,3,7)],c(Inf,Inf,8))
    expect_equal(a$ge_audit$row, c(1:6,8))
    expect_equal(a$ge_audit$sop[a$ge_audit$status=="documented"],c("B-16","B-16"))
    expect_true(all(is.na(a$data$bounds$left[a$problems$row])))
    expect_true(all(apply(c(B="B-16"))$ge_audit$status=="ambiguous_ge"))
    expect_true("documented_panel_wide" %in% apply(c(B="general",A="all"),ge_panel_wide=TRUE)$ge_audit$status)
    conflict <- apply(rbind(rules,transform(rules,revision="2")))
    expect_equal(conflict$ge_audit$status[c(1,3)],rep("conflicting_ge_rules",2))
    expect_true(all(is.na(conflict$data$bounds$left[c(1,3)])))
    expect_true(all(apply(rules[setdiff(names(rules),"antibiotic")])$ge_audit$status=="ambiguous_ge"))
})

test_that("inline readings and external panels follow the original row index", {
    d <- data.frame(mic=c("1","2","4",">4","2","4",">4","1"),
                    group=rep(0:1,each=4),n=c(1,0,2,1,1,1,1,1),lab=1:8)
    grids <- lapply(1:8,function(i) if(i %% 2) c(.5,1,2,4) else c(1,2,4))
    d$b <- mic_to_interval(d$mic,panel=grids)
    d$mic[2] <- "not measured"
    grids[[2L]] <- -1
    for (i in list(1:8,c(3,8,5,1,6,2,4,7))) {
        dat <- d[i,,drop=FALSE]
        panels <- grids[i]
        a <- fit_micsurv(mic_to_interval(mic,panel=panels)~group,dat,count=n,cluster=lab)
        b <- fit_micsurv(b~group,dat,count=n,cluster=lab)
        expect_equal(coef(a),coef(b))
        expect_equal(a$analysis_rows,b$analysis_rows)
        expect_equal(nobs(a),sum(dat$n))
        expect_identical(a$bootstrap$cluster_id,b$bootstrap$cluster_id)
    }
    expect_error(fit_micsurv(mic_to_interval(mic,panel=grids[-1L])~group,d,count=n),"per original row")
})

test_that("a published summary pairs the MIC90 estimate with observed resolution", {
    folder <- system.file("extdata","first_report",package="micsurv")
    d <- read.csv(file.path(folder,"export.csv"),fileEncoding="UTF-8")
    grid <- read.csv(file.path(folder,"panels.csv"))
    a <- import_mic_table(d,split(grid$mg_L,grid$plate),"value","plate",unit="unit",count="isolates")
    p <- data.frame(period=c(2014,2016),host="Turkey",region="North")
    z <- mic_contrast_report(a,bounds~factor(period)+host+region,p,
                             "Escherichia coli","Tetracycline",uncertainty="model")
    expect_match(z$publication$comparison_MIC90,"Turnbull cell \\(8, Inf\\)")
    expect_match(z$publication$comparison_MIC90,"34 readings")
    expect_match(z$publication$family_sensitivity,"2/3 finite model intervals include 1")
    expect_match(z$publication$limitation,"assumes independent")
    expect_match(z$publication$independent_units,"no cluster IDs")
})
