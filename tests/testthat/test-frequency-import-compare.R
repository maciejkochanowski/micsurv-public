narms_cells <- function() {
    d <- read.csv(system.file("extdata","narms_ecoli_gentamicin_2014.csv",package="micsurv"))
    import_mic_table(d,list(CMV3AGNF=2^(-2:4)),"MIC_mg_L","plate","operator",
                     default_unit="mg/L",source="FDA",count="n")$data
}

test_that("laboratory import retains provenance and separates bad readings by input row", {
    p <- list(A=c(.25,.5,1,2),B=c(.25,1,4))
    d <- data.frame(value=c("1","1","1","1","0,5","1","4","2",""),
                    op=c("=","=",">","\u2265","\u2264","=","\u2265",">",""),
                    plate=c("A","X","A","A","A","B","B","B","A"),
                    unit=c("mg/L","mg/L","mg/mL","mg/L","\u00b5g/mL",rep("mg/L",4)),
                    drug="D",year=2020,lab=c("L","L","L","L","L","M","M","M","M"),n=c(8,1,1,1,4,0,2,1,1))
    v <- import_mic_table(d,p,"value","plate","op","unit",source="FDA",ge="previous",
                          ge_reference=c(B="Laboratory B manual, section 4"), ge_panel_wide=TRUE,
                          count="n",by=c("lab","year"))
    expect_identical(v$data[names(d)],d)
    expect_equal(v$data$.mic_row,seq_len(nrow(d)))
    expect_equal(v$data$bounds$raw[1],"=1")
    expect_equal(v$data$bounds$left[c(1,5,6,7)],c(.5,0,.25,1))
    expect_equal(v$data$bounds$right[c(1,5,6,7)],c(1,.5,1,Inf))
    expect_equal(v$problems$row,c(2,3,4,8,9))
    expect_equal(v$problems$reason,c("unknown_panel","unsupported_unit","ambiguous_ge","off_panel","missing_value"))
    expect_equal(v$summary$valid,c(12,2))
    expect_equal(v$summary$frac_left,c(4/12,0))
    expect_equal(v$summary$invalid,c(3,1))
    expect_equal(v$summary$missing,c(0,1))
    expect_equal(v$summary$frac_right,c(0,1))
    both <- data.frame(x=c("=1","\u22651","<1","=2"),p="A")
    generic <- import_mic_table(both,p,"x","p",default_unit="mg/L")
    expect_true(all(c("undocumented_equal","ambiguous_ge","unsupported_operator") %in% generic$problems$reason))
    fda <- import_mic_table(both,p,"x","p",default_unit="mg/L",source="FDA")
    expect_equal(fda$data$bounds$left[c(1,4)],c(.5,1))
    expect_error(import_mic_table(d,list(A=c(1,.5)),"value","plate",unit="unit"),"Invalid panel")
})

test_that("one comparison reuses the NARMS analysis and matches expanded rows in all families", {
    d <- narms_cells()
    x <- d[rep(seq_len(nrow(d)),d$n),]
    profiles <- data.frame(product_code=c("GB","PC"))
    a <- compare_micsurv_dist(bounds~product_code,d,profiles,count=n,by="product_code")
    b <- compare_micsurv_dist(bounds~product_code,x,profiles,by="product_code")
    expect_equal(a$analysis_rows,1:10)
    expect_equal(a$frequency,d$n)
    expect_equal(round(a$table$ratio[c(1,3,5)],3),c(1.120,1.171,1.510))
    expect_true(all(a$table$cluster_status=="no_cluster_id" & a$table$n==410 & a$table$cells==10))
    expect_equal(a$table[setdiff(names(a$table),"cells")],b$table[setdiff(names(b$table),"cells")],tolerance=1e-6)
    expect_false(any(a$table$MIC90_extrapolated))
    for (f in names(a$models)) {
        m <- a$models[[f]]
        ungrouped <- b$models[[f]]
        expect_equal(nrow(m$x),10)
        expect_equal(nobs(m),410)
        expect_equal(coef(m),coef(ungrouped),tolerance=1e-6)
        expect_equal(vcov(m),vcov(ungrouped),tolerance=1e-6)
        expect_equal(as.numeric(logLik(m)),as.numeric(logLik(ungrouped)),tolerance=1e-7)
        expect_equal(BIC(m),-2*as.numeric(logLik(m))+log(410)*attr(logLik(m),"df"))
        expect_equal(a$diagnostics[[f]],b$diagnostics[[f]],tolerance=1e-6)
    }
    expect_error(fit_micsurv(bounds~product_code,d,count=n,n_boot=20),"Frequency counts cannot identify clusters")
})

test_that("counts are checked, zeros and missing covariates are excluded before comparison", {
    d <- narms_cells()
    for (bad in list(-1,.1,Inf,NA_real_,NaN)) {
        d$n[2] <- bad
        expect_error(fit_micsurv(bounds~product_code,d,count=n),"row 2")
    }
    d <- narms_cells()
    d$n[3] <- 0
    d$bounds$issue[3] <- "bad_zero"
    d$product_code[6] <- NA
    calls <- 0L
    once <- function(x) {calls <<- calls+1L; x}
    p <- data.frame(product_code=c("GB","PC"))
    a <- compare_micsurv_dist(bounds~once(product_code),d,p,count="n",na.action=na.omit)
    expect_equal(calls,2L) # one training evaluation and one profile evaluation
    expect_equal(a$analysis_rows,setdiff(1:10,c(3,6)))
    expect_true(all(a$table$fit_status=="ok"))
    for (m in a$models) {
        expect_identical(m$analysis_rows,a$analysis_rows)
        expect_identical(m$frequency,a$frequency)
    }
    expect_error(fit_micsurv(bounds~product_code,d,count=rep(0,10)),"positive frequency")
    d <- narms_cells()
    flat <- d[c(3,8),]
    y <- compare_micsurv_dist(bounds~product_code,flat,p,count=n)
    expect_equal(y$table$fit_status,rep("failed",6))
    expect_true(all(nzchar(y$table$reason)) && all(is.na(y$table$MIC50)))
})

test_that("frequency weights apply to panel availability, censoring and clustered draws", {
    d <- expand.grid(mic=c("<=.5","1","2","4",">4"),product=c("a","b"),lab=1:5)
    d$n <- 1+(seq_len(nrow(d))*7 %% 9)
    grids <- lapply(d$lab,function(i) if(i<=2) c(.5,1,2,4,8) else c(.5,1,2,4))
    d$bounds <- mic_to_interval(d$mic,panel=grids)
    repeated <- d[rep(seq_len(nrow(d)),d$n),]
    a <- fit_micsurv(bounds~product,d,count=n,cluster=lab,n_boot=35,seed=182)
    b <- fit_micsurv(bounds~product,repeated,cluster=lab,n_boot=35,seed=182)
    expect_equal(a$bootstrap$draws,b$bootstrap$draws,tolerance=1e-6)
    expect_equal(a$bootstrap$group_counts,b$bootstrap$group_counts)
    expect_equal(a$bootstrap$cluster_sizes,b$bootstrap$cluster_sizes)
    expect_equal(tidy_micsurv(a),tidy_micsurv(b),tolerance=1e-6)
    expect_equal(turnbull_diagnostic(a),turnbull_diagnostic(b),tolerance=1e-6)
    pa <- predict_mic_quantiles(a,data.frame(product="a"),probs=c(.5,.85,.98))
    pb <- predict_mic_quantiles(b,data.frame(product="a"),probs=c(.5,.85,.98))
    expect_equal(pa,pb,tolerance=1e-6)
    span <- profile_ranges(a,prediction_design(a,data.frame(product="a")),1,6)
    expect_equal(span$panel_span_fraction,sum(d$n[d$lab<=2 & d$product=="a"])/sum(d$n[d$product=="a"]))
})

test_that("a single failed family retains its reason without discarding other estimates", {
    original <- fit_prepared_mic
    testthat::local_mocked_bindings(fit_prepared_mic=function(input,dist,n_boot,seed) {
        if (dist=="lognormal") stop("Test refit did not converge")
        original(input,dist,n_boot,seed)
    })
    d <- narms_cells()
    cmp <- compare_micsurv_dist(bounds~product_code,d,data.frame(product_code=c("GB","PC")),count=n)
    failed <- cmp$table$family=="lognormal"
    expect_equal(cmp$table$fit_status[failed],rep("failed",2))
    expect_equal(cmp$table$reason[failed],rep("Test refit did not converge",2))
    expect_true(all(is.na(cmp$table$MIC90[failed])) && all(is.finite(cmp$table$MIC90[!failed])))
    expect_null(cmp$models$lognormal)
})

test_that("large counts stay in cells and profile contrasts include interactions and offsets", {
    d <- narms_cells()
    d$z <- rep(c(0,1),each=5)
    d$off <- .04*d$z
    d$n <- d$n*10000
    p <- data.frame(z=c(1,0),off=c(.04,0))
    cmp <- compare_micsurv_dist(bounds~z+offset(off),d,p,count=n)
    m <- cmp$models$loglogistic
    expect_equal(nobs(m),4100000)
    expect_equal(nrow(m$x),10)
    expect_equal(cmp$table$ratio[1],exp(-coef(m)[["z"]]-.04))
    expect_equal(attr(logLik(m),"nobs"),4100000)
    d2 <- rbind(transform(d,h=0),transform(d,h=1,z=1-z))
    p2 <- data.frame(z=c(0,1),h=c(0,1),off=c(.02,-.05))
    cmp2 <- compare_micsurv_dist(bounds~z*h+offset(off),d2,p2,count=n)
    expected <- predict_mic_quantiles(cmp2$models$loglogistic,p2,probs=.5)$estimate
    expect_equal(cmp2$table$ratio[1],expected[2]/expected[1])
})
