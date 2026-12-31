make_report_input <- function(pivotal=FALSE) {
    d <- expand.grid(lab=sprintf("L%02d",1:6), time=c(0,2,4), host=c("A","B"), k=1:4)
    d$n <- 1L + (d$k==2L)
    d$mic <- as.character(2^(d$k-3+(d$host=="B")+as.integer(d$time==4)+(d$lab=="L03")))
    if (pivotal) d$mic[d$time>0 & d$lab!="L01"] <- ">16"
    d$plate <- "G"
    import_mic_table(d,list(G=2^(-4:4)),"mic","plate",default_unit="mg/L",count="n")
}

test_that("a standalone table retains weights, orientation, support and method", {
    d <- make_report_input()
    run <- function(d,p,...) mic_contrast_report(d,bounds~time+host,p,"E. coli","drug",single_pair=TRUE,...)
    p <- data.frame(time=c(0,4),host="A")
    a <- run(d,p)
    b <- run(d,p[2:1,])
    expect_equal(a$table$n, sum(d$data$n))
    expect_equal(a$table$ratio, 1/b$table$ratio)
    expect_equal(a$table$conf.low, 1/b$table$conf.high)
    expect_equal(a$table$log2_shift, -b$table$log2_shift)
    expect_equal(a$table$comparison_label,"time=4, host=A")
    expect_true(is.na(a$table$n_clusters))
    expect_equal(nrow(a$families),3)
    expect_equal(a$table$n_families_estimated,3L)
    expand <- d$data[rep(seq_len(nrow(d$data)),d$data$n),c("mic","time","host","plate")]
    indi <- import_mic_table(expand,d$panels,"mic","plate",default_unit="mg/L")
    z <- run(indi,p)
    expect_equal(a$table$ratio,z$table$ratio,tolerance=1e-7)
    expect_equal(a$empirical_ratios,z$empirical_ratios)
    expect_equal(a$quantiles$conf.low,z$quantiles$conf.low,tolerance=1e-6)
    for (t in c(2.5,2030)) {
        u <- run(d,data.frame(time=c(0,t),host="A"))
        expect_equal(u$table$comparison_predictor_support,if(t==2030) "extrapolation" else "interpolation")
        expect_equal(u$table$shape_status,"unassessable")
        expect_equal(u$table$n_comparison_profile,0)
    }
    explicit <- run(d,p,uncertainty=c("cluster_bootstrap","model","cluster_jackknife_t"))
    expect_equal(explicit$table$status,c("no_cluster_id","ok","no_cluster_id"))
    expect_true(all(is.na(explicit$table$conf.low[c(1,3)])))
    expect_equal(explicit$quantiles$method,rep(c("cluster_bootstrap","delta","cluster_jackknife_t"),each=4))
    expect_error(run(d,p,cluster="lab",uncertainty="cluster_bootstrap"),"n_boot")
    expect_identical(run(d,p,cluster="lab")$table$method,"cluster_cr2")
})

test_that("cluster uncertainty is specific to the target, including pivotal laboratory IDs", {
    d <- make_report_input(TRUE)
    d$data$time <- factor(d$data$time == 0, levels=c(TRUE,FALSE), labels=c("early","late"))
    p <- data.frame(time=c("early","late"),host="A")
    r <- suppressWarnings(mic_contrast_report(d,bounds~time+host,p,"E. coli","drug",single_pair=TRUE,
        cluster="lab",uncertainty=c("cluster_jackknife_t","cluster_bootstrap"),n_boot=8,seed=50))
    expect_equal(r$table$pivotal_clusters,rep("L01",2))
    expect_equal(r$table$status,rep("cluster_dependent_location",2))
    expect_true(all(is.na(r$table$conf.low)))
    expect_true(all(r$table$n_shared_clusters==6L))
    expect_match(r$table$ci_note[1],"L01")
    expect_equal(nrow(r$deletions),6L)
    expect_equal(nrow(r$families),6L)
    expect_equal(nrow(r$family_quantiles),24L)
    clean <- make_report_input()
    j <- mic_contrast_report(clean,bounds~time+host,data.frame(time=c(0,4),host="A"),
                             "E. coli","drug",single_pair=TRUE,cluster="lab",uncertainty="cluster_jackknife_t")
    expect_true(all(is.finite(j$quantiles$conf.low)))
    # An independent jackknife for the reference median.
    eta <- vapply(unique(clean$data$lab),function(id) {
        sub <- clean$data[clean$data$lab!=id,]
        model <- fit_micsurv(bounds~time+host,sub,count=n)
        log(predict_mic_quantiles(model,data.frame(time=0,host="A"),probs=.5)$estimate)
    },numeric(1))
    expect_equal(j$quantiles$std.error_log[1],sqrt(5/6*sum((eta-mean(eta))^2)),tolerance=1e-7)
})

test_that("source problems need a documented decision; a failed family retains its row", {
    d <- data.frame(g=rep(c("a","b"),each=5),mic=c(">=4","1","2","4","8",rep(">8",5)),plate="A")
    obj <- import_mic_table(d,list(A=2^(-1:3)),"mic","plate",default_unit="mg/L")
    run <- function(...) mic_contrast_report(obj,bounds~g,data.frame(g=c("a","b")),"E","D",single_pair=TRUE,...)
    expect_error(run(),"row\\(s\\): 1")
    out <- run(exclude=c("1"="Source convention unavailable"))
    expect_equal(out$table$status,"unbounded_contrast")
    expect_true(is.na(out$table$ratio))
    expect_equal(out$families$fit_status,rep("failed",3))
    expect_equal(out$exclusions$row,1L)
    expect_equal(out$import_problems$raw_value,">=4")
    expect_equal(out$table$n,9)
})

test_that("shape cells retain open bounds, gaps and assessment limits", {
    q <- data.frame(profile=rep(1:2,each=2),prob=rep(c(.5,.9),2),
        turnbull_left=c(1,2,1,16),turnbull_right=c(2,4,2,32),
        turnbull_status="finite_interval",n_matched=30,n_profile_clusters=5)
    expect_equal(shift_cells(q)$pattern,"separated")
    q$turnbull_left[4] <- 8
    expect_equal(shift_cells(q)$pattern,"overlap_or_touch")
    q$turnbull_right[4] <- Inf
    expect_equal(shift_cells(q)$pattern,"unassessable")
    expect_equal(shift_cells(q)$cells$ratio_upper[2],Inf)
    q$turnbull_status[3] <- "not_converged"
    expect_match(shift_cells(q)$reason,"iteration limit")
})

test_that("a level lost with zero-weight rows stays in the exported comparison", {
    d <- make_report_input()
    d$data$n[d$data$host=="B"] <- 0L
    p <- data.frame(time=0,host=c("A","B"))
    z <- mic_contrast_report(d,bounds~time+host,p,"E","D",single_pair=TRUE,cluster="lab",uncertainty="model")
    expect_equal(z$table$status,"unobserved_factor_level")
    expect_match(z$table$reason,"host=B")
    expect_equal(z$table$n_comparison_profile,0)
    expect_equal(z$table$n_reference_profile,30)
    expect_equal(z$table$n_comparison_clusters,0L)
    expect_true(is.na(z$table$ratio))
    expect_equal(z$families$fit_status,rep("not_evaluated",3))
})
