test_that("individual-record median sensitivity reproduces a direct whole-lab analysis", {
    skip_if_not_installed("ctqr")
    skip_if_not_installed("pch")
    set.seed(312)
    d <- data.frame(lab=rep(1:8,each=32), period=rep(0:1,128),
                    host=rep(rep(c("A","B"),each=2),64), plate="A")
    latent <- rnorm(nrow(d))+.7*d$period+.3*(d$host=="B")
    d$mic <- ifelse(latent<= -2,"<=0.25",ifelse(latent>2,">4",2^ceiling(latent)))
    imp <- import_mic_table(d,list(A=2^(-2:2)),"mic","plate",default_unit="mg/L")
    profiles <- data.frame(period=0:1,host="A")
    run <- function(source=imp,cluster="lab",p=profiles) mic_contrast_report(
        source,bounds~period+host,p,"E","D",single_pair=TRUE,
        cluster=cluster,uncertainty=if(is.null(cluster)) "model" else "cluster_jackknife_t")
    cuts <- c(-2.5,-.5,1.5,2.5)
    report <- run()
    actual <- mic_median_sensitivity(report,cuts,uncertainty="cluster_jackknife_t")
    d$left <- log2(imp$data$bounds$left)
    d$right <- log2(imp$data$bounds$right)
    d$left[!is.finite(d$left)] <- NA_real_
    d$right[!is.finite(d$right)] <- NA_real_
    f <- survival::Surv(left,right,type="interval2")~period+host
    fit_direct <- function(dat) {
        cdf <- pch::pchreg(f,data=dat,breaks=cuts)
        unname(ctqr::ctqr(f,data=dat,p=.5,CDF=cdf)$coefficients["period",1L])
    }
    point <- fit_direct(d)
    deleted <- vapply(1:8,function(i) fit_direct(d[d$lab!=i,]),numeric(1))
    margin <- qt(.975,7)*sqrt(7/8*sum((deleted-mean(deleted))^2))
    t <- actual$table
    expect_identical(t$status,"ok")
    expect_equal(t$ratio,2^point,tolerance=1e-6)
    expect_equal(c(t$conf.low,t$conf.high),2^(point+c(-margin,margin)),tolerance=1e-6)
    expect_equal(actual$deletions$shift_log2,deleted,tolerance=1e-6)
    expect_equal(t$n_successful,8)
    # Default: whole laboratories resampled, percentile limits, written out here.
    boot <- mic_median_sensitivity(report,cuts,n_boot=99L,seed=5L)
    rows <- split(seq_len(nrow(d)),d$lab)
    before <- if (exists(".Random.seed",envir=globalenv())) get(".Random.seed",envir=globalenv())
    set.seed(5L)
    draws <- vapply(1:99,function(i) fit_direct(d[unlist(rows[sample.int(8,8,replace=TRUE)]),]),numeric(1))
    q <- quantile(draws,c(.025,.975),names=FALSE,type=6)
    bt <- boot$table
    expect_identical(bt$method,"cluster_bootstrap")
    expect_identical(bt$status,"ok")
    expect_equal(c(bt$conf.low,bt$conf.high),2^q,tolerance=1e-6)
    expect_equal(c(bt$n_requested,bt$n_successful),c(99,99))
    expect_equal(c(bt$deletion_low,bt$deletion_high),2^range(deleted),tolerance=1e-6)
    expect_lt(bt$conf.low,bt$ratio); expect_gt(bt$conf.high,bt$ratio)
    again <- mic_median_sensitivity(report,cuts,n_boot=99L,seed=5L)$table
    expect_identical(again$conf.low,bt$conf.low)
    expect_error(mic_median_sensitivity(report,cuts,n_boot=10L),"at least 99")
    expect_error(mic_median_sensitivity(report,c(-.5,0,.5)),"must reach from the lowest to the highest finite limit")
    no_id <- mic_median_sensitivity(run(cluster=NULL),cuts)$table
    expect_identical(no_id$status,"no_cluster_id")
    expect_true(is.na(no_id$conf.low) && is.finite(no_id$ratio))
    counted <- d
    counted$count <- 2L
    imp2 <- import_mic_table(counted,list(A=2^(-2:2)),"mic","plate",default_unit="mg/L",count="count")
    t2 <- mic_median_sensitivity(run(imp2),cuts)$table
    expect_identical(t2$status,"individual_records_required")
    expect_true(is.na(t2$ratio) && is.finite(t2$AFT_ratio))
})

test_that("multiple prespecified hazard grids keep every result under its own name", {
    skip_if_not_installed("ctqr")
    skip_if_not_installed("pch")
    d <- expand.grid(arm=0:1,mic=c("<=1","2","4",">4"),lab=letters[1:4])
    d$plate <- "P"
    x <- import_mic_table(d,list(P=c(1,2,4)), "mic","plate",default_unit="mg/L")
    grids <- list(main=c(-1,0,1,2,3), sparse=c(-1,1,3))
    report <- mic_contrast_report(x,bounds~arm,data.frame(arm=0:1),"Example","Drug",
        cluster="lab",single_pair=TRUE,uncertainty=c("model","cluster_jackknife_t"),
        median_breaks_log2=grids)
    z <- report$median_sensitivity
    expect_identical(z$table$grid,names(grids))
    expect_equal(nrow(report$median_comparison),4L)
    for (k in names(grids)) {
        a <- mic_median_sensitivity(report,grids[[k]])
        j <- z$table$grid==k
        expect_equal(z$table$ratio[j],a$table$ratio)
        expect_equal(z$table$status[j],a$table$status)
        expect_equal(z$deletions$shift_log2[z$deletions$grid==k],a$deletions$shift_log2)
    }
    expect_error(mic_median_sensitivity(report,unname(grids)),"unique names")
    expect_error(mic_median_sensitivity(report,list(x=1:3,x=1:3)),"unique names")
    expect_error(mic_median_sensitivity(report,list(a=1:3,b=3:1)),"increasing")
})
