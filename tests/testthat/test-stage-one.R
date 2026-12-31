audit_clusters <- function() {
    r <- c("<=0.25","0.5","0.5","1","1","2",">16")
    d <- data.frame(product=rep(c("a","b"),each=14),lab=rep(1:2,each=14),mic=rep(r,4))
    d$mic[20:21] <- "2"
    d$b <- mic_to_interval(d$mic,panel=2^(-2:4))
    d
}

test_that("a nonreplicated product contrast has a point estimate only on all surfaces", {
    d <- audit_clusters()
    expect_warning(m <- fit_micsurv(b~product,d,cluster=lab,n_boot=100,seed=30), "refits failed")
    e <- tidy_micsurv(m)
    expect_equal(e$fold_change,.92037,tolerance=1e-5)
    expect_equal(e$n_clusters,2)
    expect_equal(e$n_contributing,2)
    expect_equal(e$n_essential,2)
    expect_equal(e$n_successful,47)
    expect_equal(e$n_requested,100)
    expect_identical(e$status,"unreplicated")
    expect_true(e$degenerate_refits)
    expect_true(all(is.na(e[c("conf.low","conf.high","std.error")])))
    expect_true(nzchar(e$reason) && nzchar(e$failure_reasons))
    expect_equal(summary(m)$effects,e)
    expect_equal(summary(m)$table["productb","Std. Error"],e$std.error)
    both <- tidy_micsurv(m, uncertainty="both")
    expect_equal(both$method,c("cluster_bootstrap","wald"))
    expect_true(is.na(both$conf.low[1]) && is.finite(both$conf.low[2]))
    q <- predict_mic_quantiles(m, data.frame(product=c("a","b")))
    expect_true(all(q$status=="unreplicated" & is.na(q$conf.low)))
    grDevices::pdf(tempfile(fileext=".pdf"))
    tryCatch({
        expect_equal(plot_micsurv(m,"forest"),e)
        expect_equal(plot_micsurv(m,"quantiles",newdata=data.frame(product=c("a","b"))),q)
    },finally=grDevices::dev.off())
})

test_that("crossed, nested and incomplete cluster designs are assessed per contrast", {
    a <- audit_clusters()
    d <- do.call(rbind,lapply(1:5,function(j) transform(a,lab=paste0("L",j))))
    # Vary the MIC mix between laboratories to produce nondegenerate replicates.
    d <- d[-c(2,35,69,82,130),]
    m <- fit_micsurv(b~product,d,cluster=lab,n_boot=40,seed=22)
    e <- tidy_micsurv(m)
    expect_equal(e$status,"ok")
    expect_equal(e$n_contributing,5L)
    expect_false(e$degenerate_refits)
    expect_equal(e$n_essential,0L)
    expect_gt(e$conf.high,e$conf.low)
    expect_equal(m$bootstrap$group_counts$product>0,table(d$product,d$lab)>0,ignore_attr=TRUE)
    d$lab <- paste0(d$product,d$lab)
    m2 <- suppressWarnings(fit_micsurv(b~product,d,cluster=lab,n_boot=40,seed=22))
    expect_equal(tidy_micsurv(m2)$status,"ok")
    extra <- a[a$product=="b",]
    extra$product <- "c"
    extra$lab <- "only-C"
    combined <- rbind(d[c("mic","lab","product")],extra[c("mic","lab","product")])
    combined$b <- mic_to_interval(combined$mic,panel=2^(-2:4))
    m3 <- suppressWarnings(fit_micsurv(b~product,combined,cluster=lab,n_boot=40,seed=3))
    expect_true(tidy_micsurv(m3)$status[1] %in% c("ok","partial_refits"))
    expect_equal(tidy_micsurv(m3)$status[2],"unreplicated")
})

test_that("different clusters with identical data give a degenerate draw distribution", {
    d <- do.call(rbind,lapply(1:4,function(i) transform(audit_clusters(),lab=i)))
    e <- tidy_micsurv(fit_micsurv(b~product,d,cluster=lab,n_boot=20,seed=1))
    expect_equal(e$status,"degenerate_draws")
    expect_equal(e$n_essential,0L)
    expect_true(is.na(e$std.error) && is.na(e$conf.low))
})

test_that("scale boundary is detected by design, allowing dispersion from other groups", {
    d <- data.frame(g=factor(rep(1:3,each=20)),m=rep(c(1,2,4),each=20))
    for (f in c("loglogistic","lognormal","weibull")) {
        expect_error(fit_micsurv(mic_to_interval(m,dilution_factor=2)~g,d,dist=f),
                     "finite AFT scale")
    }
    d$m[41:46] <- c(1,1,2,4,8,8)
    expect_gt(fit_micsurv(mic_to_interval(m,dilution_factor=2)~g,d)$scale,0)
    z <- expand.grid(a=factor(1:2),b=factor(1:2),i=1:6)
    z$o <- rep(c(0,log(2)),length.out=nrow(z))
    z$m <- (c(1,8,4,2)[as.integer(interaction(z$a,z$b))])*exp(z$o)
    expect_error(fit_micsurv(mic_to_interval(m,dilution_factor=2)~a*b+offset(o),z),"finite AFT scale")
    t <- data.frame(x=rep(0:4,each=8))
    t$m <- 2^(1+t$x)
    expect_error(fit_micsurv(mic_to_interval(m,dilution_factor=2)~x,t),"finite AFT scale")
})

test_that("support excludes omitted rows and respects an interaction contrast", {
    d <- expand.grid(a=factor(1:2), b=factor(1:2), r=1:6, lab=1:4)
    d$value <- c(1,2,2,4,8,16)[d$r]
    d$value[d$lab==3 & d$r==6] <- 8
    isolated <- d$a=="2" & d$b=="2"
    d$mic <- as.character(d$value)
    d$mic[isolated & d$lab!=1] <- NA_character_
    m <- suppressWarnings(fit_micsurv(mic_to_interval(mic,dilution_factor=2)~a*b,d,
                              na.action=stats::na.omit,cluster=lab,n_boot=30,seed=10))
    e <- tidy_micsurv(m)
    expect_equal(e$n_essential[e$term=="a2:b2"],1L)
    expect_equal(e$n_essential[e$term=="b2"],0L)
    expect_equal(sum(m$bootstrap$group_counts$a),sum(!is.na(d$mic)))
    expect_identical(e$status[e$term=="a2:b2"],"unreplicated")
})

test_that("touching boundaries are profiled across families and finite alternatives survive", {
    d <- data.frame(g=factor(rep(1:2,each=20)),m=rep(c(1,2,4,8),each=10))
    for (fam in c("loglogistic","lognormal","weibull")) {
        expect_error(fit_micsurv(mic_to_interval(m,dilution_factor=2)~g,d,dist=fam),
                     "touching bounds")
        z <- d
        z$m[40] <- 2
        expect_gt(fit_micsurv(mic_to_interval(m,dilution_factor=2)~g,z,dist=fam)$scale,0)
    }
})

test_that("one lab can report descriptive effects and method choices are explicit", {
    d <- audit_clusters()
    d$lab <- 1
    m <- fit_micsurv(b~product,d,cluster=lab,n_boot=5,seed=1)
    expect_equal(tidy_micsurv(m)$status,"unreplicated")
    expect_true(all(is.na(predict_mic_quantiles(m,data.frame(product="b"))$std.error_log)))
    expect_equal(summary(m,uncertainty="both")$effects,tidy_micsurv(m,uncertainty="both"))
    q <- predict_mic_quantiles(m,data.frame(product="b"),uncertainty="both")
    expect_equal(q$method,c("cluster_bootstrap","cluster_bootstrap","delta","delta"))
    expect_error(tidy_micsurv(fit_micsurv(b~product,d),uncertainty="cluster_bootstrap"),"requires")
})

test_that("a quantile needing dispersion detects a single indispensable scale cluster", {
    d <- data.frame(lab=rep(1:5,each=10), m=rep(c(2,2,2,2,2),each=10))
    d$m[d$lab==5] <- rep(c(0.5,1,2,4,8),2)
    m <- suppressWarnings(fit_micsurv(mic_to_interval(m,dilution_factor=2)~1,d,
                                      cluster=lab,n_boot=30,seed=10))
    q <- predict_mic_quantiles(m,d[1,,drop=FALSE])
    expect_equal(q$n_essential,c(0L,1L))
    expect_equal(q$status[2],"unreplicated")
    expect_true(is.na(q$conf.low[2]))
})

test_that("summary covariance and optional correlations carry the chosen uncertainty", {
    d <- audit_clusters()
    m <- suppressWarnings(fit_micsurv(b~product,d,cluster=lab,n_boot=20,seed=30))
    s <- summary(m,correlation=TRUE)
    expect_true(is.na(s$var["productb","productb"]))
    expect_true(is.na(s$correlation["productb","productb"]))
    both <- summary(m,correlation=TRUE,uncertainty="both")
    expect_equal(names(both$var),c("cluster_bootstrap","model"))
    expect_equal(both$var$model,vcov(m))
})

test_that("a cluster ID with zero resamples retains cluster reporting by default", {
    d <- audit_clusters()
    d$lab <- rep(1:7,4)
    m <- fit_micsurv(b~product,d,cluster=lab)
    e <- summary(m,uncertainty="cluster_bootstrap")$effects
    expect_identical(e$method,"cluster_bootstrap")
    expect_identical(e$status,"too_few_refits")
    expect_match(e$reason,"No cluster refits requested")
    expect_equal(e$n_successful,0L)
    expect_true(is.na(e$degenerate_refits) && is.na(e$conf.low))
    expect_true(is.finite(tidy_micsurv(m,uncertainty="model")$conf.low))
    # the default counts the laboratories too, by the method that needs no refits
    e <- summary(m)$effects
    expect_identical(e$method,"cluster_cr2")
    expect_equal(e$n_clusters,7)
    expect_equal(e,tidy_micsurv(m,uncertainty="cluster_cr2"))
})
