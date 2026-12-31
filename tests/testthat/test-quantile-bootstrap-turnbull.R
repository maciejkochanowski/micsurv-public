cluster_example <- function() {
    a <- c("<=1", "2", "2", "4", "4", "8", ">8")
    b <- c("<=2", "4", "4", "8", "8", "16", ">16")
    data.frame(mic = rep(c(a, b), 5), g = factor(rep(rep(c("A", "B"), each = 7), 5)),
               id = rep(1:5, each = 14))
}

test_that("quantiles and log-scale uncertainty agree with independent survival predictions", {
    d <- cluster_example()
    for (fam in c("loglogistic", "lognormal", "weibull")) {
        fit <- fit_micsurv(mic_to_interval(mic, dilution_factor=2) ~ g, d, dist=fam)
        profiles <- data.frame(g=c("B","A"))
        q <- predict_mic_quantiles(fit, profiles)
        ref <- stats::predict(fit, profiles, type="uquantile", p=c(.5,.9), se.fit=TRUE)
        expect_equal(q$estimate, exp(as.vector(t(ref$fit))))
        expect_equal(q$conf.low, exp(as.vector(t(ref$fit - stats::qnorm(.975)*ref$se.fit))))
        expect_equal(q$conf.high, exp(as.vector(t(ref$fit + stats::qnorm(.975)*ref$se.fit))))
    }
})

test_that("the bootstrap is reproducible and takes complete clusters with replacement", {
    d <- cluster_example()
    d <- d[-c(2, 8, 24), ]
    f <- mic_to_interval(mic, dilution_factor=2) ~ g
    set.seed(762)
    original <- .Random.seed
    m <- fit_micsurv(f, d, cluster="id", n_boot=16, seed=618)
    expect_identical(.Random.seed, original)
    expect_equal(m$bootstrap$successful, 16L)
    set.seed(618)
    ids <- sample.int(5, 5, replace=TRUE)
    copied <- do.call(rbind, lapply(ids, function(id) d[d$id==id, ]))
    direct <- fit_micsurv(f, copied)
    expect_equal(unname(m$bootstrap$draws[1, ]), unname(c(coef(direct), log(direct$scale))))
    q <- predict_mic_quantiles(m, data.frame(g="B"))
    expect_true(all(q$method == "cluster_bootstrap"))
    lin <- rowSums(m$bootstrap$draws[,1:2])
    expect_equal(q$conf.low[1], exp(unname(quantile(lin, .025))))
    expect_equal(tidy_micsurv(m)$conf.low, exp(unname(quantile(m$bootstrap$draws[,2],.025))))
})

test_that("Turnbull estimates respect interval and right-tail probabilities", {
    d <- cluster_example()
    m <- fit_micsurv(mic_to_interval(mic, dilution_factor=2) ~ g, d)
    z <- turnbull_diagnostic(m, by="g")
    a <- subset(z$curve, group=="A")
    expect_equal(a$concentration, c(1,2,4,8))
    expect_equal(a$turnbull_survival, c(6,4,2,1)/7)
    expect_equal(sum(subset(z$support, group=="A")$mass), 1)
    expect_equal(subset(z$quantiles, group=="A" & prob==.9)$right, Inf)
    expect_true(all(z$summary$converged))
})

test_that("grouped Turnbull with overlapping intervals agrees with survfit at observed endpoints", {
    counts <- c(3,5,4,5,4,2)
    d <- data.frame(mic=rep(c("<=1","2","4","4","8",">8"), counts))
    grids <- rep(list(c(1,2,4,8), c(1,2,4,8), c(1,4,8), c(1,2,4,8),
                      c(1,2,4,8), c(1,2,4,8)), counts)
    m <- fit_micsurv(mic_to_interval(mic, panel=grids) ~ 1, d)
    z <- turnbull_diagnostic(m)
    y <- m$y
    ref <- survival::survfit(y ~ 1, se.fit=FALSE)
    at <- findInterval(z$curve$concentration, ref$time)
    expect_equal(z$curve$turnbull_survival, c(1, ref$surv)[at+1L], tolerance=1e-4)
    expect_equal(z$summary$optimality_gap, 0, tolerance=1e-7)
    expect_equal(z$summary$frac_right, 2/sum(counts))
    expect_warning(unc <- turnbull_diagnostic(m, max_iter=1), "iteration limit")
    expect_false(unc$summary$converged)
})

test_that("pooled AFT diagnostics average over the exact observed covariate mix", {
    d <- cluster_example()
    d <- d[-c(1:4), ]
    m <- fit_micsurv(mic_to_interval(mic, dilution_factor=2) ~ g, d, dist="lognormal")
    z <- turnbull_diagnostic(m)
    reference <- vapply(z$curve$concentration, function(t) {
        mean(stats::plnorm(t, meanlog=m$linear.predictors, sdlog=m$scale, lower.tail=FALSE))
    }, numeric(1))
    expect_equal(z$curve$aft_survival, reference)
    expect_equal(z$summary$n, nrow(d))
})

test_that("prediction honours offsets and ranges for matched panels and new profiles", {
    d <- cluster_example()
    d$shift <- 0
    grids <- ifelse(d$g == "A", list(c(0.5,1,2,4,8)), list(c(1,2,4,8,16)))
    m <- fit_micsurv(mic_to_interval(mic, panel=grids) ~ g + offset(shift), d)
    q <- predict_mic_quantiles(m, data.frame(g=c("A","B","A"),shift=c(0,0,log(256))))
    expect_equal(q$estimate[5:6], 256*q$estimate[1:2])
    expect_equal(q$range_high, c(8,8,16,16,16,16))
    expect_identical(q$range_basis, rep("panel",6))
    expect_identical(q$range_scope, rep(c("matched_profile","matched_profile","pooled"),each=2))
    expect_true(all(q$extrapolated[5:6]))
    expect_error(predict_mic_quantiles(m, data.frame(g="X",shift=0)))
    expect_error(predict_mic_quantiles(m, probs=c(.5,1)), "probabilities")
})

test_that("rejected cluster refits and omitted input rows are auditable", {
    d <- cluster_example()
    d$lab <- as.character(d$g)
    d$mic[1] <- NA
    d$lab[1] <- NA
    f <- mic_to_interval(mic, dilution_factor=2) ~ g
    expect_warning(m <- fit_micsurv(f, d, na.action=stats::na.omit, cluster=lab,
                                    n_boot=20, seed=111), "refits failed")
    expect_equal(m$bootstrap$n_clusters, 2L)
    expect_equal(sum(m$bootstrap$cluster_sizes), nrow(d)-1L)
    expect_gt(nrow(m$bootstrap$failures), 0L)
    expect_gt(m$bootstrap$successful, 1L)
    bad <- m$bootstrap$failures$replicate
    expect_true(all(is.na(m$bootstrap$draws[bad, ])))
    expect_true(all(nzchar(m$bootstrap$failures$reason)))
    expect_equal(turnbull_diagnostic(m, by=d$lab)$summary$n, c(34L,35L))
    expect_equal(turnbull_diagnostic(m, by="cluster")$summary$n, c(34L,35L))
    d$lab[2] <- NA
    expect_error(fit_micsurv(f,d,na.action=stats::na.omit,cluster="lab",n_boot=2), "nonmissing")
    expect_error(fit_micsurv(f,d,na.action=stats::na.omit,n_boot=2), "cluster")
})

test_that("all four plots render and return the numeric values drawn", {
    d <- cluster_example()
    m <- fit_micsurv(mic_to_interval(mic, dilution_factor=2) ~ g, d)
    file <- tempfile(fileext=".pdf")
    grDevices::pdf(file)
    result <- tryCatch({
        profiles <- data.frame(g=c("A","B"))
        list(plot_micsurv(m, "curves", newdata=profiles), plot_micsurv(m, "forest"),
             plot_micsurv(m,"quantiles",newdata=profiles), plot_micsurv(m,"turnbull_check",by="g"))
    }, finally=grDevices::dev.off())
    expect_gt(file.size(file), 1000)
    expect_equal(nrow(result[[3L]]),4L)
    expect_equal(result[[4L]],turnbull_diagnostic(m,by="g"))
    expect_true(all(diff(subset(result[[1L]],profile==1)$survival)<=0))
})

test_that("bootstrap MIC90 uses joint location and scale draws for each distribution", {
    d <- cluster_example()
    d <- d[-c(3,10,19,30,31,42,45), ]
    profile <- data.frame(g="B")
    for (family in c("loglogistic","lognormal","weibull")) {
        m <- fit_micsurv(mic_to_interval(mic, dilution_factor=2) ~ g, d,
                         dist=family, cluster="id", n_boot=8, seed=76)
        draws <- m$bootstrap$draws
        eta <- draws[,1]+draws[,2]
        s <- exp(draws[,3])
        reference <- switch(family,
            loglogistic = exp(stats::qlogis(.9, location=eta, scale=s)),
            lognormal = stats::qlnorm(.9, meanlog=eta, sdlog=s),
            weibull = stats::qweibull(.9, shape=1/s, scale=exp(eta)))
        q <- predict_mic_quantiles(m, profile, probs=.9, conf.level=.80)
        expect_equal(c(q$conf.low,q$conf.high), exp(unname(quantile(log(reference),c(.1,.9)))))
    }
})

test_that("too few successful cluster fits never fall back to independent intervals", {
    d <- cluster_example()
    d$id <- d$g
    # Find a seed whose first two draws each contain a single distinct cluster.
    candidates <- vapply(1:100, function(seed) {
        set.seed(seed)
        all(replicate(2L,length(unique(sample.int(2,2,replace=TRUE))) == 1L))
    }, logical(1))
    seed <- which(candidates)[1]
    expect_warning(m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2) ~ g, d,
                                    cluster="id", n_boot=2, seed=seed), "refits failed")
    expect_equal(m$bootstrap$successful,0)
    q <- predict_mic_quantiles(m,data.frame(g="A"))
    expect_true(all(is.finite(q$estimate)))
    expect_true(all(is.na(q$conf.low) & is.na(q$conf.high)))
    expect_true(all(is.na(tidy_micsurv(m)$std.error)))
})
