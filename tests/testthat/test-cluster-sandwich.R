sandwich_data <- function(n = 240, seed = 11) {
    set.seed(seed)
    lab <- rep(paste0("L", seq_len(12)), each = n / 12)
    arm <- rep(c("early", "late"), each = n / 2)
    year <- rep(c("2019", "2020"), times = n / 2)
    grid <- c(.25, .5, 1, 2, 4)
    mu <- log(.5) + .8 * (arm == "late") + .2 * (year == "2020") +
        stats::rnorm(length(unique(lab)), 0, .3)[match(lab, unique(lab))]
    latent <- exp(mu + .5 * stats::rlogis(n))
    reading <- vapply(latent, function(v) {
        if (v <= grid[1L]) paste0("<=", grid[1L])
        else if (v > grid[length(grid)]) paste0(">", grid[length(grid)])
        else as.character(grid[findInterval(v, grid) + 1L])
    }, character(1))
    data.frame(lab = lab, arm = arm, year = year, mic = reading, stringsAsFactors = FALSE)
}

test_that("analytic reading scores match numerical derivatives and survival's own", {
    d <- sandwich_data()
    for (family in c("loglogistic", "lognormal", "weibull")) {
        fit <- fit_micsurv(mic_to_interval(mic, panel = c(.25, .5, 1, 2, 4)) ~ arm + year,
                           d, dist = family, cluster = lab)
        scores <- aft_scores(fit)
        # Scores of a maximum likelihood fit sum to zero in every coordinate.
        expect_lt(max(abs(colSums(scores))), 1e-5)
        # Per-reading log likelihood, differentiated by hand in both coordinates.
        bounds <- mic_intervals(fit$y)
        loglik <- function(eta, logscale) {
            z <- function(t) (log(t) - eta) / exp(logscale)
            upper <- switch(family, loglogistic = stats::plogis(z(bounds$right)),
                lognormal = stats::pnorm(z(bounds$right)), weibull = -expm1(-exp(z(bounds$right))))
            lower <- switch(family, loglogistic = stats::plogis(z(bounds$left)),
                lognormal = stats::pnorm(z(bounds$left)), weibull = -expm1(-exp(z(bounds$left))))
            log(ifelse(is.finite(bounds$right), upper, 1) - ifelse(bounds$left > 0, lower, 0))
        }
        eta <- fit$linear.predictors
        step <- 1e-5
        d_eta <- (loglik(eta + step, log(fit$scale)) - loglik(eta - step, log(fit$scale))) / (2 * step)
        d_scale <- (loglik(eta, log(fit$scale) + step) - loglik(eta, log(fit$scale) - step)) / (2 * step)
        expect_equal(unname(scores[, "armlate"]), unname(d_eta * fit$x[, "armlate"]), tolerance = 1e-6)
        expect_equal(unname(scores[, "Log(scale)"]), unname(d_scale), tolerance = 1e-6)
        # survival derives the same linear-predictor score for its own fits.
        reference <- stats::residuals(fit, type = "matrix")
        expect_equal(unname(scores[, 1L]), unname(reference[, "dg"] * fit$x[, 1L]), tolerance = 1e-8)
        # Its log-scale column agrees in absolute value everywhere and in sign
        # for left and right censoring. On interval-censored readings survival
        # up to 3.8-13 carries the opposite sign, so that its column does not
        # sum to zero at the fit; later versions carry the same sign and sum to
        # zero. Either way the sign is the same on every such reading.
        status <- fit$y[, "status"]
        expect_equal(abs(unname(scores[, "Log(scale)"])), abs(unname(reference[, "ds"])),
                     tolerance = 1e-8)
        one_sided <- status %in% c(0L, 2L)
        expect_equal(unname(scores[one_sided, "Log(scale)"]), unname(reference[one_sided, "ds"]),
                     tolerance = 1e-8)
        interval <- status == 3L
        own <- unname(scores[interval, "Log(scale)"])
        theirs <- unname(reference[interval, "ds"])
        same_sign <- isTRUE(all.equal(own, theirs, tolerance = 1e-8))
        opposite_sign <- isTRUE(all.equal(own, -theirs, tolerance = 1e-8))
        expect_true(xor(same_sign, opposite_sign))
        if (same_sign) expect_lt(abs(sum(reference[, "ds"])), 1e-5)
        else expect_gt(abs(sum(reference[, "ds"])), 1)
    }
})

test_that("the sandwich assembly is the one sandwich itself performs", {
    skip_if_not_installed("sandwich")
    d <- sandwich_data()
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(.25, .5, 1, 2, 4)) ~ arm + year,
                       d, cluster = lab)
    ours <- mic_cluster_vcov(fit)
    expect_identical(attr(ours, "n_clusters"), 12L)
    expect_identical(attr(ours, "df"), 11L)
    # sandwich's bread for a survreg fit is n times the model covariance, and
    # vcovCL divides by n twice, so its assembly reduces to this product.
    expect_equal(unname(sandwich::bread(fit) / stats::nobs(fit)), unname(stats::vcov(fit)),
                 tolerance = 1e-10)
    sums <- rowsum(aft_scores(fit), d$lab[fit$analysis_rows], reorder = FALSE)
    manual <- stats::vcov(fit) %*% crossprod(sums) %*% stats::vcov(fit) * (12 / 11)
    expect_equal(unname(ours), unname(manual), tolerance = 1e-12, ignore_attr = TRUE)
    # With sandwich's own estimating functions the result differs, because the
    # scale column it takes from survival is mis-signed on interval readings.
    theirs <- sandwich::vcovCL(fit, cluster = d$lab[fit$analysis_rows], cadjust = TRUE, type = "HC0")
    expect_false(isTRUE(all.equal(unname(theirs), unname(ours), tolerance = 1e-3)))
})

test_that("sandwich contrast intervals use t(G-1) and the robust variance", {
    d <- sandwich_data()
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(.25, .5, 1, 2, 4)) ~ arm + year,
                       d, cluster = lab)
    profiles <- data.frame(arm = c("early", "late"), year = "2019", stringsAsFactors = FALSE)
    out <- cluster_contrast(fit, profiles, uncertainty = c("model", "cluster_sandwich"))$table
    robust <- out[out$method == "cluster_sandwich", ]
    expect_identical(robust$status, "ok")
    expect_identical(robust$df, 11L)
    v <- mic_cluster_vcov(fit)
    dx <- c(0, 1, 0)
    se <- sqrt(drop(crossprod(dx, v[seq_len(3L), seq_len(3L)] %*% dx)))
    expect_equal(robust$std.error, se, tolerance = 1e-8)
    expect_equal(log(robust$conf.high / robust$ratio),
                 stats::qt(.025, 11L, lower.tail = FALSE) * se, tolerance = 1e-8)
    # The robust interval answers a different question than the model interval.
    expect_false(isTRUE(all.equal(robust$conf.low, out$conf.low[out$method == "model"])))
})

test_that("a sandwich needs clusters and reports its own note", {
    d <- sandwich_data(seed = 5)
    plain <- fit_micsurv(mic_to_interval(mic, panel = c(.25, .5, 1, 2, 4)) ~ arm, d)
    expect_error(mic_cluster_vcov(plain), "cluster")
    one <- fit_micsurv(mic_to_interval(mic, panel = c(.25, .5, 1, 2, 4)) ~ arm, d,
                       cluster = rep("single", nrow(d)))
    expect_error(mic_cluster_vcov(one), "at least two clusters")
    note <- ci_interpretation("cluster_sandwich", "ok", "", 3L)
    expect_match(note, "sandwich standard error is downward biased")
})
