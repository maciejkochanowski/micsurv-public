ordinal_frame <- function(n = 400, shift = .9, seed = 8, grid = c(.5, 1, 2, 4)) {
    set.seed(seed)
    arm <- rep(c("early", "late"), each = n / 2)
    lab <- rep(paste0("L", seq_len(10)), length.out = n)
    latent <- exp(log(1) + shift * (arm == "late") + .6 * stats::rlogis(n))
    reading <- vapply(latent, function(v) {
        if (v <= grid[1L]) paste0("<=", grid[1L])
        else if (v > grid[length(grid)]) paste0(">", grid[length(grid)])
        else as.character(grid[findInterval(v, grid) + 1L])
    }, character(1))
    data.frame(arm = arm, lab = lab, mic = reading, stringsAsFactors = FALSE)
}

test_that("the free-cutpoint fit reproduces an independent ordered logistic fit", {
    skip_if_not_installed("MASS")
    d <- ordinal_frame()
    grid <- c(.5, 1, 2, 4)
    fit <- fit_micsurv(mic_to_interval(mic, panel = grid) ~ arm, d)
    out <- mic_ordinal_contrast(fit, "arm")
    cells <- factor(d$mic, levels = c("<=0.5", "1", "2", "4", ">4"), ordered = TRUE)
    reference <- MASS::polr(cells ~ arm, data = d, method = "logistic", Hess = TRUE)
    expect_equal(unname(out$coefficients[length(out$coefficients)]),
                 unname(stats::coef(reference)["armlate"]), tolerance = 1e-5)
    expect_equal(unname(out$cutpoints), unname(reference$zeta), tolerance = 1e-5)
    expect_equal(out$logLik, -reference$deviance / 2, tolerance = 1e-6)
    expect_equal(out$table$std.error[2L],
                 sqrt(diag(solve(reference$Hessian))["armlate"]), tolerance = 1e-4,
                 ignore_attr = TRUE)
    expect_false(out$boundary)
})

test_that("the two rows agree when the parametric baseline is right", {
    d <- ordinal_frame(n = 1200, seed = 15)
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(.5, 1, 2, 4)) ~ arm, d, cluster = lab)
    out <- mic_ordinal_contrast(fit, "arm")$table
    expect_identical(out$source, c("AFT (parametric wells)", "ordinal (free cutpoints)"))
    expect_identical(out$comparison, rep("late", 2L))
    # The data are log-logistic on a geometric grid, which is exactly the shape
    # the AFT row assumes, so the two odds ratios should be close.
    expect_lt(abs(log(out$odds_ratio[1L] / out$odds_ratio[2L])), .15)
    expect_true(all(out$conf.low < out$odds_ratio & out$odds_ratio < out$conf.high))
    expect_identical(out$method[2L], "cluster_sandwich")
    expect_equal(out$df[2L], 9)
})

test_that("the companion separates a shift in a subpopulation from a shift in location", {
    grid <- c(.5, 1, 2, 4, 8)
    reading_of <- function(v) vapply(v, function(u) {
        if (u <= grid[1L]) paste0("<=", grid[1L])
        else if (u > grid[length(grid)]) paste0(">", grid[length(grid)])
        else as.character(grid[findInterval(u, grid) + 1L])
    }, character(1))
    gap <- function(latent) {
        d <- data.frame(arm = rep(c("early", "late"), each = length(latent) / 2),
                        mic = reading_of(latent), stringsAsFactors = FALSE)
        fit <- fit_micsurv(mic_to_interval(mic, panel = grid) ~ arm, d)
        out <- mic_ordinal_contrast(fit, "arm")$table
        abs(log(out$odds_ratio[1L] / out$odds_ratio[2L]))
    }
    set.seed(4)
    n <- 2000
    arm <- rep(c("early", "late"), each = n / 2)
    shift <- .9 * (arm == "late")
    # A location shift of a log-logistic latent is exactly the AFT assumption.
    expect_lt(gap(exp(log(1) + shift + .6 * stats::rlogis(n))), .02)
    # A resistant subpopulation is not a location shift, and the free cutpoints
    # answer differently from cutpoints forced onto log(well)/scale.
    expect_gt(gap(exp(log(1) + shift + ifelse(stats::rbinom(n, 1L, .3) == 1L, 2, 0) +
                      .25 * stats::rlogis(n))), .05)
})

test_that("the companion refuses designs it cannot compare", {
    d <- ordinal_frame(n = 120)
    d$three <- rep(c("a", "b", "c"), length.out = nrow(d))
    d$binary <- as.numeric(d$arm == "late")
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(.5, 1, 2, 4)) ~ arm + three, d)
    expect_error(mic_ordinal_contrast(fit, "three"), "exactly one design column")
    expect_error(mic_ordinal_contrast(fit, "absent"), "one fitted model term")
    bare <- fit_micsurv(mic_to_interval(mic, panel = c(.5, 1, 2, 4)) ~ binary - 1, d)
    expect_error(mic_ordinal_contrast(bare, "binary"), "fitted intercept")
})
