test_that("the degenerate component recovers a planted high subpopulation", {
    grid <- 2^(-4:2)
    set.seed(20261216)
    n <- 4000L
    arm <- rep(c("a", "b"), each = n / 2L)
    high <- stats::runif(n) < ifelse(arm == "a", 0.03, 0)
    latent <- exp(-2 + 0.8 * (arm == "b") + 0.5 * stats::rlogis(n))
    reading <- ifelse(high, paste0(">", grid[length(grid)]), tail_reading(latent, grid))
    d <- data.frame(arm = factor(arm, levels = c("a", "b")))
    d$bounds <- mic_to_interval(reading, panel = grid)
    fit <- mic_tail_mixture(bounds ~ arm, d, component = "above_panel", eligible = d$arm == "a")
    expect_s3_class(fit, "micsurv_tail_mixture")
    expect_equal(fit$status, "ok")
    # The planted share is 3% of the eligible arm and the planted shift is log(0.8).
    expect_equal(fit$share, 0.03, tolerance = 0.4)
    expect_equal(unname(stats::coef(fit)["armb"]), 0.8, tolerance = 0.15)
    expect_equal(fit$n, n)
    expect_equal(fit$n_eligible, n / 2)
    expect_output(print(fit), "lies above the highest\\s+concentration of its plate")
})

test_that("ignoring a planted high subpopulation inflates the scale, and the mixture does not", {
    grid <- 2^(-4:2)
    set.seed(11L)
    n <- 3000L
    high <- stats::runif(n) < 0.04
    latent <- exp(-2 + 0.5 * stats::rlogis(n))
    reading <- ifelse(high, paste0(">", grid[length(grid)]), tail_reading(latent, grid))
    d <- data.frame(one = rep(1, n))
    d$bounds <- mic_to_interval(reading, panel = grid)
    single <- fit_micsurv(bounds ~ 1, d)
    mixture <- mic_tail_mixture(bounds ~ 1, d, component = "above_panel")
    expect_gt(single$scale, mixture$scale[1])
    expect_equal(mixture$scale[1], 0.5, tolerance = 0.12)
    expect_gt(mixture$loglik, stats::logLik(single)[1])
})

test_that("the shifted component shares the covariate effect with the body", {
    grid <- 2^(-3:3)
    set.seed(5L)
    n <- 4000L
    arm <- rep(c("a", "b"), each = n / 2L)
    second <- stats::runif(n) < 0.06
    latent <- exp(-1 + 0.7 * (arm == "b") + 2.5 * second + 0.4 * stats::rlogis(n))
    d <- data.frame(arm = factor(arm, levels = c("a", "b")))
    d$bounds <- mic_to_interval(tail_reading(latent, grid), panel = grid)
    fit <- mic_tail_mixture(bounds ~ arm, d, component = "shift")
    expect_equal(fit$share, 0.06, tolerance = 0.5)
    expect_gt(fit$shift, 1)
    expect_equal(unname(stats::coef(fit)["armb"]), 0.7, tolerance = 0.2)
    expect_output(print(fit), "divides the isolates into two groups")
})

test_that("a second component with no readings of its own is refused, not fitted", {
    grid <- c(1, 2, 4)
    d <- data.frame(arm = rep(c("a", "b"), each = 30))
    d$bounds <- mic_to_interval(rep(c("1", "2", "2", "4", "<=1", "2"), 10), panel = grid)
    expect_error(mic_tail_mixture(bounds ~ arm, d, component = "above_panel"),
                 class = "micsurv_tail_unidentified")
    # And neither is a set in which every eligible reading is above the top well.
    all_high <- data.frame(arm = rep(c("a", "b"), each = 20))
    all_high$bounds <- mic_to_interval(rep(">4", 40), panel = grid)
    expect_error(mic_tail_mixture(bounds ~ arm, all_high, component = "above_panel"),
                 class = "micsurv_tail_unidentified")
    expect_error(mic_tail_mixture(bounds ~ arm, d, component = "above_panel",
                                  eligible = rep(FALSE, nrow(d))),
                 "No reading may belong")
})

test_that("the likelihood ratio uses the boundary null and separate scales are available", {
    grid <- 2^(-4:2)
    set.seed(3L)
    n <- 2000L
    arm <- rep(c("a", "b"), each = n / 2L)
    high <- stats::runif(n) < ifelse(arm == "a", 0.05, 0)
    latent <- exp(-2 + 0.6 * (arm == "b") + ifelse(arm == "a", 0.4, 0.8) * stats::rlogis(n))
    d <- data.frame(arm = factor(arm, levels = c("a", "b")))
    d$bounds <- mic_to_interval(ifelse(high, paste0(">", grid[length(grid)]),
                                       tail_reading(latent, grid)), panel = grid)
    fit <- mic_tail_mixture(bounds ~ arm, d, component = "above_panel",
                            eligible = d$arm == "a", strata = d$arm)
    expect_length(fit$scale, 2L)
    test <- mic_tail_mixture_test(fit)
    expect_equal(test$df, 1L)
    expect_lt(test$p_value, 0.05)
    # The halved chi-square is the boundary correction, not a two-sided p value.
    expect_equal(test$p_value,
                 0.5 * stats::pchisq(test$statistic, 1L, lower.tail = FALSE))
    expect_gt(test$loglik_two_components, test$loglik_one_component)
})

test_that("frequency counts give the same fit as repeated rows", {
    grid <- c(0.5, 1, 2, 4)
    readings <- c("<=0.5", "1", "2", "4", ">4")
    counts <- c(40L, 60L, 30L, 10L, 5L)
    long <- data.frame(one = rep(1, sum(counts)))
    long$bounds <- mic_to_interval(rep(readings, counts), panel = grid)
    short <- data.frame(one = rep(1, length(readings)), n = counts)
    short$bounds <- mic_to_interval(readings, panel = grid)
    a <- mic_tail_mixture(bounds ~ 1, long, component = "above_panel")
    b <- mic_tail_mixture(bounds ~ 1, short, component = "above_panel", count = short$n)
    expect_equal(a$loglik, b$loglik, tolerance = 1e-6)
    expect_equal(unname(stats::coef(a)), unname(stats::coef(b)), tolerance = 1e-4)
    expect_equal(a$share, b$share, tolerance = 1e-4)
    expect_equal(a$n, b$n)
})

test_that("a component carried by a handful of readings is flagged, not hidden", {
    grid <- c(0.5, 1, 2, 4)
    # A tight body around 1 mg/L cannot explain three readings above the top well,
    # so the share stays off its boundary and rests on those three alone.
    readings <- rep(c("<=0.5", "1", "2", ">4"), c(60, 240, 60, 3))
    d <- data.frame(one = rep(1, length(readings)))
    d$bounds <- mic_to_interval(readings, panel = grid)
    fit <- mic_tail_mixture(bounds ~ 1, d, component = "above_panel")
    expect_gt(fit$share, 1e-4)
    expect_equal(fit$status, "thin_support")
    expect_match(fit$reason, "3 reading")
    expect_output(print(fit), "thin_support")
    # With enough readings above the top well the cue does not fire.
    plenty <- rep(c("<=0.5", "1", "2", ">4"), c(60, 240, 60, 25))
    e <- data.frame(one = rep(1, length(plenty)))
    e$bounds <- mic_to_interval(plenty, panel = grid)
    expect_equal(mic_tail_mixture(bounds ~ 1, e, component = "above_panel")$status, "ok")
})
