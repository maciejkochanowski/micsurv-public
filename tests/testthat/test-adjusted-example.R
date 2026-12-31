test_that("the first analysis reports adjusted group effects and conditional quantiles", {
    env <- new.env(parent = globalenv())
    sys.source(system.file("examples", "narms_adjusted.R", package = "micsurv",
                           mustWork = TRUE), env)
    expect_equal(nrow(env$imported$problems), 0L)
    expect_equal(nobs(env$year_factor), 2090L)
    expect_identical(attr(terms(env$year_factor), "term.labels"),
                     c("year_group", "product", "state"))
    contrast <- subset(env$annual_contrasts, term == "year_group2014")
    expect_equal(contrast$fold_change, 1.2453839, tolerance = 1e-6)
    expect_equal(c(contrast$conf.low, contrast$conf.high),
                 c(1.1752001, 1.319759), tolerance = 1e-6)
    expect_equal(contrast$log2_shift, log2(contrast$fold_change))

    q <- env$adjusted_quantiles
    expect_identical(q$year_group, rep(c("2010", "2014"), each = 2))
    expect_equal(q$prob, rep(c(.5, .9), 2))
    expect_true(all(q$product == "GB" & q$state == "GA"))
    expect_equal(q$estimate, c(.4496175, .7316813, .5599464, .9112242), tolerance = 1e-6)
    expect_equal(q$estimate[3:4] / q$estimate[1:2], rep(contrast$fold_change, 2))
    expect_true(all(q$panel_status == "aft_within_panel_range" & q$panel_span_fraction == 1))
    expect_true(all(q$n_known_panels == q$n_matched))
})

test_that("the printed summary introduces the fitted formula and interpretable effects", {
    dat <- data.frame(mic = c(1, 2, 4, 2, 4, 8), group = rep(c("A", "B"), each = 3))
    dat$bounds <- mic_to_interval(dat$mic, dilution_factor = 2)
    specification <- bounds ~ group
    model <- fit_micsurv(specification, dat)
    report <- summary(model)
    lines <- capture.output(print(report))
    expect_equal(report$formula, specification)
    expect_true(any(grepl("bounds ~ group", lines, fixed = TRUE)))
    expect_lt(grep("MIC effects", lines), grep("Model coefficients", lines))
    expect_true(any(grepl("log2_shift", lines, fixed = TRUE)))
    expect_equal(report$effects$fold_change, tidy_micsurv(model)$fold_change)
    expect_equal(report$table["groupB", "Value"], unname(coef(model)["groupB"]))
    intercept_only <- fit_micsurv(bounds ~ 1, dat)
    expect_true(any(grepl("predict_mic_quantiles()", capture.output(summary(intercept_only)),
                          fixed = TRUE)))
})
