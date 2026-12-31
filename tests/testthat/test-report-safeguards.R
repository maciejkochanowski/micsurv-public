# The report must reach the same decision whichever way the bounds are handed over, and
# results must not depend on whether isolates are given one per row or as counts.

pigs_1718 <- function() {
    p <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    p <- p[p$year != 2019, ]
    p <- p[rep(seq_len(nrow(p)), p$n), ]
    p$year <- factor(p$year)
    p$bounds <- mic_to_interval(p$reading, panel = 2^(0:5))
    p
}
poultry <- function(year) {
    g <- utils::read.csv(system.file("extdata", "europe_poultry", "frequencies.csv",
        package = "micsurv", mustWork = TRUE))
    g <- g[g$year == year, ]
    g$b <- mic_to_interval(as.character(g$reading), panel = 2^(1:6))
    g
}
no_ratio <- "These MICs do not show how many times the median MIC of 2018 differs from that of 2017."

test_that("a ratio the plate cannot fix is withheld however the bounds are given", {
    d <- pigs_1718()
    pair <- data.frame(year = factor(c("2017", "2018")))
    m <- fit_micsurv(bounds ~ year, d)
    whole <- mic_identification_report(m, pair, uncertainty = "model", bounds = mic_quantile_bounds(d$bounds, .5))
    expect_equal(whole$table$branch, 3L)
    expect_equal(whole$sentence, no_ratio)
    early <- mic_identification_report(cluster_contrast(m, pair, uncertainty = "model"), uncertainty = "model")
    expect_equal(early$table$branch, 3L)
    expect_equal(early$sentence, no_ratio)
})

test_that("the MIC50 row decides about the ratio of medians, wherever it stands", {
    # MIC50 on the plate in both groups, MIC90 beyond it in both
    grid <- c(1, 2, 4, 8)
    d <- data.frame(g = factor(rep(c("a", "b"), each = 200)))
    d$bounds <- mic_to_interval(c(rep(c("<=1", "2", "4", "8", ">8"), c(40, 80, 40, 10, 30)),
                                  rep(c("<=1", "2", "4", "8", ">8"), c(20, 40, 80, 20, 40))), panel = grid)
    m <- fit_micsurv(bounds ~ g, d)
    pair <- data.frame(g = factor(c("a", "b")))
    lim <- function(p) mic_quantile_bound_ci(d$bounds, p, group = d$g, reference = "a", comparison = "b",
                                             n_boot = 20L, seed = 1L)
    one <- mic_identification_report(m, pair, uncertainty = "model", bounds = lim(c(.5, .9)))
    two <- mic_identification_report(m, pair, uncertainty = "model", bounds = lim(c(.9, .5)))
    only90 <- mic_identification_report(m, pair, uncertainty = "model", bounds = lim(.9))
    expect_lt(one$table$branch, 3L)
    expect_equal(two$sentence, one$sentence)
    expect_equal(only90$sentence, one$sentence)
})

test_that("a share outside 0 to 100% is not written as a share", {
    d <- pigs_1718()
    m <- fit_micsurv(bounds ~ year, d)
    pair <- data.frame(year = factor(c("2017", "2018")))
    ck <- structure(list(table = data.frame(scheme = "S/R", index_readings = .515, index_categories = .495,
        share_shown = -.352, share_low = NA_real_, share_high = NA_real_)), class = "mic_category_check")
    said <- c("In the categories of S/R the difference runs the other way.", "In the categories of S/R no difference is shown.",
              "whether they show a difference was not tested.")
    differ <- c(TRUE, FALSE, NA)
    for (k in 1:3) {
        ck$table$categories_differ <- differ[k]
        r <- mic_identification_report(m, pair, uncertainty = "model", category = ck)
        expect_no_match(r$sentence, "-35.2%", fixed = TRUE)
        expect_match(r$sentence, said[k], fixed = TRUE)
        for (other in said[-k]) expect_no_match(r$sentence, other, fixed = TRUE)
        expect_no_match(paste(capture.output(print(r)), collapse = " "), "-35.2%", fixed = TRUE)
    }
})

test_that("a fitted ratio outside the range the readings allow says so", {
    d <- data.frame(g = factor(rep(c("a", "b"), each = 100)))
    d$bounds <- mic_to_interval(c(rep(c("<=1", "2", "4", "8", "16", "32"), c(46, 6, 2, 2, 22, 22)),
                                  rep(c("<=1", "2", "4", "8", "16", "32"), c(40, 4, 2, 2, 26, 26))), panel = 2^(0:6))
    m <- fit_micsurv(bounds ~ g, d)
    r <- mic_identification_report(m, data.frame(g = factor(c("a", "b"))), uncertainty = "model")
    expect_lt(r$table$branch, 3L)
    expect_true(r$table$ratio < r$table$bound_low || r$table$ratio > r$table$bound_high)
    expect_match(r$sentence, "The MICs themselves place this ratio between", fixed = TRUE)
})

test_that("counts and one row per isolate give one two-component fit, at the best solution", {
    g <- poultry(2014)
    long <- g[rep(seq_len(nrow(g)), g$n), ]
    a <- mic_tail_mixture(b ~ 1, g, component = "shift", count = g$n)
    b <- mic_tail_mixture(b ~ 1, long, component = "shift")
    expect_equal(a$loglik, b$loglik, tolerance = 1e-6)
    expect_equal(a$share, b$share, tolerance = 1e-3)
    expect_gt(a$loglik, -1215.8)
    expect_equal(a$status, "ok")
    # two groups at the two ends of the plate: the fit used to stop at -840.7 without a second group
    p <- pigs_1718()
    expect_gt(mic_tail_mixture(bounds ~ year, p, component = "shift")$loglik, -736)
})

test_that("a breakpoint next to which nobody reads is still reported", {
    d <- pigs_1718()
    s <- mic_cutoff_scan(d$bounds, d$year, breakpoint = 2, n_perm = 999L, seed = 1L)
    above <- vapply(c("2017", "2018"), function(y) mean(d$bounds$left[d$year == y] >= 2), numeric(1))
    expect_equal(c(s$breakpoints$above_reference, s$breakpoints$above_comparison), unname(above))
    expect_true(is.finite(s$breakpoints$p_value))
    expect_no_match(paste(capture.output(print(s)), collapse = " "), "do not tell for every isolate")
    # no resistant isolate in either group
    b <- mic_to_interval(rep(c("<=0.25", "0.5", "1", "0.5", "1"), c(40, 30, 10, 60, 20)), panel = 2^(-2:4))
    g <- factor(rep(c("a", "b"), each = 80))
    z <- mic_cutoff_scan(b, g, breakpoint = 4, n_perm = 999L, seed = 1L)
    expect_equal(c(z$breakpoints$above_reference, z$breakpoints$above_comparison), c(0, 0))
    expect_false(z$breakpoints$differ)
    expect_match(gsub("\\s+", " ", paste(capture.output(print(z)), collapse = " ")), "At the breakpoint of 4 mg/L alone, 0.0% and 0.0% of the isolates have a higher MIC:", fixed = TRUE)
    # a concentration that some readings do not decide is still named as such
    u <- mic_cutoff_scan(b, g, breakpoint = .75 / 2, n_perm = 999L, seed = 1L)
    expect_match(gsub("\\s+", " ", paste(capture.output(print(u)), collapse = " ")), "The breakpoint of 0.375 mg/L cannot be compared: the plates do not tell for every isolate", fixed = TRUE)
})

test_that("mic_compare() reports the breakpoint and the concentrations it had to leave out", {
    d <- pigs_1718()
    r <- mic_compare(d, "year", breakpoint = 16, n_perm = 999L, seed = 1L)
    expect_match(paste(r$sentence, collapse = " "), "At the breakpoint of 16 mg/L alone, 83.4% and 79.7% of the isolates have a higher MIC: no difference is shown", fixed = TRUE)
    plate <- list(c(.5, 1, 2, 4), c(1, 2, 4))[rep(1:2, each = 40)]
    e <- data.frame(year = rep(c("2019", "2020"), 40),
                    reading = c(rep(c("<=0.5", "1", "2", ">4"), 10), rep(c("<=1", "2", "4", ">4"), 10)))
    e$bounds <- do.call(rbind, Map(function(v, p) mic_to_interval(v, panel = p), e$reading, plate))
    attr(e$bounds, "scale") <- "raw"; attr(e$bounds, "unit") <- "mg/L"
    s <- paste(mic_compare(e, "year", n_perm = 999L, seed = 1L)$sentence, collapse = " ")
    expect_match(s, "Concentrations not compared, because not every plate tells which MICs are higher: 0.5 mg/L.", fixed = TRUE)
})

test_that("counts are resampled as isolates, not as rows", {
    g <- poultry(2014)
    g$half <- rep(c("a", "b"), length.out = nrow(g))
    long <- g[rep(seq_len(nrow(g)), g$n), ]
    a <- mic_quantile_bound_ci(g$b, .5, count = g$n, n_boot = 199L, seed = 1L)
    b <- mic_quantile_bound_ci(long$b, .5, n_boot = 199L, seed = 1L)
    expect_equal(a$n_units, b$n_units)
    expect_equal(a$table, b$table)
})

test_that("every print of a fitted ratio says when the plates do not fix it", {
    p <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    p <- p[p$year != 2019, ]
    p$plate <- "P"
    x <- import_mic_table(p, list(P = 2^(0:5)), "reading", "plate", default_unit = "mg/L", count = "n")
    x$data$year <- factor(x$data$year)
    pair <- data.frame(year = factor(c("2017", "2018")))
    r <- mic_contrast_report(x, bounds ~ year, pair, "Enterococcus faecalis", "tetracycline",
                             single_pair = TRUE, uncertainty = "model")
    expect_match(gsub("\\s+", " ", paste(capture.output(print(r)), collapse = " ")),
                 "The plates do not reach the MIC50 of both groups, so this figure rests on the shape assumed", fixed = TRUE)
    m <- fit_micsurv(bounds ~ year, x$data, count = n, n_boot = 0L)
    d <- mic_distribution_report(x, bounds ~ year, pair, "Enterococcus faecalis", "tetracycline", single_pair = TRUE)
    l <- mic_information_ladder(m, pair, mic_category_check(d, list("R" = 8), n_boot = 0L), uncertainty = "model")
    expect_match(l$ratio_note, "The plates do not reach the MIC50 of both groups", fixed = TRUE)
})

test_that("the test for a shifted second group keeps its level", {
    grid <- 2^(-3:3)
    read <- function(v) as.character(cut(v, c(-Inf, grid, Inf),
        labels = c(paste0("<=", grid[1]), grid[-1], paste0(">", grid[length(grid)]))))
    one <- function(v) {
        d <- data.frame(o = rep(1, length(v)))
        d$b <- mic_to_interval(read(v), panel = grid)
        mic_tail_mixture(b ~ 1, d, component = "shift")
    }
    # 60 samples of one group: at the 5% level more than 9 alarms have a chance below 0.1%,
    # and the reference used before gave 13 to 18
    set.seed(20261227)
    p <- replicate(60, mic_tail_mixture_test(one(exp(-.5 + .5 * stats::rlogis(200))))$p_value)
    expect_lte(sum(p < .05), 9L)
    # two groups five dilutions apart are found, with and without simulation
    f <- one(exp(-1 + 5 * log(2) * (seq_len(200) > 170) + .3 * stats::rlogis(200)))
    a <- mic_tail_mixture_test(f)
    b <- mic_tail_mixture_test(f, n_boot = 99L, seed = 1L)
    expect_equal(a$df, 2L)
    expect_lt(a$p_value, .001)
    expect_equal(b$p_value, .01)
    expect_identical(b, mic_tail_mixture_test(f, n_boot = 99L, seed = 1L))
})
