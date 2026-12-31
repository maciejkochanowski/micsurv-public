scan_fixture <- function(n_ref, n_cmp, plate = c(.5, 1, 2, 4)) {
    lab <- c(paste0("<=", plate[1]), as.character(plate[-1]), paste0(">", plate[length(plate)]))
    reading <- c(rep(lab, n_ref), rep(lab, n_cmp))
    list(bounds = mic_to_interval(reading, panel = plate),
         group = factor(rep(c("ref", "cmp"), c(sum(n_ref), sum(n_cmp))), levels = c("ref", "cmp")))
}

test_that("one concentration reproduces the exact conditional test of the two by two table", {
    f <- scan_fixture(c(70, 0, 0, 0, 30), c(50, 0, 0, 0, 50), plate = c(1, 2, 4, 8))
    s <- mic_cutoff_scan(f$bounds, f$group, n_perm = 19999L, seed = 11L)
    # the readings end at 1 and at 8 mg/L only, and both concentrations split the isolates alike
    expect_equal(s$table$cutoff, c(1, 8))
    expect_equal(s$table$above_reference, rep(.3, 2))
    expect_equal(s$table$above_comparison, rep(.5, 2))
    x <- 0:100
    pr <- stats::dhyper(x, 80, 120, 100)
    exact <- sum(pr[abs(x - 40) >= abs(50 - 40) - 1e-9])
    expect_lt(abs(s$p_value - exact), 4 * sqrt(exact * (1 - exact) / 19999))
    expect_equal(s$table$p_single, s$table$p_adjusted)
    z <- (50 - 40) / sqrt(100 * 100 * 80 * 120 / (200^2 * 199))
    expect_equal(s$table$statistic, rep(z, 2))
})

test_that("the scan pays for the choice and contains the breakpoint", {
    f <- scan_fixture(c(60, 80, 40, 15, 5), c(58, 78, 40, 4, 20))
    s <- mic_cutoff_scan(f$bounds, f$group, breakpoint = c(4, 3), n_perm = 4999L, seed = 3L)
    expect_s3_class(s, "mic_cutoff_scan")
    expect_equal(s$table$cutoff, c(.5, 1, 2, 4))
    expect_true(all(s$table$p_adjusted >= s$table$p_single))
    expect_equal(s$p_value, min(s$table$p_adjusted))
    expect_equal(s$cutoff, 4)
    expect_true(s$differ)
    expect_equal(s$breakpoints$p_value[1], s$table$p_single[4])
    expect_equal(s$breakpoints$in_scan, c(TRUE, FALSE))
    expect_true(is.na(s$breakpoints$p_value[2]))
    expect_equal(s$table$above_comparison[4], 20 / 200)
    expect_equal(s$n, c(200L, 200L))
    expect_match(s$sentence, "10.0% and 2.5% of the isolates have an MIC above 4 mg/L", fixed = TRUE)
    expect_output(print(s), "At the breakpoint of 4 mg/L alone")
    again <- mic_cutoff_scan(f$bounds, f$group, breakpoint = c(4, 3), n_perm = 4999L, seed = 3L)
    expect_identical(s, again)
})

test_that("a change in a small resistant fraction is shown where the ranks show none", {
    f <- scan_fixture(c(150, 120, 25, 3, 2), c(150, 120, 12, 3, 15))
    s <- mic_cutoff_scan(f$bounds, f$group, n_perm = 4999L, seed = 5L)
    cells <- rep(1:5, 2)
    w <- c(150, 120, 25, 3, 2, 150, 120, 12, 3, 15)
    rank_p <- suppressWarnings(stats::wilcox.test(rep(cells[1:5], w[1:5]), rep(cells[6:10], w[6:10]))$p.value)
    expect_gt(rank_p, .2)
    expect_lt(s$p_value, .02)
    expect_equal(s$cutoff, 4)
})

test_that("large groups do not overflow", {
    f <- scan_fixture(c(30000, 20000, 9000, 900, 100), c(30000, 20000, 9000, 800, 200))
    s <- mic_cutoff_scan(f$bounds, f$group, n_perm = 999L, seed = 8L)
    expect_false(anyNA(s$table$statistic))
    z <- (200 - 150) / sqrt(6e4 * 6e4 * 300 * (12e4 - 300) / ((12e4)^2 * (12e4 - 1)))
    expect_equal(s$table$statistic[4], z)
    expect_equal(s$p_value, min(s$table$p_adjusted))
})

test_that("identical groups give no difference", {
    f <- scan_fixture(c(40, 30, 20, 5, 5), c(40, 30, 20, 5, 5))
    s <- mic_cutoff_scan(f$bounds, f$group, n_perm = 999L, seed = 1L)
    expect_equal(s$table$statistic, rep(0, 4))
    expect_equal(s$p_value, 1)
    expect_false(s$differ)
    expect_match(s$sentence, "No difference in MICs is shown between .* at none of the tested concentrations")
})

test_that("strata keep a difference between laboratories apart from the groups", {
    # laboratory A reads low and holds mostly the reference group, B reads high
    # and holds mostly the comparison group; within each the groups are alike
    low <- c(60, 30, 10, 0, 0); high <- c(0, 10, 30, 40, 20)
    plate <- c(.5, 1, 2, 4)
    lab <- c("<=0.5", "1", "2", "4", ">4")
    mk <- function(p, n) rep(lab, round(p * n / 100))
    reading <- c(mk(low, 200), mk(low, 40), mk(high, 40), mk(high, 200))
    group <- factor(rep(c("ref", "cmp", "ref", "cmp"), c(200, 40, 40, 200)), levels = c("ref", "cmp"))
    site <- rep(c("A", "B"), each = 240)
    b <- mic_to_interval(reading, panel = plate)
    crude <- mic_cutoff_scan(b, group, n_perm = 999L, seed = 2L)
    within <- mic_cutoff_scan(b, group, strata = site, n_perm = 999L, seed = 2L)
    expect_lt(crude$p_value, .01)
    expect_equal(within$p_value, 1)
    expect_equal(within$strata, 2L)
    expect_equal(within$table$statistic, rep(0, 4))
    # a stratum with one group only adds nothing
    extra <- mic_cutoff_scan(mic_to_interval(c(reading, mk(high, 50)), panel = plate),
                             factor(c(as.character(group), rep("cmp", 50)), levels = c("ref", "cmp")),
                             strata = c(site, rep("C", 50)), n_perm = 999L, seed = 2L)
    expect_equal(extra$table$statistic, within$table$statistic)
    expect_equal(extra$p_value, 1)
})

test_that("concentrations that some readings do not decide are left out", {
    short <- mic_to_interval(c(rep("<=0.5", 30), rep("1", 20), rep("2", 10), rep(">2", 20)), panel = c(.5, 1, 2))
    long <- mic_to_interval(c(rep("<=0.5", 20), rep("1", 20), rep("2", 10), rep("4", 10), rep("8", 10), rep(">8", 10)),
                            panel = c(.5, 1, 2, 4, 8))
    b <- rbind(short, long)
    attr(b, "scale") <- "raw"; attr(b, "unit") <- "mg/L"
    g <- rep(c("one", "two"), each = 80)
    s <- mic_cutoff_scan(b, g, breakpoint = 4, n_perm = 999L, seed = 4L)
    expect_equal(s$table$cutoff, c(.5, 1, 2))
    expect_equal(s$undecided, c(4, 8))
    expect_false(s$breakpoints$in_scan)
    expect_equal(s$groups, c("one", "two"))
})

test_that("each stratum is compared on its own plate", {
    a <- c(rep("<=0.5", 60), rep("1", 20), rep("2", 10), rep(">2", 10),
           rep("<=0.5", 40), rep("1", 20), rep("2", 10), rep(">2", 30))
    bb <- rep(c(rep("<=4", 70), rep("8", 20), rep("16", 5), rep(">16", 5)), 2)
    b <- rbind(mic_to_interval(a, panel = c(.5, 1, 2)), mic_to_interval(bb, panel = c(4, 8, 16)))
    attr(b, "scale") <- "raw"; attr(b, "unit") <- "mg/L"
    g <- factor(rep(rep(c("ref", "cmp"), each = 100), 2), levels = c("ref", "cmp"))
    lab <- rep(c("A", "B"), each = 200)
    # the two plates share no concentration
    expect_error(mic_cutoff_scan(b, g, n_perm = 999L), "No concentration is decided by every reading")
    s <- mic_cutoff_scan(b, g, strata = lab, breakpoint = c(2, 8), n_perm = 4999L, seed = 6L)
    expect_equal(s$table$cutoff, c(.5, 1, 2, 4, 8, 16))
    expect_equal(s$table$isolates, rep(200, 6))
    expect_equal(s$table$strata, rep(1L, 6))
    alone <- mic_cutoff_scan(mic_to_interval(a, panel = c(.5, 1, 2)), g[1:200], n_perm = 999L, seed = 6L)
    expect_equal(s$table$statistic[1:3], alone$table$statistic)
    expect_equal(s$table$statistic[4:6], rep(0, 3))
    expect_equal(s$table$above_comparison[3], .3)
    expect_equal(s$table$above_reference[3], .1)
    expect_true(s$differ)
    expect_equal(s$cutoff, 2)
    expect_gte(s$p_value, alone$p_value - .01)       # three more concentrations were tried
    expect_match(s$sentence, "rests on 1 of the 2 strata (200 of the 400 isolates)", fixed = TRUE)
    expect_equal(s$breakpoints$isolates, c(200, 200))
    expect_output(print(s), "isolates")
})

test_that("plates that overlap are combined on the concentrations both decide", {
    a <- c(rep("<=0.5", 40), rep("1", 20), rep("2", 20), rep("4", 10), rep(">4", 10),
           rep("<=0.5", 30), rep("1", 20), rep("2", 20), rep("4", 10), rep(">4", 20))
    bb <- c(rep("<=2", 50), rep("4", 20), rep("8", 15), rep("16", 10), rep(">16", 5),
            rep("<=2", 40), rep("4", 20), rep("8", 15), rep("16", 10), rep(">16", 15))
    b <- rbind(mic_to_interval(a, panel = c(.5, 1, 2, 4)), mic_to_interval(bb, panel = c(2, 4, 8, 16)))
    attr(b, "scale") <- "raw"; attr(b, "unit") <- "mg/L"
    g <- factor(rep(rep(c("ref", "cmp"), each = 100), 2), levels = c("ref", "cmp"))
    lab <- rep(c("A", "B"), each = 200)
    s <- mic_cutoff_scan(b, g, strata = lab, n_perm = 999L, seed = 9L)
    expect_equal(s$table$cutoff, c(.5, 1, 2, 4, 8, 16))
    expect_equal(s$table$isolates, c(200, 200, 400, 400, 200, 200))
    expect_equal(s$table$strata, c(1L, 1L, 2L, 2L, 1L, 1L))
    mh <- function(a_cmp, a_tot, m, size)
        sum(a_cmp - m * a_tot / size) / sqrt(sum(m * (size - m) * a_tot * (size - a_tot) / (size^2 * (size - 1))))
    expect_equal(s$table$statistic[3], mh(c(30, 60), c(50, 110), c(100, 100), c(200, 200)))
    expect_equal(s$table$statistic[4], mh(c(20, 40), c(30, 70), c(100, 100), c(200, 200)))
    expect_equal(s$table$statistic[6], mh(15, 20, 100, 200))
    expect_equal(s$table$above_comparison[3], 90 / 200)
    # without strata only the shared concentrations are used
    crude <- mic_cutoff_scan(b, g, n_perm = 999L, seed = 9L)
    expect_equal(crude$table$cutoff, c(2, 4))
    expect_equal(crude$undecided, c(.5, 1, 8, 16))
    expect_equal(crude$table$isolates, c(400, 400))
    expect_equal(crude$table$strata, c(0L, 0L))
})

test_that("inputs are checked", {
    f <- scan_fixture(c(10, 10, 10, 10, 10), c(10, 10, 10, 10, 10))
    expect_error(mic_cutoff_scan(f$bounds, f$group, n_perm = 100L), "at least 999")
    expect_error(mic_cutoff_scan(f$bounds, rep("a", 100)), "exactly two groups")
    expect_error(mic_cutoff_scan(f$bounds, f$group[-1]), "one nonmissing value")
    expect_error(mic_cutoff_scan(f$bounds, f$group, strata = c(NA, rep("a", 99))), "strata needs")
    expect_error(mic_cutoff_scan(f$bounds, f$group, breakpoint = -1), "positive concentrations")
    expect_error(mic_cutoff_scan(f$bounds, f$group, strata = as.character(f$group)), "No stratum holds both groups")
    same <- mic_to_interval(rep("1", 20), panel = c(.5, 1, 2))
    expect_error(mic_cutoff_scan(same, rep(c("a", "b"), 10)), "No concentration")
    set.seed(99); before <- stats::runif(1); set.seed(99)
    mic_cutoff_scan(f$bounds, f$group, n_perm = 999L, seed = 7L)
    expect_equal(stats::runif(1), before)
})
