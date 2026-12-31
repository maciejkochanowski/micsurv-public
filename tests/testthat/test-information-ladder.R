ladder_inputs <- function() {
    d <- read.csv(system.file("extdata", "narms_ecoli_gentamicin_2010_2014.csv", package = "micsurv"))
    d <- d[d$plate == "CMV2AGNF" & d$year %in% 2011:2012, ]
    x <- import_mic_table(d, list(CMV2AGNF = 2^(-2:4)), "MIC_mg_L", "plate", "operator",
                          default_unit = "mg/L", source = "FDA", count = "n")
    x$data$year <- factor(x$data$year)
    both <- data.frame(year = factor(c("2011", "2012")), product_code = "GB", state = "GA")
    r <- mic_distribution_report(x, bounds ~ year + product_code + state, both,
                                 "Escherichia coli", "Gentamicin", single_pair = TRUE)
    check <- mic_category_check(r, list("S<=4, I 8, R>=16" = c(4, 8), "above 0.5" = .5), n_boot = 0L)
    fit <- fit_micsurv(bounds ~ year + product_code + state, x$data, count = n, n_boot = 0L)
    list(fit = fit, both = both, check = check)
}

test_that("every rung by the rank criterion is the rank comparison of the category check", {
    z <- ladder_inputs()
    l <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model", criterion = "rank")
    t <- l$table
    expect_identical(t$level, c("exact MIC", "plate reading", "categories", "categories"))
    cc <- cluster_contrast(z$fit, z$both, uncertainty = "model")$table
    plan <- z$check$planning
    v <- plan$readings_vs_exact[1]
    expect_equal(l$ratio, cc$ratio)
    expect_equal(c(l$conf.low, l$conf.high), c(cc$conf.low, cc$conf.high))
    expect_equal(t$kept_of_exact, c(1, v, v * plan$information_kept), tolerance = 1e-12)
    expect_equal(t$multiplier[3:4], 1 / plan$information_kept, tolerance = 1e-12)
    expect_equal(t$isolates_equivalent[3:4], plan$isolates_equivalent)
    # written out from the planning terms: readings, then the same with the variance of an exact MIC
    za <- qnorm(.975); zb <- qnorm(.8)
    need <- function(d, v0, v1, scale = 1) l$n * scale * ((za * sqrt(v0) + zb * sqrt(v1)) / abs(d))^2
    chance <- function(d, v0, v1, scale = 1) pnorm((abs(d) / sqrt(scale) - za * sqrt(v0)) / sqrt(v1))
    r <- need(plan$effect_readings[1], plan$null_readings[1], plan$observed_readings[1])
    expect_equal(t$isolates_needed, ceiling(c(r * v, r,
        need(plan$effect_categories, plan$null_categories, plan$observed_categories))))
    expect_equal(t$power, c(chance(plan$effect_readings[1], plan$null_readings[1], plan$observed_readings[1], v),
        chance(plan$effect_readings[1], plan$null_readings[1], plan$observed_readings[1]),
        chance(plan$effect_categories, plan$null_categories, plan$observed_categories)), tolerance = 1e-12)
    # a coarser record never needs fewer isolates here
    expect_true(all(diff(t$isolates_needed[1:3]) >= 0))
    expect_equal(plan$design_effect, c(1, 1))
    expect_equal(plan$design_effect_readings, c(1, 1))
    # the categories show the share of the difference that the category check reports
    expect_equal(plan$effect_categories / plan$effect_readings, z$check$table$share_shown, tolerance = 1e-10)
    expect_match(l$sentence, "a ratio of MICs of .* isolates from the MICs")
    expect_null(l$difference)
    expect_output(print(l), "isolates_needed")
})

test_that("the ladder rejects inputs it cannot use", {
    z <- ladder_inputs()
    expect_error(mic_information_ladder(z$fit, z$both, list()), "mic_category_check")
    expect_error(mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model", power = .4), "power")
})

test_that("one breakpoint and one stratum give the sample size for two proportions", {
    # 200 isolates a group on a plate 0.25 to 16 mg/L; 30 and 70 read above 1 mg/L
    d <- data.frame(grp = rep(c("a", "b"), each = 200),
                    mic = c(rep(c("0.5", "1", "2", "4"), c(90, 80, 20, 10)), rep(c("0.5", "1", "2", "4"), c(50, 80, 40, 30))),
                    panel = "P", organism = "X", antibiotic = "Y")
    d$grp <- factor(d$grp)
    x <- import_mic_table(d, list(P = 2^(-2:4)), "mic", "panel", default_unit = "mg/L")
    both <- data.frame(grp = factor(c("a", "b")))
    r <- mic_distribution_report(x, bounds ~ grp, both, "X", "Y", aft = FALSE,
                                 organism_col = "organism", antibiotic_col = "antibiotic")
    check <- mic_category_check(r, list("above 1" = 1), n_boot = 0L)
    l <- mic_information_ladder(fit_micsurv(bounds ~ grp, x$data), both, check, uncertainty = "model")
    p1 <- 30 / 200; p2 <- 70 / 200; pm <- (p1 + p2) / 2
    per_group <- (qnorm(.975) * sqrt(2 * pm * (1 - pm)) + qnorm(.8) * sqrt(p1 * (1 - p1) + p2 * (1 - p2)))^2 / (p2 - p1)^2
    expect_equal(l$table$isolates_needed[3], ceiling(2 * per_group))
    # with resampled clusters the number grows by the design effect
    set.seed(3)
    wide <- mic_category_check(r, list("above 1" = 1), cluster = sample(rep(seq_len(40), 10)), n_boot = 200L, seed = 1)
    expect_gt(wide$planning$design_effect, 0)
    lw <- mic_information_ladder(fit_micsurv(bounds ~ grp, x$data), both, wide, uncertainty = "model",
                                 criterion = "rank")
    expect_equal(lw$table$isolates_needed[3], ceiling(2 * per_group * wide$planning$design_effect))
    expect_equal(check$planning$effect_categories, (p2 - p1) / 2, tolerance = 1e-12)
})

ladder_pair <- function(n_ref, n_cmp, farm = NULL, n_boot = 0L, breakpoint = 1) {
    lab <- c("<=0.25", "0.5", "1", "2", "4", "8", "16", ">16")
    d <- data.frame(grp = factor(rep(c("a", "b"), c(sum(n_ref), sum(n_cmp)))),
                    mic = c(rep(lab, n_ref), rep(lab, n_cmp)), panel = "P", organism = "X", antibiotic = "Y")
    if (!is.null(farm)) d$farm <- farm
    x <- import_mic_table(d, list(P = 2^(-2:4)), "mic", "panel", default_unit = "mg/L")
    both <- data.frame(grp = factor(c("a", "b")))
    r <- mic_distribution_report(x, bounds ~ grp, both, "X", "Y", aft = FALSE,
                                 organism_col = "organism", antibiotic_col = "antibiotic")
    list(both = both, fit = fit_micsurv(bounds ~ grp, x$data), data = x$data, group = d$grp,
         check = mic_category_check(r, list(cut = breakpoint), cluster = if (!is.null(farm)) "farm",
                                    n_boot = n_boot, seed = 4L))
}

test_that("the scan criterion follows the scan of the readings and of the breakpoint", {
    # a change inside the susceptible category: the readings show it, the breakpoint 4 mg/L does not
    z <- ladder_pair(c(60, 70, 40, 16, 8, 3, 2, 1), c(30, 60, 60, 36, 8, 3, 2, 1), breakpoint = 4)
    l <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model")
    t <- l$table
    expect_identical(l$criterion, "scan")
    expect_true(z$check$table$readings_differ)
    expect_false(z$check$table$categories_differ)
    expect_true(is.finite(t$needed_high[2]))
    expect_identical(t$isolates_needed[3], Inf)
    # nothing is claimed for an exact MIC, whose share of information stays
    expect_true(is.na(t$isolates_needed[1]))
    expect_equal(t$kept_of_exact[1], 1)
    expect_equal(t$kept_of_exact, mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model",
                                                         criterion = "rank")$table$kept_of_exact)
    expect_output(print(l), "none suffices")
    # the same answer at every call, and the caller's random state untouched
    set.seed(99); u <- stats::runif(1); set.seed(99)
    expect_identical(mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model"), l)
    expect_equal(stats::runif(1), u)
})

test_that("the size of the scan is the size at which drawn studies show the difference", {
    n_ref <- c(60, 70, 40, 16, 8, 3, 2, 1); n_cmp <- c(45, 65, 50, 26, 8, 3, 2, 1)
    z <- ladder_pair(n_ref, n_cmp)
    need <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model")$table$isolates_needed[2:3]
    set.seed(12)
    b <- mic_to_interval(c("<=0.25", "0.5", "1", "2", "4", "8", "16", ">16"), panel = 2^(-2:4))
    shown <- replicate(300, {
        g <- ceiling(need[1] / 2)
        i <- c(sample(8, g, TRUE, n_ref), sample(8, g, TRUE, n_cmp))
        d <- b[i, ]; attr(d, "scale") <- "raw"; attr(d, "unit") <- "mg/L"
        mic_cutoff_scan(d, rep(c("a", "b"), each = g), n_perm = 999L)$differ
    })
    expect_gt(mean(shown), .72)
    expect_lt(mean(shown), .88)
})

test_that("limits of the isolates needed end exactly where the scan ends", {
    counts <- list(c(50, 70, 40, 25, 10, 3, 1, 1), c(47, 68, 42, 26, 12, 3, 1, 1), c(42, 66, 44, 30, 13, 3, 1, 1),
                   c(38, 64, 46, 32, 15, 3, 1, 1), c(34, 60, 48, 36, 17, 3, 1, 1))
    for (k in 2:5) {
        z <- ladder_pair(counts[[1]], counts[[k]])
        t <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model")$table
        expect_identical(is.finite(t$needed_high[2]), z$check$table$readings_differ)
        expect_identical(is.finite(t$needed_high[3]), z$check$table$categories_differ)
    }
})

test_that("clusters of like isolates raise the number needed", {
    n_ref <- c(120, 140, 80, 32, 16, 6, 4, 2); n_cmp <- c(60, 120, 120, 72, 16, 6, 4, 2)
    alone <- ladder_pair(n_ref, n_cmp)
    # farms of ten isolates with neighbouring readings
    farm <- rep(seq_len(80), each = 10)
    herd <- ladder_pair(n_ref, n_cmp, farm = farm)
    a <- mic_information_ladder(alone$fit, alone$both, alone$check, uncertainty = "model")$table
    h <- mic_information_ladder(alone$fit, alone$both, herd$check, uncertainty = "model")$table
    expect_gt(h$isolates_needed[2], 3 * a$isolates_needed[2])
    expect_gt(h$isolates_needed[3], 3 * a$isolates_needed[3])
})

test_that("categories that separate the groups completely have a number", {
    z <- ladder_pair(c(25, 25, 50, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 50, 25, 25, 0), breakpoint = 2)
    for (k in c("scan", "rank")) {
        t <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model", criterion = k)$table
        expect_equal(t$isolates_needed[2:3], c(10, 10))
        expect_equal(t$power[2:3], c(1, 1))
    }
})

test_that("with few clusters the number is confirmed by drawing whole clusters", {
    n_ref <- c(60, 70, 40, 16, 8, 3, 2, 1); n_cmp <- c(20, 40, 60, 50, 20, 6, 3, 1)
    farm <- c(rep(seq_len(20), each = 10), rep(seq_len(20), each = 10))
    z <- ladder_pair(n_ref, n_cmp, farm = farm)
    need <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model")$table$isolates_needed[2]
    cl <- z$check$scan$clusters
    expect_true(is.finite(need))
    set.seed(5)
    use <- z$check$scan$use[[1]]; s <- z$check$scan$statistic
    use <- use[is.finite(s[use])]; up <- sign(s[use])
    shown <- micsurv:::scan_drawn_clusters(cl$counts, cl$columns, cl$grids, use, up,
                                           rep(need / 400, 400), .95)
    expect_gt(mean(shown), .70)
    expect_lt(mean(shown), .90)
})

test_that("a cluster test is never planned with fewer than six clusters", {
    # ten laboratories of 200 isolates that all show the same large difference
    n_ref <- 10 * c(30, 30, 20, 10, 6, 2, 1, 1); n_cmp <- 10 * c(1, 1, 2, 6, 10, 20, 30, 30)
    lab <- c(unlist(lapply(n_ref, function(k) rep(seq_len(10), length.out = k))),
             unlist(lapply(n_cmp, function(k) rep(seq_len(10), length.out = k))))
    z <- ladder_pair(n_ref, n_cmp, farm = lab)
    t <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model")$table
    expect_true(z$check$table$readings_differ)
    expect_true(all(t$isolates_needed[2:3] >= .6 * 2000 - 1e-6))
})

test_that("the planning step uses the one symmetric root of a covariance", {
    # Eigenvectors have no fixed sign, so a root built from them alone would place the
    # points of the lattice differently from one linear algebra library to the next.
    s <- matrix(c(1, .6, .3, .6, 1, .5, .3, .5, 1), 3)
    r <- micsurv:::scan_root(s)
    expect_equal(r, t(r))
    expect_equal(r %*% r, s)
    expect_true(all(eigen(r, symmetric = TRUE, only.values = TRUE)$values > 0))
    # A covariance of rank one has a root too: multiplied by itself it gives the covariance.
    v <- tcrossprod(c(1, 2, 2)) / 9
    r1 <- micsurv:::scan_root(v)
    expect_equal(r1, t(r1))
    expect_equal(r1 %*% r1, v)
})

test_that("the sentence states the difference that the scan compares", {
    # one plate: the shares of the scan, written out from the counts
    n_ref <- c(60, 70, 40, 16, 8, 3, 2, 1); n_cmp <- c(30, 60, 60, 36, 8, 3, 2, 1)
    z <- ladder_pair(n_ref, n_cmp, breakpoint = 4)
    l <- mic_information_ladder(z$fit, z$both, z$check, uncertainty = "model")
    s <- mic_cutoff_scan(z$data$bounds, z$group, n_perm = 999L, seed = 1L)
    k <- which(abs(2^(-2:4) - s$cutoff) < 1e-9)
    expect_equal(l$difference$concentration, s$cutoff)
    expect_equal(l$difference$above_reference, sum(n_ref[-seq_len(k)]) / sum(n_ref))
    expect_equal(l$difference$above_comparison, sum(n_cmp[-seq_len(k)]) / sum(n_cmp))
    expect_match(l$sentence, sprintf("%.1f%% against %.1f%% of isolates above %s mg/L", 100 * l$difference$above_comparison,
                                     100 * l$difference$above_reference, format(s$cutoff)), fixed = TRUE)
    expect_no_match(l$sentence, "ratio")
    # two laboratories with different plates: the isolates of the plates that test the concentration
    lab <- function(n, plate) paste0(c("<=", rep("", length(plate) - 1L), ">"), c(plate, max(plate)))[rep(seq_along(n), n)]
    p1 <- c(.25, .5, 1, 4); p2 <- c(.5, 1, 4)
    d <- data.frame(mic = c(lab(c(40, 30, 20, 5, 5), p1), lab(c(20, 30, 38, 6, 6), p1),
                            lab(c(60, 20, 10, 10), p2), lab(c(55, 24, 11, 10), p2)),
                    grp = factor(rep(c("a", "b", "a", "b"), each = 100)), panel = rep(c("P1", "P2"), each = 200),
                    organism = "X", antibiotic = "Y")
    x <- import_mic_table(d, list(P1 = p1, P2 = p2), "mic", "panel", default_unit = "mg/L")
    both <- data.frame(grp = factor(c("a", "b")), panel = "P1")
    r <- mic_distribution_report(x, bounds ~ grp + panel, both, "X", "Y", strata = "panel", aft = FALSE,
                                 organism_col = "organism", antibiotic_col = "antibiotic")
    check <- mic_category_check(r, list("above 4" = 4), n_boot = 0L)
    l <- mic_information_ladder(fit_micsurv(bounds ~ grp, x$data), both["grp"], check, uncertainty = "model")
    s <- mic_cutoff_scan(x$data$bounds, x$data$grp, strata = x$data$panel, n_perm = 999L, seed = 1L)
    top <- s$table[abs(s$table$cutoff - s$cutoff) < 1e-9, ]
    expect_equal(unlist(l$difference), c(concentration = s$cutoff, above_reference = top$above_reference,
                                         above_comparison = top$above_comparison, isolates = top$isolates))
    expect_output(print(l), "of isolates above")
})

test_that("the size holds when a small group is spread over many laboratories", {
    # one laboratory holds most isolates of group b, seven others one or two each, which carry the difference
    n_b <- c(30, 2, 2, 1, 1, 1, 1, 1)
    lab <- c("<=0.25", "0.5", "1", "2", "4", ">4")
    d <- data.frame(mic = lab[c(rep(rep(1:6, c(12, 36, 48, 18, 5, 1)), 8), rep(1:6, c(3, 9, 12, 5, 1, 0)), rep(5, 9))],
                    grp = factor(rep(c("a", "b"), c(960, sum(n_b)))), site = factor(paste0("L", c(rep(1:8, each = 120), rep(1:8, n_b)))),
                    panel = "P", organism = "X", antibiotic = "Y")
    x <- import_mic_table(d, list(P = 2^(-2:2)), "mic", "panel", default_unit = "mg/L")
    both <- data.frame(grp = factor(c("a", "b")), site = factor("L1", levels(d$site)))
    r <- mic_distribution_report(x, bounds ~ grp + site, both, "X", "Y", strata = "site", aft = FALSE,
                                 organism_col = "organism", antibiotic_col = "antibiotic")
    check <- mic_category_check(r, list("above 2" = 2), n_boot = 0L)
    need <- mic_information_ladder(fit_micsurv(bounds ~ grp, x$data), both["grp"], check, uncertainty = "model")$table$isolates_needed[2]
    # studies of that size drawn here, each group spread over the laboratories as observed
    m <- round(need * sum(n_b) / nrow(d))
    ia <- which(d$grp == "a"); ib <- which(d$grp == "b")
    set.seed(5)
    shown <- replicate(400, {
        i <- c(sample(ia, need - m, TRUE), sample(ib, m, TRUE))
        b <- x$data$bounds[i, ]; attr(b, "scale") <- "raw"; attr(b, "unit") <- "mg/L"
        mic_cutoff_scan(b, d$grp[i], strata = d$site[i], n_perm = 999L)$differ
    })
    expect_gt(mean(shown), .72)
    expect_lt(mean(shown), .88)
})

test_that("categories whose difference points the other way need no number that shows it", {
    # MICs above 1 mg/L become more common, MICs above 8 mg/L less common
    count <- list(a = c(170, 60, 10, 10, 10, 40), b = c(110, 120, 15, 15, 10, 30))
    d <- do.call(rbind, lapply(names(count), function(g) data.frame(grp = g, mic = rep(c("1", "2", "4", "8", "16", ">16"), count[[g]]))))
    d$grp <- factor(d$grp); d$panel <- "P"; d$organism <- "X"; d$antibiotic <- "Y"
    x <- import_mic_table(d, list(P = 2^(-2:4)), "mic", "panel", default_unit = "mg/L")
    both <- data.frame(grp = factor(c("a", "b")))
    r <- mic_distribution_report(x, bounds ~ grp, both, "X", "Y", aft = FALSE, organism_col = "organism", antibiotic_col = "antibiotic")
    check <- mic_category_check(r, list("above 8" = 8, "above 1" = 1, "both" = c(1, 8)), n_boot = 0L)
    fit <- fit_micsurv(bounds ~ grp, x$data)
    l <- mic_information_ladder(fit, both, check, uncertainty = "model")
    t <- l$table
    expect_equal(l$difference$concentration, 1)
    expect_gt(l$difference$above_comparison, l$difference$above_reference)
    # resistance fell from 50 to 40 of 300: no size of study makes that a rise
    expect_identical(t$isolates_needed[3], Inf)
    expect_identical(t$needed_high[3], Inf)
    expect_lt(t$power[3], .025)
    expect_match(l$sentence, "no number of isolates from the categories", fixed = TRUE)
    # at the concentration of the difference the categories need a number, alone and beside the other
    expect_true(all(is.finite(t$isolates_needed[c(2, 4, 5)])))
    # the rank comparison of S and R alone points the other way too
    k <- mic_information_ladder(fit, both, check, uncertainty = "model", criterion = "rank")
    expect_lt(check$planning$effect_categories[1] * check$planning$effect_readings[1], 0)
    expect_identical(k$table$isolates_needed[3], Inf)
    expect_true(is.finite(k$table$isolates_needed[4]))
})
