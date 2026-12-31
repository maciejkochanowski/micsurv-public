# What the printed sentences say when laboratories differ in level, plate or make-up,
# and what the test of a second group starts from.
flat <- function(x) gsub("\\s+", " ", paste(capture.output(print(x)), collapse = " "))
stacked <- function(...) {
    b <- do.call(rbind, list(...))
    attr(b, "scale") <- "raw"
    attr(b, "unit") <- "mg/L"
    b
}
two_labs_of_opposite_level <- function() {
    one <- function(lab, g, below, above) data.frame(lab = lab, g = g, reading = rep(c("1", "4"), c(below, above)))
    d <- do.call(rbind, c(
        lapply(1:4, function(i) rbind(one(paste0("L", i), "b", 20, 0), one(paste0("L", i), "a", 144, 36))),
        lapply(5:8, function(i) rbind(one(paste0("L", i), "b", 54, 126), one(paste0("L", i), "a", 0, 20)))))
    d$bounds <- mic_to_interval(d$reading, panel = c(1, 2, 4))
    d
}

test_that("percentages do not contradict the direction that was tested within laboratories", {
    # b lies lower in every laboratory, but most of its isolates come from the laboratories
    # with high MICs, so the plain percentages point the other way
    d <- two_labs_of_opposite_level()
    r <- mic_compare(d, "g", laboratory = "lab", breakpoint = 2, n_perm = 999L, seed = 1L)
    t <- r$scan$table
    expect_true(all(t$statistic < 0))
    expect_true(all(t$difference > 0))
    expect_true(all(t$within_comparison < t$within_reference))
    # both groups weighted alike in each laboratory: 180 against 20 isolates in all of them
    expect_equal(t$within_comparison[1], mean(rep(c(0, .7), each = 4)))
    expect_equal(t$within_reference[1], mean(rep(c(.2, 1), each = 4)))
    s <- flat(r)
    expect_match(s, "35.0% and 60.0% of the isolates, within laboratories, have an MIC above 1 mg/L", fixed = TRUE)
    expect_match(s, "Without regard to the laboratory it would be 63.0% and 28.0%", fixed = TRUE)
    expect_match(s, "At the breakpoint of 2 mg/L alone, 35.0% and 60.0% of the isolates, within laboratories, have a higher MIC", fixed = TRUE)
    expect_no_match(s, "28.0% of a have an MIC above 2 mg/L, more than the 63.0% of b", fixed = TRUE)
    # one laboratory: nothing to weigh, the counts are given as they are
    one <- mic_cutoff_scan(d$bounds[d$lab == "L1", ], d$g[d$lab == "L1"], n_perm = 999L, seed = 1L)
    expect_equal(one$table$within_reference, one$table$above_reference)
    expect_no_match(one$sentence, "within", fixed = TRUE)
})

test_that("a breakpoint is tested wherever a laboratory decides it", {
    z <- rep(c("<=1", "8", "<=1", "8"), c(36, 4, 4, 36))
    b <- stacked(mic_to_interval(z, panel = c(1, 2, 4, 8)), mic_to_interval(rep(c("0.5", ">1"), 20), panel = c(.5, 1)),
                 mic_to_interval(rep(c("<=4", "8"), 20), panel = c(4, 8)))
    lab <- rep(c("Z", "X", "Y"), c(80, 40, 40))
    g <- c(rep(c("a", "b"), each = 40), rep(c("a", "b"), each = 20), rep(c("a", "b"), each = 20))
    s <- mic_cutoff_scan(b, g, breakpoint = 2, strata = lab, n_perm = 999L, seed = 1L)
    expect_equal(c(s$breakpoints$above_reference, s$breakpoints$above_comparison), c(.1, .9))
    expect_lt(s$breakpoints$p_value, .01)
    expect_true(s$breakpoints$differ)
    expect_equal(s$breakpoints$status, "compared")
    expect_match(flat(s), "At the breakpoint of 2 mg/L alone, 90.0% and 10.0% of the isolates have a higher MIC (80 of the 160 isolates, in 1 of the 3 strata): a difference is shown (p = 0.0010).", fixed = TRUE)
})

test_that("a breakpoint that cannot be compared is said to be so, with the reason", {
    # each laboratory wholly on one side
    b <- mic_to_interval(rep(c("1", "4", "1", "4"), c(5, 15, 15, 5)), panel = c(1, 2, 4))
    extra <- mic_to_interval(rep(c("0.5", "1"), 20), panel = c(.5, 1))
    g <- c(rep(c("a", "b"), c(5, 15)), rep(c("a", "b"), c(15, 5)), rep(c("a", "b"), 20))
    b <- stacked(mic_to_interval(rep("1", 20), panel = c(.5, 1, 2, 4)), mic_to_interval(rep("4", 20), panel = c(.5, 1, 2, 4)),
                 mic_to_interval(rep(c("0.5", "1", "1", "0.5"), 10), panel = c(.5, 1, 2, 4)))
    g <- c(rep(c("a", "b"), c(5, 15)), rep(c("a", "b"), c(15, 5)), rep(c("a", "b"), 20))
    lab <- rep(c("low", "high", "both"), c(20, 20, 40))
    s <- mic_cutoff_scan(b, g, breakpoint = 2, strata = lab, n_perm = 999L, seed = 1L)
    expect_equal(s$breakpoints$status, "separate")
    expect_true(is.na(s$breakpoints$differ))
    expect_match(flat(s), "no stratum holds both groups with isolates on both sides", fixed = TRUE)
    expect_no_match(flat(s), "all isolates on one side", fixed = TRUE)
    # only one group read on plates that reach the breakpoint
    b <- stacked(mic_to_interval(rep(c("0.5", "1", ">1"), c(14, 14, 12)), panel = c(.5, 1)),
                 mic_to_interval(rep(c("1", "4", "8"), c(10, 5, 5)), panel = c(.5, 1, 2, 4, 8)))
    s <- mic_cutoff_scan(b, c(rep(c("a", "b"), 20), rep("a", 20)), breakpoint = 4, strata = rep(c("M", "R"), c(40, 20)),
                         n_perm = 999L, seed = 1L)
    expect_equal(s$breakpoints$status, "one group")
    expect_match(flat(s), "only for a do the plates tell which MICs are above the breakpoint of 4 mg/L", ignore.case = TRUE)
    # truly on one side
    s <- mic_cutoff_scan(mic_to_interval(rep(c("0.5", "1", "2"), 10), panel = 2^(-1:4)), rep(c("a", "b"), 15),
                         breakpoint = 8, n_perm = 999L, seed = 1L)
    expect_equal(s$breakpoints$status, "one side")
    expect_false(s$breakpoints$differ)
})

test_that("a comparison without a control strain says what that leaves open", {
    d <- two_labs_of_opposite_level()
    r <- mic_compare(d, "g", laboratory = "lab", n_perm = 999L, seed = 1L)
    expect_match(flat(r), "No results of a control strain were given", fixed = TRUE)
    expect_no_match(flat(r), "strata|clusters")
})

test_that("a ratio is judged alike however the bounds are handed over, with laboratories too", {
    n <- list(c(4, 8, 4, 2, 2), c(2, 4, 8, 4, 2), c(60, 10, 10, 15, 5), c(20, 20, 30, 15, 15), c(5, 15, 30, 25, 25), c(2, 8, 10, 20, 60))
    f <- expand.grid(r = c("<=1", "2", "4", "8", ">8"), g = c("a", "b"), lab = 1:3, stringsAsFactors = FALSE)
    d <- f[rep(seq_len(nrow(f)), unlist(n)), ]
    d$bounds <- mic_to_interval(d$r, panel = 2^(0:3))
    d$g <- factor(d$g)
    d$labf <- factor(d$lab)
    pair <- data.frame(g = factor(c("a", "b")), labf = factor("1", levels = c("1", "2", "3")), lab = 1L)
    ci <- function(ref = "a", cmp = "b") mic_quantile_bound_ci(d$bounds, .5, group = d$g, reference = ref, comparison = cmp,
                                                              n_boot = 20L, seed = 1L)
    m <- fit_micsurv(bounds ~ g + labf, d, n_boot = 0L)
    r <- mic_identification_report(m, pair, uncertainty = "model")
    expect_equal(r$table$branch, 3L)
    given <- mic_identification_report(m, pair, uncertainty = "model", bounds = ci())
    expect_equal(given$sentence, r$sentence)
    expect_equal(given$table$share_on_plate, r$table$share_on_plate)
    # laboratories coded by number, with factor() in the formula: the same model, the same answer
    coded <- mic_identification_report(fit_micsurv(bounds ~ g + factor(lab), d, n_boot = 0L), pair, uncertainty = "model")
    expect_equal(coded$table$branch, 3L)
    expect_equal(coded$table$share_on_plate, r$table$share_on_plate)
    # the groups named the other way round in the bounds
    m0 <- fit_micsurv(bounds ~ g, d, n_boot = 0L)
    expect_error(mic_identification_report(m0, pair, uncertainty = "model", bounds = ci("b", "a")), "other way round")
})

test_that("the readings of two single ages do not decide about a trend over age", {
    set.seed(11)
    plate <- 2^(-1:5)
    d <- data.frame(age = sample(1:120, 400, TRUE))
    v <- as.character(cut(exp(log(4) + .7 * stats::rlogis(400)), c(0, plate, Inf), labels = c("<=0.5", plate[-1], ">32")))
    d$bounds <- mic_to_interval(v, panel = plate)
    r <- mic_identification_report(fit_micsurv(bounds ~ age, d, n_boot = 0L), data.frame(age = c(30, 90)), uncertainty = "model")
    expect_lt(r$table$branch, 3L)
    expect_match(r$sentence, "follows from the trend over age fitted to all isolates", fixed = TRUE)
    expect_no_match(r$sentence, "plates do not reach|place this ratio")
})

test_that("0.12 and 0.125 are one concentration for the limit of a ratio", {
    group <- function(plate, n, low) {
        lab <- c(paste0("<=", plate[1]), plate[2], paste0(">", plate[2]))
        mic_to_interval(rep(lab, n), panel = plate)
    }
    one <- function(a, b) {
        q <- data.frame(g = factor(rep(c("a", "b"), each = 100)))
        q$b <- stacked(group(a, c(30, 60, 10)), group(b, c(0, 40, 60)))
        mic_identification_report(fit_micsurv(b ~ g, q, n_boot = 0L), data.frame(g = factor(c("a", "b"))), uncertainty = "model")$sentence
    }
    full <- c(.0625, .125)
    short <- c(.06, .12)
    expect_match(one(full, full), "was higher than that in a", fixed = TRUE)
    expect_equal(one(full, short), one(full, full))
    expect_equal(one(short, full), one(full, full))
})

test_that("categories without a shown difference are not said to run the other way", {
    f <- getFromNamespace("identification_shown", "micsurv")
    expect_match(f("R", -.0007, FALSE), "In the categories of R no difference is shown.", fixed = TRUE)
    expect_match(f("R", 1.4, FALSE), "In the categories of R no difference is shown.", fixed = TRUE)
    expect_match(f("R", -.5, TRUE), "runs the other way", fixed = TRUE)
    expect_match(f("R", 1.4, TRUE), "larger difference than the MICs", fixed = TRUE)
    expect_match(f("R", .31, TRUE), "show 31% of the difference", fixed = TRUE)
})

test_that("the distribution report and the review warn as the other prints do", {
    p <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    p <- p[p$year != 2019, ]
    p$plate <- "P"
    x <- import_mic_table(p, list(P = 2^(0:5)), "reading", "plate", default_unit = "mg/L", count = "n")
    x$data$year <- factor(x$data$year)
    d <- mic_distribution_report(x, bounds ~ year, data.frame(year = factor(c("2017", "2018"))),
                                 "Enterococcus faecalis", "tetracycline", single_pair = TRUE)
    note <- "The plates do not reach the MIC50 of both groups"
    expect_match(flat(d), note, fixed = TRUE)
    expect_match(flat(summary(d)), note, fixed = TRUE)
})

test_that("resampling clusters leaves out those without isolates", {
    b <- mic_to_interval(rep(c("1", "2", "4"), 8), panel = c(1, 2, 4, 8))
    lab <- rep(letters[1:8], each = 3)
    n <- rep(c(2, 3, 1), 8)
    n[lab == "h"] <- 0
    a <- mic_quantile_bound_ci(b, .5, count = n, cluster = lab, n_boot = 50L, seed = 1L)
    i <- rep(seq_along(n), n)
    long <- mic_quantile_bound_ci(b[i, ], .5, cluster = lab[i], n_boot = 50L, seed = 1L)
    expect_equal(a$n_units, 7L)
    expect_equal(a$table, long$table)
})

test_that("the one-group fit of the second-group test is the survival fit", {
    single <- function(d, w, dist) as.numeric(stats::logLik(survival::survreg(survival::Surv(
        ifelse(d$b$left <= 0, NA, d$b$left), ifelse(is.infinite(d$b$right), NA, d$b$right), type = "interval2") ~ 1,
        weights = w, dist = dist)))
    # erythromycin in dogs, 2019 and 2020: two groups far apart
    d <- data.frame(one = rep(1, 4))
    d$b <- mic_to_interval(c("<=0.25", "0.5", "4", ">4"), panel = c(.25, .5, 4))
    n <- c(793, 259, 4, 653)
    t <- mic_tail_mixture_test(mic_tail_mixture(b ~ 1, d, component = "shift", count = n))
    expect_equal(t$loglik_one_component, single(d, n, "loglogistic"), tolerance = 1e-6)
    expect_equal(t$statistic, 670.2, tolerance = 1e-3)
    # one group, weibull, an order of the rows at which the fit used to stop at its start
    e <- data.frame(arm = c("a", "b", "a", "b", "b"))
    e$b <- mic_to_interval(c("1", "2", "2", "4", "1"), panel = 2^(-3:3))
    n <- c(87, 139, 63, 7, 4)
    t <- mic_tail_mixture_test(mic_tail_mixture(b ~ arm, e, dist = "weibull", component = "shift", count = n))
    expect_lt(t$statistic, 3)
    expect_gt(t$p_value, .2)
})

test_that("the second group is the higher one, however the model is written", {
    p <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    p$b <- mic_to_interval(p$reading, panel = 2^(0:5))
    p$year <- factor(p$year)
    a <- mic_tail_mixture(b ~ year, p, "lognormal", "shift", count = p$n)
    b <- mic_tail_mixture(b ~ year - 1, p, "lognormal", "shift", count = p$n)
    expect_gt(a$shift, 0)
    expect_gt(b$shift, 0)
    expect_equal(a$share, b$share, tolerance = 1e-2)
    # nothing above the plate for the default component: the message names the other one
    d <- mic_tail_mixture(b ~ year, p, count = p$n)
    expect_equal(d$status, "boundary_share")
    expect_match(d$reason, 'component = "shift"', fixed = TRUE)
    expect_equal(mic_tail_mixture_test(d)$p_value, 1)
})

test_that("a small group is found by the weibull and with a scale per stratum", {
    grid <- 2^(-3:3)
    lab <- c("<=0.125", grid[-1], ">8")
    d <- data.frame(one = rep(1, 8))
    d$b <- mic_to_interval(lab, panel = grid)
    f <- mic_tail_mixture(b ~ 1, d, "weibull", "shift", count = c(1, 1, 11, 16, 103, 161, 7, 0))
    expect_gt(f$loglik, -332.8)
    s <- data.frame(arm = rep(c("a", "b"), each = 8))
    s$b <- stacked(d$b, d$b)
    f <- mic_tail_mixture(b ~ arm, s, "weibull", "shift", strata = "arm",
                          count = c(1, 1, 0, 5, 11, 18, 22, 17, 1, 1, 3, 0, 1, 2, 23, 44))
    expect_gt(f$loglik, -206.7)
})

test_that("thin support of a shifted group counts its own isolates", {
    grid <- 2^(-3:6)
    set.seed(3)
    v <- exp(log(.5) + .3 * stats::rlogis(200) + log(12) * rep(0:1, c(140, 60)))
    d <- data.frame(one = rep(1, 200))
    d$b <- mic_to_interval(as.character(cut(v, c(0, grid, Inf), labels = c("<=0.125", grid[-1], ">64"))), panel = grid)
    expect_equal(mic_tail_mixture(b ~ 1, d, component = "shift")$status, "ok")
})
