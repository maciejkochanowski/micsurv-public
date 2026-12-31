# What a microbiologist reads in the printed results of the two-group comparisons.
said <- function(x, ...) gsub("[[:space:]]+", " ", paste(utils::capture.output(print(x, ...)), collapse = " "))
wide_limits <- "together and are therefore wide.*mic_cutoff_scan\\(\\) is the test of whether the groups differ"
pig_import <- function(years = 2017:2019) {
    d <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv", package = "micsurv"),
                         colClasses = c(reading = "character"))
    d <- d[d$year %in% years, ]
    d$p <- "NARMS"
    x <- import_mic_table(d, list(NARMS = 2^(0:5)), "reading", "p", default_unit = "mg/L", count = "n")
    x$data$year <- factor(x$data$year)
    x
}
pig_pair <- data.frame(year = factor(c("2017", "2018")))
pig_names <- list("Enterococcus faecalis", "tetracycline")
pig_report <- function(...) mic_distribution_report(pig_import(2017:2018), bounds ~ year, pig_pair, "Enterococcus faecalis",
    "tetracycline", organism_col = "organism", antibiotic_col = "antibiotic", ...)
pig_series <- function(...) mic_trajectory(pig_import(), "year", 2017:2019, "Enterococcus faecalis", "tetracycline",
    organism_col = "organism", antibiotic_col = "antibiotic", ...)
dog_import <- function() {
    d <- utils::read.csv(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv", package = "micsurv"),
                         colClasses = c(reading = "character"))
    plates <- unique(d$plate)
    d$p <- paste0("P", match(d$plate, plates))
    x <- import_mic_table(d, stats::setNames(lapply(strsplit(plates, " "), as.numeric), paste0("P", seq_along(plates))),
                          "reading", "p", default_unit = "mg/L", count = "n", laboratory = "laboratory")
    x$data$year <- factor(x$data$year)
    x$data$laboratory <- factor(x$data$laboratory)
    x
}
dog_pair <- function(x) data.frame(year = factor(c("2019", "2020")), laboratory = levels(x$data$laboratory)[1L])
dog_report <- function(x = dog_import(), ...) mic_distribution_report(x, bounds ~ year + laboratory, dog_pair(x),
    "Staphylococcus pseudintermedius", "erythromycin", organism_col = "organism", antibiotic_col = "antibiotic", ...)
dog_review <- function(x = dog_import()) mic_review(x, bounds ~ year + laboratory, dog_pair(x),
    "Staphylococcus pseudintermedius", "erythromycin", organism_col = "organism", antibiotic_col = "antibiotic",
    B = 0L, omit = character())
# Two groups counted per category of the plate 1, 2, 4, 8 mg/L.
pair_counts <- function(a, b, plate = c(1, 2, 4, 8)) {
    d <- data.frame(arm = rep(c("a", "b"), each = length(plate) + 1L), panel = "P",
                    mic = rep(c(paste0("<=", plate[1L]), plate[-1L], paste0(">", plate[length(plate)])), 2L), n = c(a, b))
    x <- import_mic_table(d[d$n > 0, ], list(P = plate), "mic", "panel", default_unit = "mg/L", count = "n")
    mic_distribution_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "Example", "Drug", single_pair = TRUE, aft = FALSE)
}

test_that("a shared grid says which tested concentrations it leaves out", {
    v <- dog_review()
    one <- mic_geometry(v)
    expect_identical(unique(one$thresholds$threshold), 4)
    text <- said(one)
    expect_match(text, "Only 1 of the 5 tested concentrations", fixed = TRUE)
    expect_match(text, "0.25, 0.5, 1 and 2 mg/L", fixed = TRUE)
    expect_match(text, "grid = \"both\"", fixed = TRUE)
    all <- mic_geometry(v, "both")
    expect_no_match(said(all), "tested concentrations", fixed = TRUE)
    expect_true(.25 %in% all$thresholds$threshold)
    expect_match(said(all), "between 52.4% and 57.5%", fixed = TRUE)
    # a plate that is the same for all isolates leaves nothing out
    expect_no_match(said(pig_series()), "tested concentrations", fixed = TRUE)
})

test_that("a long trajectory always prints the rows that show a change and counts the others", {
    x <- pig_series(pairs = "all")
    expect_equal(nrow(x$thresholds), 18L)
    expect_equal(which(x$thresholds$direction != "unresolved"), 18L)
    lines <- utils::capture.output(print(x))
    expect_equal(sum(grepl("^ *2018 +2019 .* 32 .*lower", lines)), 1L)
    text <- said(x)
    expect_match(text, "above 32 mg/L is lower in 2019 than in 2018 (64.2% against 81.6%", fixed = TRUE)
    expect_match(text, "2 of the 18 rows are not printed; none of them shows a change", fixed = TRUE)
    # the answer stands before the tables
    expect_lt(grep("lower in 2019", lines)[1L], grep("change_pp", lines)[1L])
    # the display changes no stored number
    expect_equal(100 * x$thresholds$delta_lower[18L], -17.4, tolerance = .01)
})

test_that("prints with limits for all concentrations say why they are wide and name the test", {
    v <- mic_review(pig_import(2017:2018), bounds ~ year, pig_pair, "Enterococcus faecalis", "tetracycline",
                    organism_col = "organism", antibiotic_col = "antibiotic", B = 0L)
    r <- v$report
    series <- pig_series(pairs = "all")
    for (x in list(series, summary(series, threshold = 8), mic_geometry(v), r, summary(r), r$distribution, v, summary(v)))
        expect_match(said(x), wide_limits)
    expect_match(said(series), "all 6 concentrations and all 3 pairs of groups together", fixed = TRUE)
    expect_match(said(r$distribution), "all 6 concentrations", fixed = TRUE)
    # the difference that the limits do not show stands in words, in percent
    for (x in list(r, r$distribution, v)) {
        expect_match(said(x), "81.6% of the isolates in 2018 and 70.6% in 2017", fixed = TRUE)
        expect_no_match(said(x), "0.8156", fixed = TRUE)
    }
    words <- "AFT|MDC|estimand|Bonferroni|Outside support|Effective sample|unit weights|not_excluded|SMD|Coarsening|percent_of_W1|W1"
    for (x in list(series, mic_geometry(v), r, summary(r), r$distribution, v, summary(v)))
        expect_no_match(said(x), words)
})

test_that("a review does not print a fitted ratio of MIC50 without the plate note", {
    v <- mic_review(pig_import(2017:2018), bounds ~ year, pig_pair, "Enterococcus faecalis", "tetracycline",
                    organism_col = "organism", antibiotic_col = "antibiotic", B = 0L)
    note <- "The plates do not reach the MIC50 of both groups"
    expect_match(said(v), note, fixed = TRUE)
    expect_match(said(summary(v)), "119.7", fixed = TRUE)
    expect_match(said(summary(v)), note, fixed = TRUE)
    expect_match(said(summary(dog_review())), "With each laboratory taken separately, both MIC50 lie on the plate in 8 of 38 (16.7% of the isolates)", fixed = TRUE)
})

test_that("a report says which isolates its model used", {
    x <- pig_import()
    pair <- data.frame(year = factor(c("2017", "2018"), levels = levels(x$data$year)))
    r <- mic_distribution_report(x, bounds ~ year, pair, "Enterococcus faecalis", "tetracycline",
                                 organism_col = "organism", antibiotic_col = "antibiotic")
    expect_match(said(r), "947 isolates, 321 of them outside the two groups", fixed = TRUE)
    expect_no_match(said(pig_report()), "outside the two groups", fixed = TRUE)
})

test_that("a well report says where p shows a difference and what the limits answer", {
    x <- pig_import(2017:2018)
    w <- mic_well_report(mic_contrast_report(x, bounds ~ year, pig_pair, "Enterococcus faecalis", "tetracycline",
        organism_col = "organism", antibiotic_col = "antibiotic", uncertainty = "model"))
    expect_lt(w$wells$p_holm[6L], .05)
    expect_lt(w$wells$low_pp[6L], 0)
    lines <- utils::capture.output(print(w))
    text <- said(w)
    expect_match(paste(lines[1:4], collapse = " "), "above 32 mg/L")
    expect_match(text, "81.6% in 2018 against 70.6% in 2017", fixed = TRUE)
    expect_match(text, "p says whether the percentages differ", fixed = TRUE)
    expect_match(text, "The limits say how large the change can be", fixed = TRUE)
    expect_match(text, "Every isolate counts as independent", fixed = TRUE)
})

test_that("a category check says in words what the categories show", {
    # the MICs differ above 32 mg/L, the categories at 8 mg/L do not show it
    a <- mic_category_check(pig_report(aft = FALSE), 8, n_boot = 0L, seed = 1L, n_perm = 1999L)
    text <- said(a)
    expect_match(text, "The MICs differ", fixed = TRUE)
    expect_match(text, "81.6% of the isolates in 2018 against 70.6% in 2017 above 32 mg/L", fixed = TRUE)
    expect_match(text, "do not show the difference", fixed = TRUE)
    expect_match(text, "36.9%", fixed = TRUE)
    # a share below 0% is not a share
    b <- mic_category_check(dog_report(aft = FALSE), 4, n_boot = 0L, seed = 1L, n_perm = 1999L)
    expect_lt(b$table$share_shown, 0)
    expect_match(said(b), "do not show the difference", fixed = TRUE)
    expect_no_match(said(b), "-35|-0\\.35|index")
    # no difference in the MICs: nothing to keep, whatever the share
    none <- mic_category_check(pair_counts(c(20, 20, 20, 20, 20), c(21, 20, 18, 21, 20)), 2, n_boot = 0L, seed = 1L, n_perm = 1999L)
    expect_match(said(none), "The MICs show no difference.*nothing for the categories")
    expect_no_match(said(none), "of the difference between")
    # the categories show it
    same <- mic_category_check(pair_counts(c(50, 30, 10, 5, 5), c(20, 20, 20, 20, 20)), 2, n_boot = 0L, seed = 1L, n_perm = 1999L)
    expect_match(said(same), "also differ.*show the difference")
    # more isolates above 1 mg/L, fewer above 4 mg/L
    other <- mic_category_check(pair_counts(c(100, 40, 20, 40, 100), c(10, 120, 120, 30, 20)), 4, n_boot = 0L, seed = 1L, n_perm = 1999L)
    expect_match(said(other), "in the other direction", fixed = TRUE)
    expect_no_match(said(other), "of the difference between")
})

test_that("the ladder keeps the limits beside the number and qualifies the fitted ratio", {
    r <- pig_report(aft = FALSE)
    check <- mic_category_check(r, 8, n_boot = 0L, seed = 1L)
    x <- pig_import(2017:2018)$data
    fit <- fit_micsurv(bounds ~ year, x[rep(seq_len(nrow(x)), x$n), ], n_boot = 0L)
    l <- mic_information_ladder(fit, pig_pair, check, uncertainty = "model")
    text <- said(l)
    n <- format(l$table$isolates_needed[2L], big.mark = ",")
    span <- sprintf("%s (%s to %s)", n, format(l$table$needed_low[2L], big.mark = ","), format(l$table$needed_high[2L], big.mark = ","))
    expect_match(text, span, fixed = TRUE)
    expect_match(l$sentence, span, fixed = TRUE)
    expect_match(text, "calculated by the model.*The plates do not reach the MIC50 of both groups")
    expect_no_match(text, "exact MIC 100%", fixed = TRUE)
    expect_no_match(text, "readings", fixed = TRUE)
    expect_match(text, "breakpoint 8 mg/L", fixed = TRUE)
    rank <- mic_information_ladder(fit, pig_pair, check, uncertainty = "model", criterion = "rank")
    expect_match(said(rank), "exact MIC 100%", fixed = TRUE)
})

test_that("the ordering index warns that one number can miss a change", {
    o <- mic_order_index(pig_report(aft = FALSE))
    text <- said(o)
    expect_match(text, "24.6%", fixed = TRUE)
    expect_match(text, "can miss a change in one part of the plate", fixed = TRUE)
    expect_match(text, "mic_cutoff_scan()", fixed = TRUE)
    expect_no_match(text, "latent|CI_L|CI_U")
    expect_true(all(c("latent_lower", "latent_upper", "CI_L", "CI_U") %in% names(o$table)))
})

test_that("a plan for the spread says what it does not plan", {
    g <- list(old = 2^(0:4), new = 2^(-3:3))
    same <- said(mic_panel_power(g, c(0, 1), c(.8, .8), n = 75))
    expect_match(same, "the spread of the MICs", fixed = TRUE)
    expect_match(same, "mic_information_ladder()", fixed = TRUE)
    expect_no_match(same, "false alarm|Inf")
    plan <- said(mic_panel_power(g, c(0, .5), c(.8, 1.2), n = 75))
    expect_match(plan, "60.1%", fixed = TRUE)
    expect_match(plan, "mic_information_ladder()", fixed = TRUE)
    info <- mic_panel_information(g, c(0, .5), c(.8, 1.2))
    expect_s3_class(info, "data.frame")
    expect_identical(names(info)[1:7], c("group", "wells", "location_log2", "scale_log2", "first_fraction",
                                         "overflow_fraction", "information"))
    expect_identical(info$plate, c("old", "new"))
    text <- said(info)
    expect_match(text, "50.0% of the isolates", fixed = TRUE)
    expect_match(text, "<=1 mg/L", fixed = TRUE)
    expect_match(text, "old", fixed = TRUE)
    expect_match(text, "spread of the MICs", fixed = TRUE)
    expect_match(said(mic_panel_information(unname(g), c(0, .5), c(.8, 1.2))), "reference", fixed = TRUE)
    # a part of the table still prints
    expect_match(said(info[1, c("group", "information")]), "reference", fixed = TRUE)
})

test_that("two groups of isolates are described by their percentage, distance and MIC50", {
    d <- data.frame(n = c(30, 70, 60, 20, 5, 10, 30, 25, 5))
    d$b <- mic_to_interval(c("<=0.25", "0.5", "1", "2", "4", "8", "16", "32", ">32"), panel = 2^(-2:5))
    f <- mic_tail_mixture(b ~ 1, d, component = "shift", count = d$n)
    expect_identical(f$status, "ok")
    text <- said(f)
    expect_match(text, sprintf("%.1f%% of the isolates", 100 * f$share), fixed = TRUE)
    expect_match(text, sprintf("%s times higher", signif(exp(f$shift), 3)), fixed = TRUE)
    expect_match(text, sprintf("%.1f twofold dilutions", f$shift / log(2)), fixed = TRUE)
    expect_match(text, sprintf("MIC50.*%s mg/L.*%s mg/L", signif(exp(f$coefficients[[1L]]), 3),
                               signif(exp(f$coefficients[[1L]] + f$shift), 3)))
    expect_no_match(text, "AFT|log scale|shift [0-9]")
    test <- mic_tail_mixture_test(f)
    expect_s3_class(test, "data.frame")
    expect_match(said(test), "Two groups of isolates describe the MICs better than one", fixed = TRUE)
    # one group: no second one is claimed
    e <- data.frame(n = c(20, 60, 90, 60, 20))
    e$b <- mic_to_interval(c("<=0.25", "0.5", "1", "2", "4"), panel = 2^(-2:5))
    g <- suppressWarnings(mic_tail_mixture(b ~ 1, e, component = "shift", count = e$n))
    one <- mic_tail_mixture_test(g)
    expect_gt(one$p_value, .05)
    expect_match(said(one), "do not show a second group", fixed = TRUE)
    expect_equal(nrow(rbind(test, one)), 2L)
    expect_match(said(rbind(test, one)), "p_value", fixed = TRUE)
})

test_that("an MIC50 outside the tested range is not printed as a number", {
    d <- data.frame(n = c(62, 0, 0, 3, 0, 28, 216))
    d$b <- mic_to_interval(c("<=1", "2", "4", "8", "16", "32", ">32"), panel = 2^(0:5))
    f <- mic_tail_mixture(b ~ 1, d[d$n > 0, ], component = "shift", count = d$n[d$n > 0])
    text <- said(f)
    expect_match(text, "above 32 mg/L, the highest concentration tested", fixed = TRUE)
    expect_match(text, "rests on the shape assumed for the model", fixed = TRUE)
})

test_that("a category check gives no percentage or breakpoint where the MICs run the other way", {
    other <- mic_category_check(pair_counts(c(100, 40, 20, 40, 100), c(10, 120, 120, 30, 20)), 4, n_boot = 0L, seed = 1L, n_perm = 1999L)
    expect_no_match(said(other), "single breakpoints|They keep")
    # fewer isolates above 2 to 32 mg/L, more above 64 mg/L: the share is above 100%
    d <- utils::read.csv(system.file("extdata", "europe_poultry", "frequencies.csv", package = "micsurv"))
    d <- d[d$year %in% c(2014, 2016), ]
    d$plate <- "EU"
    x <- import_mic_table(d, list(EU = 2^(1:6)), "reading", "plate", default_unit = "mg/L", count = "n")
    x$data$year <- factor(x$data$year)
    r <- mic_distribution_report(x, bounds ~ year, data.frame(year = factor(c("2014", "2016"))), "Escherichia coli",
                                 "tetracycline", single_pair = TRUE, aft = FALSE)
    a <- mic_category_check(r, 8, n_boot = 0L, seed = 1L, n_perm = 1999L)
    expect_gt(a$table$share_shown, 1)
    expect_match(said(a), "also differ and show the difference", fixed = TRUE)
    expect_no_match(said(a), "They keep|155|1\\.55")
})

test_that("isolates that cannot belong to the second group get no MIC50 there", {
    d <- data.frame(arm = rep(c("a", "b"), each = 6), n = c(1, 3, 40, 60, 30, 4, 60, 10, 30, 50, 25, 3))
    d$b <- mic_to_interval(rep(c("<=0.25", "0.5", "8", "16", "32", ">32"), 2), panel = 2^(-2:5))
    d$may <- d$arm == "b"
    f <- mic_tail_mixture(b ~ arm, d, component = "shift", count = d$n, eligible = "may")
    text <- said(f)
    expect_match(text, sprintf("%.1f%% of the 178 isolates that can belong to a second group", 100 * f$share), fixed = TRUE)
    expect_match(text, "first level [0-9.]+ - armb")
})

test_that("a panel plan names the plates and the planned MICs in mg/L", {
    plan <- said(mic_panel_power(list(old = 2^(0:4), new = 2^(-3:3)), c(0, 1), c(.8, .8), n = 75))
    expect_match(plan, "old, 5 concentrations from 1 to 16 mg/L: planned MIC50 1 mg/L", fixed = TRUE)
    expect_match(plan, "new, 7 concentrations from 0.125 to 8 mg/L: planned MIC50 2 mg/L", fixed = TRUE)
    expect_match(plan, "no number of isolates to give", fixed = TRUE)
})

test_that("a breakpoint that some plates do not test is refused with the concentrations that can be used", {
    d <- data.frame(arm = rep(c("a", "b"), 2), lab = rep(c("north", "south"), each = 2), panel = rep(c("P", "Q"), each = 2),
                    mic = c("2", "4", "2", "8"), n = c(30, 30, 30, 30))
    x <- import_mic_table(d, list(P = c(1, 2, 4), Q = c(2, 4, 8)), "mic", "panel", default_unit = "mg/L", count = "n")
    r <- mic_distribution_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "E", "D", single_pair = TRUE, aft = FALSE)
    expect_error(mic_category_check(r, 1, n_boot = 0L), "all plates share \\(2 and 4 mg/L\\).*scheme: 1.*strata")
})

test_that("limits from drawn units name the column that the user gave", {
    set.seed(4)
    d <- expand.grid(arm = c("a", "b"), laboratory = letters[1:12], mic = c("1", "2", "4"), stringsAsFactors = FALSE)
    d$n <- rpois(nrow(d), 8) + 1L
    d$panel <- "P"
    x <- import_mic_table(d, list(P = c(1, 2, 4)), "mic", "panel", default_unit = "mg/L", count = "n")
    k <- mic_distribution_contrast(x$data, "arm", "a", "b", c(1, 2), cluster = "laboratory", count = "n", inference = "cluster_bootstrap", seed = 1L)
    expect_match(said(k), "drawing the values of laboratory again, each with all its isolates", fixed = TRUE)
    expect_no_match(said(k), "whole clusters")
})

test_that("a part of a difference that rounds to zero is printed without a minus sign", {
    d <- utils::read.csv(system.file("extdata", "narms_ecoli_streptomycin.csv", package = "micsurv"), colClasses = c(MIC_mg_L = "character"))
    x <- import_mic_table(d, list(CMV1AGNF = c(32, 64), CMV3AGNF = 2^(1:6)), "MIC_mg_L", "plate", operator = "operator",
                          default_unit = "mg/L", count = "n", source = "FDA")
    x$data$year <- factor(x$data$year)
    r <- mic_distribution_report(x, bounds ~ year, data.frame(year = factor(c("2010", "2014"))), "Escherichia coli",
                                 "streptomycin", single_pair = TRUE, aft = FALSE)
    text <- said(mic_category_check(r, 32, n_boot = 0L, seed = 1L, n_perm = 999L))
    expect_match(text, "8.5% of the isolates in 2014 against 13.5% in 2010 above 32 mg/L", fixed = TRUE)
    expect_no_match(text, "-0.0%", fixed = TRUE)
})

# Isolates above 2 mg/L on the plate 1, 2, 4 mg/L, counted by group and laboratory
lab_counts <- function(low, high, lab = rep(c("x", "y"), 2), arm = rep(c("a", "b"), each = 2), strata = "lab", ...) {
    d <- data.frame(arm = rep(arm, 2), lab = rep(lab, 2), panel = "P", mic = rep(c("2", "4"), each = length(low)), n = c(low, high))
    x <- import_mic_table(d[d$n > 0, ], list(P = c(1, 2, 4)), "mic", "panel", default_unit = "mg/L", count = "n")
    if (is.null(strata)) mic_distribution_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "Example", "Drug", single_pair = TRUE, aft = FALSE, ...)
    else mic_distribution_report(x, bounds ~ arm + lab, data.frame(arm = c("a", "b"), lab = lab[1L]), "Example", "Drug", single_pair = TRUE, aft = FALSE, ...)
}

test_that("a comparison on the shared concentrations names those that it leaves out", {
    x <- dog_import()
    r <- mic_distribution_report(x, bounds ~ year, data.frame(year = factor(c("2019", "2020"))), "Staphylococcus pseudintermedius",
        "erythromycin", organism_col = "organism", antibiotic_col = "antibiotic", aft = FALSE)
    k <- mic_category_check(r, 4, n_boot = 0L, n_perm = 999L, seed = 1L)
    expect_equal(k$tested, c(.25, .5, 1, 2, 4))
    text <- said(k)
    expect_match(text, "At the concentrations that can be compared the MICs show no difference", fixed = TRUE)
    expect_match(text, "Only 1 of the 5 tested concentrations (4 mg/L) is on every plate", fixed = TRUE)
    expect_match(text, "Left out: 0.25, 0.5, 1 and 2 mg/L", fixed = TRUE)
    o <- mic_order_index(r)
    expect_equal(o$tested, c(.25, .5, 1, 2, 4))
    expect_match(said(o), "Left out: 0.25, 0.5, 1 and 2 mg/L", fixed = TRUE)
    # within the laboratories every concentration is compared
    within <- dog_report(x, strata = "laboratory", aft = FALSE)
    text <- said(mic_category_check(within, 4, n_boot = 0L, n_perm = 999L, seed = 1L))
    expect_no_match(text, "Left out")
    expect_match(text, "The MICs differ", fixed = TRUE)
    expect_no_match(said(mic_order_index(within)), "Left out")
})

test_that("a well report names the concentrations that one plate only tests", {
    d <- data.frame(arm = rep(c("a", "b"), each = 2), panel = rep(c("P", "Q"), each = 2), mic = c("2", "4", "4", "8"), n = c(30, 20, 20, 30))
    x <- import_mic_table(d, list(P = c(1, 2, 4), Q = c(2, 4, 8)), "mic", "panel", default_unit = "mg/L", count = "n")
    w <- mic_well_report(mic_contrast_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "Example", "Drug", single_pair = TRUE, uncertainty = "model"))
    expect_equal(w$tested, c(1, 2, 4, 8))
    expect_equal(w$wells$mg_L, c(2, 4))
    expect_match(said(w), "Not compared, because only one of the two plates tests them: 1 and 8 mg/L", fixed = TRUE)
})

test_that("a review claims a separation from plates and laboratories only where they are recorded", {
    x <- pig_import(2017:2018)
    v <- mic_review(x, bounds ~ year, pig_pair, "Enterococcus faecalis", "tetracycline", organism_col = "organism",
        antibiotic_col = "antibiotic", B = 0L, omit = character())
    text <- said(v)
    expect_match(text, "The plates are not tied to the groups", fixed = TRUE)
    expect_match(text, "This cannot be said of the laboratory and method, which are not recorded", fixed = TRUE)
    expect_no_match(text, "plates, laboratories and methods are not tied")
    text <- said(dog_review())
    expect_match(text, "The plates and laboratories are not tied to the groups", fixed = TRUE)
    expect_match(text, "This cannot be said of the method, which is not recorded", fixed = TRUE)
})

test_that("a review gives one statement about the model when its two checks disagree", {
    v <- mic_review(pig_import(2017:2018), bounds ~ year, pig_pair, "Enterococcus faecalis", "tetracycline", organism_col = "organism",
        antibiotic_col = "antibiotic", B = 99L, seed = 1L, omit = character(), extended = TRUE, cv_folds = 2L, cv_repeats = 1L)
    expect_true(v$advice$warning)
    expect_false(v$advice$primary_excluded)
    expect_false(any(grepl("which does not prove that it describes them", v$advice$notes)))
    expect_equal(sum(grepl("simulated check says", v$advice$notes)), 1L)
    text <- said(v)
    expect_match(text, "describes the MICs of both groups: p = 0.01, so it does not", fixed = TRUE)
    # names of the prediction targets that a reader does not know
    expect_no_match(text, "native")
    expect_match(text, "each plate's own", fixed = TRUE)
    expect_match(text, "PO: proportional odds model", fixed = TRUE)
})

test_that("a review explains in words why a model gives no ratio and why it is not checked", {
    x <- dog_import()
    v <- mic_review(x, bounds ~ year + laboratory, dog_pair(x), "Staphylococcus pseudintermedius", "erythromycin", organism_col = "organism",
        antibiotic_col = "antibiotic", cluster = "laboratory", strata = character(), B = 0L, omit = character())
    text <- said(v)
    expect_no_match(text, "Binomial|mic_shift_bounds")
    expect_match(text, "it is not made when a column names the independent units", fixed = TRUE)
    # the object keeps the message of the calculation
    expect_match(v$unavailable$audit, "independent observations", fixed = TRUE)
    d <- data.frame(arm = c("a", "b"), panel = "P", mic = ">4", n = c(30, 40))
    x <- import_mic_table(d, list(P = c(1, 2, 4)), "mic", "panel", default_unit = "mg/L", count = "n")
    r <- mic_distribution_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "Example", "Drug", single_pair = TRUE)
    text <- said(r)
    expect_no_match(text, "AFT|improving direction")
    expect_match(text, "The calculation has no finite solution", fixed = TRUE)
})

test_that("groups with the same percentages are not given a largest change", {
    for (n in list(c(0, 0, 0, 0, 30), c(30, 0, 0, 0, 0), c(10, 10, 10, 10, 10))) {
        text <- said(pair_counts(n, 2 * n))
        expect_match(text, "The percentage of isolates above each concentration is the same in b and a.", fixed = TRUE)
        expect_no_match(text, "largest change")
    }
    expect_match(said(pair_counts(c(20, 10, 10, 10, 10), c(18, 12, 10, 10, 10))), "At every concentration the limits include no change. The largest change", fixed = TRUE)
})

test_that("a direction within laboratories that the pooled percentages hide is stated", {
    # above 2 mg/L in each laboratory 20 points more in b, in all isolates together 28 points fewer
    r <- lab_counts(low = c(180, 80, 0, 540), high = c(720, 20, 100, 360))
    k <- mic_category_check(r, 2, n_boot = 0L, n_perm = 999L, seed = 1L)
    expect_true(k$table$readings_differ)
    expect_gt(k$table$index_readings, .5)
    text <- said(k)
    expect_match(text, "46.0% of the isolates in b against 74.0% in a above 2 mg/L (all isolates together; compared within each lab the percentage is higher in b)", fixed = TRUE)
    # without the laboratories the two directions agree and nothing is added
    expect_no_match(said(mic_category_check(lab_counts(c(180, 80, 0, 540), c(720, 20, 100, 360), strata = NULL), 2, n_boot = 0L, n_perm = 999L, seed = 1L)),
                    "all isolates together")
})

test_that("a percentage kept needs an index in the direction of the cited difference", {
    # the largest difference is at 1 mg/L, fewer in b; over the whole plate the higher MIC is more often in b
    r <- pair_counts(c(10, 140, 60, 60, 30), c(60, 40, 70, 80, 50))
    k <- mic_category_check(r, list(two = c(1, 4)), n_boot = 0L, n_perm = 999L, seed = 1L)
    expect_lt(k$scan$statistic[1L], 0)
    expect_gt(k$table$index_readings, .5)
    expect_equal(which.max(abs(k$scan$statistic)), 1L)
    expect_gt(k$table$share_shown, 0)
    expect_lt(k$table$share_shown, 1)
    expect_no_match(said(k), "They keep")
})

test_that("p is not said to come from exchanged groups where whole laboratories get random signs", {
    r <- lab_counts(rep(10, 8), rep(c(5, 20), each = 4), lab = letters[1:8], arm = rep(c("a", "b"), each = 4), strata = NULL)
    k <- mic_category_check(r, 2, cluster = "lab", n_boot = 0L, n_perm = 999L, seed = 1L)
    text <- said(k)
    expect_no_match(text, "exchanges of the groups")
    expect_match(text, "999 random draws without a difference between the groups", fixed = TRUE)
})

test_that("one laboratory is described in the singular and without a claim about others", {
    x <- pig_import(2017:2018)$data
    x$lab <- "one"
    k <- mic_distribution_contrast(x, "year", "2017", "2018", c(1, 2, 4), cluster = "lab", count = "n")
    expect_match(said(k), "All isolates come from one lab, so isolates are the units and the result holds for it alone", fixed = TRUE)
    # the laboratories are weighted as units because the user asks for it
    k <- mic_distribution_contrast(x, "year", "2017", "2018", c(1, 2, 4), cluster = "lab", count = "n", weighting = "cluster")
    text <- said(k)
    expect_no_match(text, "the 1 values|1 of them have")
    expect_match(text, "All isolates have one value of the column lab, the independent unit, so the limits cannot say what other values would give", fixed = TRUE)
    kd <- mic_category_check(dog_report(strata = "laboratory", aft = FALSE), .5, cluster = "laboratory", n_boot = 0L, n_perm = 999L, seed = 1L)
    expect_match(said(kd), "1 of 38 values of laboratory is left out, because its plates test no breakpoint or it holds one group only", fixed = TRUE)
})

test_that("limits are named as limits next to a calculated ratio", {
    text <- said(pig_report())
    expect_match(text, "2018 to 2017: 119.7 (95% limits 3.252 to 4,407)", fixed = TRUE)
    text <- said(pig_report(conf.level = .9))
    expect_match(text, "(90% limits ", fixed = TRUE)
    x <- pig_import(2017:2018)
    k <- mic_category_check(pig_report(aft = FALSE), 8, n_boot = 0L, n_perm = 999L, seed = 1L)
    l <- mic_information_ladder(fit_micsurv(bounds ~ year, x$data, count = "n"), pig_pair, k, uncertainty = "model")
    text <- said(l)
    expect_match(text, "119.7 (95% limits 3.252 to 4,407)", fixed = TRUE)
    # one sentence with both numbers of isolates
    expect_match(text, "a study needs 544 \\([0-9,]+ to [0-9,]+\\) isolates in both groups together when it uses the MICs and 3,444 \\(at least [0-9,]+\\) when it uses the categories with the breakpoint 8 mg/L")
})

test_that("the ladder names the concentrations that its comparison leaves out", {
    x <- dog_import()
    pair <- data.frame(year = factor(c("2019", "2020")))
    r <- mic_distribution_report(x, bounds ~ year, pair, "Staphylococcus pseudintermedius", "erythromycin", organism_col = "organism",
        antibiotic_col = "antibiotic", aft = FALSE)
    k <- mic_category_check(r, 4, n_boot = 0L, n_perm = 999L, seed = 1L)
    l <- mic_information_ladder(fit_micsurv(bounds ~ year, x$data, count = "n"), pair, k, uncertainty = "model")
    expect_match(said(l), "Left out: 0.25, 0.5, 1 and 2 mg/L", fixed = TRUE)
})

test_that("the ordering index speaks of pairs within a laboratory when it forms them there", {
    text <- said(mic_order_index(dog_report(strata = "laboratory", aft = FALSE)))
    expect_match(text, "every isolate from 2020 is compared with every isolate from 2019 within the same laboratory", fixed = TRUE)
    expect_no_match(said(mic_order_index(pig_report(aft = FALSE))), "within the same")
})

test_that("a comparison within laboratories that keep one plate does not blame the plates", {
    x <- dog_import()
    v <- mic_review(x, bounds ~ year + laboratory, dog_pair(x), "Staphylococcus pseudintermedius", "erythromycin", organism_col = "organism",
        antibiotic_col = "antibiotic", strata = "laboratory", B = 0L, omit = character())
    text <- said(mic_geometry(v, "both"))
    expect_match(text, "compared only within the same laboratory, which used one plate", fixed = TRUE)
    expect_no_match(text, "cannot separate a change")
    # without the laboratories the plates can be part of the change
    v <- mic_review(x, bounds ~ year, data.frame(year = factor(c("2019", "2020"))), "Staphylococcus pseudintermedius", "erythromycin",
        organism_col = "organism", antibiotic_col = "antibiotic", B = 0L, omit = character())
    expect_match(said(mic_geometry(v, "both")), "cannot separate a change", fixed = TRUE)
})

test_that("a limit close to zero keeps its side of zero", {
    # the limit prints as 0.0 with one decimal although the change is shown
    t <- data.frame(threshold = 1, reference_lower = .9, reference_upper = .9, comparison_lower = .6, comparison_upper = .6,
                    delta_lower = -.3, delta_upper = -.3, ci_lower = -.59, ci_upper = -.0003, direction = "decrease")
    out <- micsurv:::mdc_show(t, "a", "b")
    expect_identical(out$limits_pp, "-59.0 to -0.03")
    expect_identical(out$change, "lower")
    t$ci_upper <- 0
    expect_identical(micsurv:::mdc_show(t, "a", "b")$limits_pp, "-59.0 to +0.0")
})

test_that("long names of groups do not break the tables", {
    lab <- c("isolates from calves treated with trimethoprim-sulfamethoxazole in the first month of life",
             "isolates from calves that were never treated with any antimicrobial during rearing")
    d <- data.frame(arm = rep(lab, each = 3), panel = "P", mic = rep(c("1", "2", "4"), 2), n = c(50, 30, 20, 20, 30, 50))
    x <- import_mic_table(d, list(P = c(1, 2, 4)), "mic", "panel", default_unit = "mg/L", count = "n")
    r <- mic_distribution_report(x, bounds ~ arm, data.frame(arm = lab), "Example", "Drug", single_pair = TRUE, aft = FALSE)
    k <- mic_category_check(r, 2, n_boot = 0L, n_perm = 999L, seed = 1L)
    for (z in list(r, k)) {
        out <- utils::capture.output(print(z))
        expect_lt(max(nchar(out)), 90)
        expect_true(any(grepl("reference comparison change_pp", out, fixed = TRUE)))
        expect_match(paste(trimws(out), collapse = " "), paste0("reference: ", lab[1L], "; comparison: ", lab[2L]), fixed = TRUE)
    }
    # short names stay in the headings
    expect_true(any(grepl("above_mg_L +a +b change_pp", utils::capture.output(print(pair_counts(1:5, 5:1))))))
})

test_that("overlap weights name the columns that they balance", {
    set.seed(3)
    d <- expand.grid(arm = c("a", "b"), lab = c("x", "y", "z"), mic = c("1", "2", "4"), stringsAsFactors = FALSE)
    d$n <- rpois(nrow(d), 12) + 1L
    d$b <- mic_to_interval(d$mic, panel = c(1, 2, 4))
    names(d)[names(d) == "b"] <- "bounds"
    k <- mic_distribution_contrast(d, "arm", "a", "b", c(1, 2), strata = "lab", count = "n", adjustment = "overlap")
    text <- said(k)
    expect_match(text, "make the two groups alike in lab (overlap weights)", fixed = TRUE)
    expect_match(text, "After weighting the groups are alike in lab.", fixed = TRUE)
    expect_no_match(text, "every other column")
})

test_that("a summary of a review writes large ratios without powers of ten", {
    v <- mic_review(pig_import(2017:2018), bounds ~ year, pig_pair, "Enterococcus faecalis", "tetracycline", organism_col = "organism",
        antibiotic_col = "antibiotic", B = 0L, omit = character(), extended = TRUE, scale_sensitivity = TRUE, cv_folds = 2L, cv_repeats = 1L)
    text <- said(summary(v))
    expect_match(text, "with a spread for each group 240,000,000", fixed = TRUE)
    expect_no_match(text, "[0-9]e\\+")
})

test_that("a panel plan says which group is which and names its tests", {
    g <- list(old = 2^(0:4), new = 2^(-3:3))
    text <- said(mic_panel_power(g, c(0, .5), c(.8, 1.2), n = c(60, 90), studies = 5L, B = 99L, seed = 1L))
    expect_match(text, "With 60 isolates in the reference group and 90 in the comparison group", fixed = TRUE)
    expect_no_match(text, "bonferroni")
    expect_match(text, "spread and shape together", fixed = TRUE)
    expect_match(said(mic_panel_information(g, c(0, .5), c(.8, 1.2))), "One isolate on plate new", fixed = TRUE)
})

test_that("an MIC50 outside the tested range for every combination is given once", {
    d <- utils::read.csv(system.file("extdata", "europe_poultry", "frequencies.csv", package = "micsurv"))
    d$b <- mic_to_interval(as.character(d$reading), panel = 2^(1:6))
    d$since <- d$year - 2014
    text <- said(mic_tail_mixture(b ~ since, d, count = d$n, component = "shift"))
    expect_match(text, "over the 2 combinations of the predictors: <2 mg/L in the group with lower MICs", fixed = TRUE)
})
