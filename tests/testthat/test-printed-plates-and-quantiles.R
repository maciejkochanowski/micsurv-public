# The printed answer of the functions that describe plates and MIC50/MIC90. Each
# print must begin with a sentence that answers the question of the function.
answer <- function(x) gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
lines_of <- function(x) length(utils::capture.output(print(x)))
extdata <- function(name) system.file("extdata", name, package = "micsurv", mustWork = TRUE)

dog_table <- function(name = "fda_dogs_spseud_erythromycin_2019_2020.csv") {
    d <- utils::read.csv(extdata(name), colClasses = c(reading = "character"))
    plates <- unique(d$plate)
    panels <- stats::setNames(lapply(strsplit(plates, " "), as.numeric), paste0("P", seq_along(plates)))
    d$p <- names(panels)[match(d$plate, plates)]
    import_mic_table(d, panels, "reading", "p", default_unit = "mg/L", count = "n", by = "year")
}
pig_table <- function(years = 2017:2019, long = FALSE) {
    d <- utils::read.csv(extdata("narms_efaecalis_pigs_tetracycline_2017_2019.csv"), colClasses = c(reading = "character"))
    d <- d[d$year %in% years, ]
    if (long) d <- d[rep(seq_len(nrow(d)), d$n), ]
    d$plate <- "CMV"
    import_mic_table(d, list(CMV = 2^(0:5)), "reading", "plate", default_unit = "mg/L",
                     count = if (!long) "n", by = "year")
}
coli_table <- function() import_mic_table(utils::read.csv(extdata("narms_ecoli_streptomycin.csv")),
    list(CMV1AGNF = c(32, 64), CMV3AGNF = 2^(1:6)), "MIC_mg_L", "plate", operator = "operator",
    default_unit = "mg/L", source = "FDA", count = "n", by = "year")
two_years <- function(x, a, b) {
    source_name <- function(k) if (is.null(x$data[[k]])) "not in the table" else as.character(x$data[[k]][1L])
    mic_contrast_report(x, bounds ~ year, data.frame(year = c(a, b)), source_name("organism"), source_name("antibiotic"),
                        uncertainty = "model", single_pair = TRUE)
}

test_that("the resolution report says what the plates share and how many MICs lie outside them", {
    r <- mic_resolution_report(two_years(dog_table(), 2019L, 2020L))
    s <- answer(r)
    expect_lt(lines_of(r), 25)
    expect_match(s, "Only one concentration, 4 mg/L, is on all 8 plates", fixed = TRUE)
    expect_match(s, "88.0% of 1462 isolates in 2019", fixed = TRUE)
    expect_match(s, "80.9% of 1479 isolates in 2020", fixed = TRUE)
    expect_match(s, "1771 of 2941 isolates (60.2%)", fixed = TRUE)
    expect_match(s, "2019 1462 693 (47.4%) 593 (40.6%) 869 (59.4%) 0.5 >4", fixed = TRUE)
    # still the plain list it was
    expect_true(is.list(r) && inherits(r, "list"))
    expect_equal(r$groups$left_count, c(693, 619))
    utils::capture.output(expect_invisible(print(r)))
    p <- answer(mic_resolution_report(two_years(pig_table(), 2017L, 2018L)))
    expect_match(p, "All isolates were tested at the same concentrations: 1, 2, 4, 8, 16 and 32 mg/L", fixed = TRUE)
    expect_match(p, ">32", fixed = TRUE)
})

test_that("the common grid gives the concentrations left and warns when only one is left", {
    g <- mic_common_grid(two_years(coli_table(), 2010L, 2014L))
    s <- answer(g)
    expect_lt(lines_of(g), 20)
    expect_match(s, "The 2 plates have 32 and 64 mg/L in common", fixed = TRUE)
    expect_match(s, "375 of 862 isolates (43.5%) lose detail", fixed = TRUE)
    expect_no_match(s, "Warning")
    expect_match(s, "391 (86.5%)", fixed = TRUE)
    one <- mic_common_grid(two_years(dog_table(), 2019L, 2020L))
    s <- answer(one)
    expect_match(s, "only one concentration in common, 4 mg/L", fixed = TRUE)
    expect_match(s, "Warning: ", fixed = TRUE)
    expect_equal(one$widened, 1771)
    expect_true(inherits(one, "list"))
})

test_that("comparability is one sentence with its reason", {
    x <- mic_panel_comparability(two_years(coli_table(), 2010L, 2014L))
    s <- answer(x)
    expect_lt(lines_of(x), 30)
    expect_match(s, paste("^The difference between 2010 and 2014 cannot be separated from the change of plate:",
        "all 452 isolates of 2010 were tested on plate CMV1AGNF and all 410 isolates of 2014 on plate CMV3AGNF\\."))
    expect_match(s, "tested 32 and 64 mg/L", fixed = TRUE)
    expect_match(s, "laboratory and the test method were not given", fixed = TRUE)
    p <- answer(mic_panel_comparability(two_years(pig_table(), 2017L, 2018L)))
    expect_match(p, "All isolates of 2017 and 2018 were tested on the same plate (CMV), so a change of plate cannot explain", fixed = TRUE)
    d <- mic_panel_comparability(two_years(dog_table(), 2019L, 2020L))
    expect_lt(lines_of(d), 40)
    expect_match(answer(d), "The difference between 2019 and 2020 can be separated from the change of plate", fixed = TRUE)
    expect_match(answer(d), "of 38 laboratories hold isolates of both", fixed = TRUE)
})

test_that("two years can be checked for a change of plate straight after the import", {
    for (case in list(list(coli_table(), 2010L, 2014L), list(dog_table(), 2019L, 2020L))) {
        direct <- mic_panel_comparability(case[[1L]], group = "year")
        report <- mic_panel_comparability(two_years(case[[1L]], case[[2L]], case[[3L]]))
        for (k in c("edges", "measurement_cells", "components", "rank", "columns", "estimable", "by_factor",
                    "missing", "levels", "group", "offsets")) expect_equal(direct[[k]], report[[k]], info = k)
        expect_identical(answer(direct), answer(report))
    }
    pigs <- pig_table()
    expect_error(mic_panel_comparability(pigs), "group must name")
    expect_error(mic_panel_comparability(pigs, group = "farm"), "group must name")
    expect_error(mic_panel_comparability(pigs, group = "year"), "2017, 2018, 2019")
    expect_error(mic_panel_comparability(pigs, group = "year", reference = 2017, comparison = 2016), "2016")
    three <- mic_panel_comparability(pigs, group = "year", reference = 2017, comparison = 2019)
    expect_equal(three$levels, c("2017", "2019"))
    expect_equal(sum(three$edges$n), 947)
    expect_equal(mic_panel_comparability(pig_table(long = TRUE), group = "year", reference = 2017, comparison = 2019)$edges, three$edges)
    expect_error(mic_panel_comparability(two_years(pigs, 2017L, 2018L), group = "year"), "import_mic_table")
})

test_that("isolates without a readable MIC are left out of the check and counted", {
    d <- data.frame(year = rep(c("a", "b"), each = 3), plate = "P", mic = c("1", "2", "3", "1", "<=1", NA), n = c(5, 6, 7, 8, 9, 10))
    x <- suppressWarnings(import_mic_table(d, list(P = c(1, 2, 4)), "mic", "plate", default_unit = "mg/L", count = "n"))
    r <- mic_panel_comparability(x, group = "year")
    expect_equal(r$edges$n, c(11, 17))
    expect_match(answer(r), "17 isolates were left out", fixed = TRUE)
    two <- d
    two$antibiotic <- rep(c("x", "y"), 3)
    two <- suppressWarnings(import_mic_table(two, list(P = c(1, 2, 4)), "mic", "plate", default_unit = "mg/L", count = "n"))
    expect_error(mic_panel_comparability(two, group = "year"), "more than one antibiotic")
})

test_that("two years joined only by a year on both plates are described so", {
    d <- data.frame(year = c(2010, 2012, 2012, 2014), plate = c("A", "A", "B", "B"), mic = "2", n = c(30, 10, 12, 40))
    x <- import_mic_table(d, list(A = c(1, 2), B = c(2, 4)), "mic", "plate", default_unit = "mg/L", count = "n")
    r <- mic_panel_comparability(x, group = "year", reference = 2010, comparison = 2014)
    expect_true(r$estimable)
    expect_match(answer(r), "2010 and 2014 have no plate in common", fixed = TRUE)
    expect_match(answer(r), "2012", fixed = TRUE)
})

test_that("a change of laboratory is named as the reason when the plate is the same", {
    d <- data.frame(year = c("a", "a", "b", "b"), plate = "P", laboratory = c("L1", "L1", "L2", "L2"), mic = c("1", "2", "1", "2"), n = 10)
    x <- import_mic_table(d, list(P = c(1, 2)), "mic", "plate", default_unit = "mg/L", count = "n")
    s <- answer(mic_panel_comparability(x, group = "year"))
    expect_match(s, "The difference between a and b cannot be separated from the change of laboratory", fixed = TRUE)
    expect_match(s, "no laboratory holds isolates of both", fixed = TRUE)
})

test_that("MIC50 and MIC90 from the MICs alone are printed as a laboratory writes them", {
    x <- coli_table()$data
    x$year <- factor(x$year)
    fit <- fit_micsurv(bounds ~ year, x, count = n)
    z <- turnbull_diagnostic(fit, by = "year")
    s <- answer(z)
    expect_lt(lines_of(z), 20)
    expect_match(s, "2010: MIC50 <=32 mg/L, MIC90 64 mg/L (452 isolates)", fixed = TRUE)
    expect_match(s, "2014: MIC50 8 mg/L, MIC90 16 mg/L (410 isolates)", fixed = TRUE)
    expect_match(s, "9.1 percentage points", fixed = TRUE)
    expect_equal(z$quantiles$mic, c("<=32", "64", "8", "16"))
    expect_equal(z$quantiles$right, c(32, 64, 8, 16))
    expect_true(inherits(z, "list"))
    d <- data.frame(mic = c("<=1", "2", "2", "4", "4", "8", ">8"))
    d$b <- mic_to_interval(d$mic, dilution_factor = 2)
    d$b$left[2] <- 0
    d$b$censoring[2] <- "left"
    expect_warning(u <- turnbull_diagnostic(fit_micsurv(b ~ 1, d), max_iter = 1L), "iteration limit")
    expect_match(answer(u), "not calculated", fixed = TRUE)
    expect_no_match(answer(u), "departs")
    b <- mic_quantile_bounds(x$bounds[x$year == "2010", ], count = x$n[x$year == "2010"])
    s <- answer(b)
    expect_match(s, "^MIC50 is <=32 mg/L and MIC90 is 64 mg/L")
    expect_match(s, "452 isolates", fixed = TRUE)
    expect_no_match(s, "Inf|TRUE|FALSE")
    expect_equal(b$mic, c("<=32", "64"))
    expect_true(is.data.frame(b))
    expect_equal(names(b)[1:6], c("prob", "lower", "upper", "lower_open", "upper_closed", "n"))
    # isolates of several plates leave more than one step open
    wide <- mic_quantile_bounds(data.frame(left = c(1, 2, 4), right = c(16, 4, 8)), .5)
    expect_equal(wide$mic, ">2 to 8")
    expect_match(answer(wide), "above 2 and at or below 8", fixed = TRUE)
    # a plate without 2 mg/L: the laboratory still writes 4
    coarse <- mic_to_interval(c("4", "4", "4"), panel = c(.25, .5, 1, 4))
    expect_equal(mic_quantile_bounds(coarse, .5)$mic, "4")
    expect_equal(mic_quantile_bounds(mic_to_interval("0.12", panel = c(.06, .12, .25)), .5)$mic, "0.12")
    # columns taken out by the user are printed as they are
    expect_match(answer(b[c("prob", "upper")]), "upper", fixed = TRUE)
})

test_that("resampling limits are explained and counts stand for isolates", {
    x <- pig_table(2017:2018)$data
    a <- mic_quantile_bound_ci(x$bounds, .25, count = x$n, group = x$year, reference = 2017, comparison = 2018, n_boot = 199L, seed = 1L)
    y <- pig_table(2017:2018, long = TRUE)$data
    b <- mic_quantile_bound_ci(y$bounds, .25, group = y$year, reference = 2017, comparison = 2018, n_boot = 199L, seed = 2L)
    expect_equal(a$n_units, 626L)
    expect_equal(b$n_units, 626L)
    expect_equal(a$table[c("lower", "upper", "n")], b$table[c("lower", "upper", "n")])
    # other random draws, enough of them: the same tested concentrations
    many <- lapply(1:2, function(s) mic_quantile_bound_ci(x$bounds, .25, count = x$n, group = x$year, reference = 2017,
                                                          comparison = 2018, n_boot = 4999L, seed = s)$table)
    expect_equal(many[[1L]], many[[2L]])
    expect_true(all(unlist(many[[1L]][1:2, c("ci_lower", "ci_upper")]) %in% c(0, 2^(0:5), Inf)))
    # the same draws: identical limits
    same <- mic_quantile_bound_ci(y$bounds, .25, group = y$year, reference = 2017, comparison = 2018, n_boot = 199L, seed = 1L)
    expect_equal(a$table, same$table)
    s <- answer(a)
    expect_match(s, "MIC25 is 32 mg/L in 2017 (306 isolates) and >32 mg/L in 2018 (320 isolates)", fixed = TRUE)
    expect_match(s, "199 random draws of the isolates", fixed = TRUE)
    expect_no_match(paste(s, a$note), "identification set|quantile bounds|dilution intervals|units")
    d <- data.frame(arm = rep(c("early", "late"), each = 30), farm = rep(paste0("L", 1:10), each = 6),
        mic = c(rep(c("<=1", "2"), c(22, 8)), rep(c("2", "4", ">4"), c(10, 15, 5))))
    f <- mic_quantile_bound_ci(mic_to_interval(d$mic, panel = c(1, 2, 4)), .5, cluster = d$farm, group = d$arm,
                               reference = "early", comparison = "late", n_boot = 99L, seed = 1L)
    expect_match(answer(f), "farm", fixed = TRUE)
    expect_match(answer(f), "more than 2 times", fixed = TRUE)
})

test_that("a calculated MIC90 that no plate measured is marked", {
    x <- pig_table(2017:2018)$data
    x$year <- factor(x$year)
    fit <- fit_micsurv(bounds ~ year, x, count = n)
    groups <- data.frame(year = factor(c("2017", "2018")))
    p <- predict_mic_quantiles(fit, groups)
    expect_true(all(p$status == "ok"))
    expect_equal(p$tested_range, rep("above", 4))
    s <- answer(p)
    expect_match(s, "All 4 values calculated by the model lie outside the tested concentrations: no plate measured them", fixed = TRUE)
    expect_match(s, "highest tested concentration, 32 mg/L", fixed = TRUE)
    r <- mic_quantile_report(fit, groups)
    s <- answer(r)
    expect_lt(lines_of(r), 25)
    expect_match(s, "no plate measured them", fixed = TRUE)
    expect_match(s, "report >32", fixed = TRUE)
    expect_equal(r$mic_from_data, rep(">32", 4))
    expect_equal(r$agrees_with_data, rep(TRUE, 4))
    expect_equal(r[names(p)], p)
    # the calculated value lies on the plate and still contradicts the MICs
    y <- coli_table()$data
    y$year <- factor(y$year)
    q <- mic_quantile_report(fit_micsurv(bounds ~ year, y, count = n), data.frame(year = factor("2014")), probs = .95)
    expect_equal(q$agrees_with_data, FALSE)
    expect_equal(q$tested_range, "within")
    expect_match(answer(q), "outside the interval that the MICs allow", fixed = TRUE)
    expect_match(answer(q), "the MICs give 64", fixed = TRUE)
    # a group without isolates has no value from the MICs
    d <- data.frame(mic = rep(c("<=1", "2", "2", "4", "4", "8", ">8"), 2), age = rep(1:2, each = 7))
    m <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4, 8)) ~ age, d)
    e <- mic_quantile_report(m, data.frame(age = 1.5), probs = .5)
    expect_true(is.na(e$mic_from_data))
    expect_match(answer(e), "no isolates in this group", fixed = TRUE)
    # one line per group, not per isolate
    expect_lt(lines_of(mic_quantile_report(m)), 20)
    expect_lt(lines_of(predict_mic_quantiles(m)), 20)
})

test_that("the import counts isolates and gives the reasons in words", {
    d <- data.frame(plate = "A", mic = c("1", "3", "<0.25", ">=2", ">2", NA), n = c(10, 4, 3, 2, 20, 1), stringsAsFactors = FALSE)
    expect_warning(x <- import_mic_table(d, list(A = c(.25, .5, 1, 2)), "mic", "plate", default_unit = "mg/L", count = "n"),
        "9 of 40 isolates (3 of 6 rows) could not be read", fixed = TRUE)
    message <- tryCatch(import_mic_table(d, list(A = c(.25, .5, 1, 2)), "mic", "plate", default_unit = "mg/L", count = "n"),
                        warning = conditionMessage)
    expect_match(message, "a concentration that is not on the plate", fixed = TRUE)
    expect_no_match(message, "off_panel|ambiguous_ge|unsupported_operator")
    # the codes stay for programs
    first <- x$problems[!duplicated(x$problems$row), ]
    expect_equal(first$row, c(2, 3, 4, 6))
    expect_equal(first$reason, c("off_panel", "unsupported_operator", "ambiguous_ge", "missing_value"))
    expect_true(all(nzchar(x$problems$explanation)))
    expect_equal(x$summary$invalid, 9)
    s <- answer(x$summary)
    expect_match(s, "isolates", fixed = TRUE)
    expect_match(s, "10 (33.3%)", fixed = TRUE)
    expect_match(s, "at or below the lowest concentration", fixed = TRUE)
    expect_no_match(s, "frac_|cells|observations")
    s <- answer(x)
    expect_lt(lines_of(x), 30)
    expect_match(s, "Of 40 isolates, 9 could not be read and 1 has no MIC", fixed = TRUE)
    expect_match(s, "row 2", fixed = TRUE)
    # a comparison stops at these rows, it does not leave them out by itself
    expect_match(s, "Correct these rows, or exclude them with a reason", fixed = TRUE)
    e <- data.frame(arm = rep(c("a", "b"), each = 3), plate = "A", mic = c("1", "2", "zz", "1", "2", ">2"))
    e <- suppressWarnings(import_mic_table(e, list(A = c(1, 2)), "mic", "plate", default_unit = "mg/L"))
    e_report <- function(...) mic_contrast_report(e, bounds ~ arm, data.frame(arm = c("a", "b")), "B", "D",
                                                  uncertainty = "model", single_pair = TRUE, ...)
    expect_error(e_report(), "row(s): 3", fixed = TRUE)
    expect_s3_class(e_report(exclude = c("3" = "typing error")), "mic_contrast_report")
    expect_match(answer(e), "2 of 5 MIC results (40.0%) lie inside the tested range of the plate", fixed = TRUE)
    expect_match(answer(e), "Of 6 MIC results, 1 could not be read.", fixed = TRUE)
    whole <- answer(dog_table())
    expect_match(whole, "459 of 2941 isolates (15.6%) have an MIC inside the tested range", fixed = TRUE)
    expect_match(whole, "No MIC is missing or unreadable", fixed = TRUE)
    expect_true(inherits(x, "list"))
    # every reason has words
    expect_false(anyNA(micsurv:::import_reason(c("unknown_panel", "unsupported_unit", "two_operator_fields", "missing_operator",
        "unsupported_operator", "undocumented_equal", "ambiguous_ge", "conflicting_ge_rules", "missing_value", "two_operators",
        "off_panel", "no_previous", "panel_required", "bounds_precision", "invalid_format", "nonpositive_or_nonfinite"))))
})

test_that("the shift bounds begin with the answer and keep silent about an empty range", {
    s <- mic_shift_bounds(two_years(pig_table(2017:2018), 2017L, 2018L))
    out <- answer(s)
    expect_match(out, "No change in the percentage of isolates above a concentration is shown between 2017 and 2018", fixed = TRUE)
    expect_match(out, "+11.0 percentage points above 32 mg/L (95% limits -4.3 to +26.2)", fixed = TRUE)
    expect_no_match(out, "multiplier|factor|Inf")
    dog <- answer(mic_shift_bounds(two_years(dog_table(), 2019L, 2020L)))
    expect_match(dog, "more than 0.5 and less than 2 times", fixed = TRUE)
    d <- data.frame(arm = rep(c("a", "b"), each = 2), mic = rep(c("<=1", ">1"), 2), n = c(900, 100, 100, 900), plate = "P")
    x <- import_mic_table(d, list(P = 1), "mic", "plate", default_unit = "mg/L", count = "n")
    r <- mic_contrast_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "B", "D", uncertainty = "model", single_pair = TRUE)
    expect_match(answer(mic_shift_bounds(r)), "The percentage of isolates with an MIC above 1 mg/L was higher in b than in a", fixed = TRUE)
    expect_error(mic_shift_bounds(two_years(pig_table(), 2017L, 2018L)), "compares two groups")
})

test_that("the panel audit begins with a sentence without technical words", {
    a <- mic_panel_audit(two_years(coli_table(), 2010L, 2014L))
    s <- answer(a)
    expect_match(s, "^None of the 3 curves used by the package fits the MICs")
    expect_match(s, "0.53 to 0.94 twofold dilutions", fixed = TRUE)
    expect_no_match(s, "slack|dual|certificate|well")
    p <- answer(mic_panel_audit(two_years(pig_table(2017:2018), 2017L, 2018L)))
    expect_match(p, "The MICs do not rule out any of the 3 curves", fixed = TRUE)
    expect_match(p, "94.1% of the isolates have an MIC outside the tested range", fixed = TRUE)
})

test_that("the prediction check names the better method and how far it is better", {
    x <- mic_prediction_check(two_years(coli_table(), 2010L, 2014L), folds = 5L, repeats = 2L)
    s <- answer(x)
    expect_lt(lines_of(x), 25)
    expect_match(s, "counted percentages", fixed = TRUE)
    expect_match(s, "proportional-odds", fixed = TRUE)
    expect_match(s, "in each of the 2 repeats", fixed = TRUE)
    expect_no_match(s, "PO-G|native|brier|Brier")
    expect_true(inherits(x, "list"))
    p <- answer(mic_prediction_check(two_years(pig_table(2017:2018), 2017L, 2018L), folds = 5L, repeats = 2L))
    expect_match(p, "All 6 methods predicted the MICs of isolates left out about equally well", fixed = TRUE)
    one <- mic_prediction_check(two_years(coli_table(), 2010L, 2014L), folds = 5L, repeats = 1L)
    expect_match(answer(one), "With one repeat", fixed = TRUE)
})

test_that("less common designs also begin with a true sentence", {
    pair <- function(x, ...) mic_contrast_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "B", "D",
                                                 uncertainty = "model", single_pair = TRUE, ...)
    d <- data.frame(arm = rep(c("a", "b"), each = 3), panel = rep(c("P", "Q"), each = 3),
                    mic = c("<=1", "2", ">2", "<=4", "8", ">8"), n = c(20, 20, 20, 20, 25, 15))
    x <- import_mic_table(d, list(P = c(1, 2), Q = c(4, 8)), "mic", "panel", default_unit = "mg/L", count = "n")
    r <- pair(x)
    expect_match(answer(mic_resolution_report(r)), "The 2 plates have no concentration in common", fixed = TRUE)
    expect_match(answer(mic_resolution_report(r)), "cannot be recoded to common concentrations", fixed = TRUE)
    expect_match(answer(mic_shift_bounds(r)), "cannot be compared directly between a and b", fixed = TRUE)
    expect_match(answer(mic_shift_bounds(r)), "more than 2 and less than 8 times those of a", fixed = TRUE)
    expect_match(answer(mic_panel_comparability(x, group = "arm")), "These plates have no concentration in common", fixed = TRUE)
    # clusters are named by their column
    g <- expand.grid(arm = c("a", "b"), farm = 1:12, k = 1:5)
    g$mic <- rep(c("<=1", "2", ">2"), length.out = nrow(g))
    g$panel <- "P"
    y <- import_mic_table(g, list(P = c(1, 2)), "mic", "panel", default_unit = "mg/L")
    expect_match(answer(y), "MIC results", fixed = TRUE)
    m <- mic_contrast_report(y, bounds ~ arm, data.frame(arm = c("a", "b")), "B", "D", cluster = "farm",
                             uncertainty = "cluster_jackknife_t", single_pair = TRUE)
    expect_match(answer(mic_shift_bounds(m)), "Based on 120 isolates from 12 values of farm", fixed = TRUE)
    # too few clusters for the folds: no method is named
    few <- mic_prediction_check(m, folds = 50L, repeats = 1L)
    expect_match(answer(few), "No method can be named as better", fixed = TRUE)
    # a value just outside the interval of the MICs is not hidden by rounding
    q <- mic_quantile_report(fit_micsurv(bounds ~ 1, y$data))[1, ]
    q$estimate <- 2.0001
    q$sample_quantile_lower <- 1
    q$sample_quantile_upper <- 2
    q$mic_from_data <- "2"
    q$agrees_with_data <- FALSE
    expect_match(answer(q), "2.0001 mg/L by the model, the MICs give 2 mg/L (above 1, at or below 2)", fixed = TRUE)
    expect_match(answer(q), "by less than 0.1 twofold dilutions", fixed = TRUE)
    # some curves excluded, others not
    a <- mic_panel_audit(two_years(coli_table(), 2010L, 2014L))
    a$summary$status[1:2] <- "not_excluded"
    expect_match(answer(a), "The MICs rule out 1 of the 3 curves used by the package (Weibull)", fixed = TRUE)
})
