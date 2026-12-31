# The merging function must agree with its parts and must take the branch the
# stated tests imply, not the one the example happens to suggest.

identification_data <- function(n, sd, ntail, seed = 11) {
    set.seed(seed)
    arm <- rep(c("a", "b"), each = n)
    value <- exp(stats::rnorm(2 * n, ifelse(arm == "b", log(2), 0), sd))
    # The plate starts below both medians, so the readings fix their ratio from both sides.
    reading <- as.character(cut(value, c(-Inf, .5, 1, 2, 4, Inf),
                                labels = c("<=0.5", "1", "2", "4", ">4")))
    # Readings forced above the top well in one arm alone, which the body of
    # the distribution is too tight to produce.
    if (ntail) reading[seq_len(ntail)] <- ">4"
    d <- data.frame(arm = arm, site = rep(sprintf("s%02d", 1:8), length.out = 2 * n),
                    panel = "P", reading = reading, stringsAsFactors = FALSE)
    d$bounds <- mic_to_interval(d$reading, panel = c(.5, 1, 2, 4))
    d
}

# A fit the model describes, and one it does not.
identification_model <- function(tail = FALSE) {
    d <- if (tail) identification_data(600, .18, 6) else identification_data(400, .45, 0)
    list(model = fit_micsurv(bounds ~ arm, d, cluster = site, n_boot = 0L),
         profiles = data.frame(arm = c("a", "b")), data = d,
         fit = function(m) mic_fit_table(m, panels = list(P = c(.5, 1, 2, 4)),
                                         by = if (tail) "arm" else NULL))
}

test_that("every reported quantity equals the output it was composed from", {
    z <- identification_model()
    cc <- cluster_contrast(z$model, z$profiles, uncertainty = "cluster_sandwich")
    ft <- z$fit(z$model)
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich", fit = ft)
    row <- cc$table[cc$table$method == "cluster_sandwich", ]
    expect_equal(r$table$ratio_as_fitted, row$ratio)
    expect_equal(r$table$conf.low, row$conf.low)
    expect_equal(r$table$conf.high, row$conf.high)
    expect_equal(r$table$df, row$df)
    expect_equal(r$contrast$ratio, row$ratio)
    # Handing the same contrast over gives the same report, with what the readings of the
    # model fix without it.
    direct <- mic_identification_report(cc, uncertainty = "cluster_sandwich", fit = ft)
    expect_equal(direct$table, r$table)
    expect_true(r$table$bound_checked)
    alone <- r$evidence$quantity == "bound from the MICs alone"
    expect_equal(sum(alone), 1L)
    expect_equal(direct$evidence, r$evidence)
})

test_that("a fitted second component withholds the quantiles on its own", {
    z <- identification_model(tail = TRUE)
    mixture <- mic_tail_mixture(bounds ~ arm, z$data, component = "above_panel",
                                eligible = z$data$arm == "a")
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                   mixture = mixture)
    expect_equal(r$table$component, "identified")
    expect_true(is.na(r$table$misfit_cells))
    expect_equal(r$table$branch, 2L)
    expect_false(r$table$ratio_withheld)
})

test_that("a clean fit reports the ratio and the quantiles", {
    z <- identification_model()
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                   fit = z$fit(z$model))
    expect_equal(r$table$branch, 1L)
    expect_false(r$table$ratio_withheld)
    expect_true(r$verdict$tail_described)
    expect_equal(r$table$ratio, r$table$ratio_as_fitted)
})

test_that("misplaced cells withhold the quantiles and keep the ratio", {
    z <- identification_model(tail = TRUE)
    ft <- z$fit(z$model)
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich", fit = ft)
    expect_equal(r$table$branch, 2L)
    expect_false(r$table$ratio_withheld)
    expect_gt(r$table$misfit_cells, 0)
    # The cells it names are the ones the fit table flags, worst first.
    expect_true(all(abs(r$misfit$std_residual) > 3 | r$misfit$expected < 1))
    expect_equal(r$misfit$reading[1], r$misfit$reading[order(-abs(r$misfit$std_residual))][1])
})

test_that("a component on a handful of readings withholds the quantiles, not the ratio", {
    z <- identification_model(tail = TRUE)
    thin <- structure(list(status = "thin_support", share = .003, n_in_support = 1,
        reason = "Only 1 reading(s) lie above the top well.",
        coefficients = stats::coef(z$model)), class = "micsurv_tail_mixture")
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = z$fit(z$model), mixture = thin)
    # The count is a statement about the tail. It says the quantiles are not to
    # be quoted; it says nothing about a ratio the component leaves in place.
    expect_equal(r$table$component, "thin")
    expect_equal(r$table$branch, 2L)
    expect_false(r$table$ratio_withheld)
    expect_false(r$verdict$tail_described)
})

test_that("an open identification set withholds the ratio", {
    z <- identification_model()
    bd <- data.frame(target = c("reference", "comparison", "ratio"), prob = .5,
                     lower = c(0, 1, 2), upper = c(.25, 2, Inf))
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                   fit = z$fit(z$model), bounds = bd)
    expect_equal(r$table$branch, 3L)
    expect_true(r$table$ratio_withheld)
    expect_true(is.na(r$table$ratio))
    expect_true(r$verdict$bound_open)
    # The fitted value is kept so that the text can say what was withheld.
    expect_true(is.finite(r$table$ratio_as_fitted))
    expect_match(r$table$reason, "no upper limit")
    # A closed set leaves the ratio where it was.
    bd$upper[3] <- 8
    closed <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                        fit = z$fit(z$model), bounds = bd)
    expect_false(closed$table$ratio_withheld)
    expect_equal(closed$table$branch, 1L)
})

test_that("fit_groups judges the fit on the arms being compared", {
    z <- identification_model(tail = TRUE)
    ft <- z$fit(z$model)
    all_groups <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                            fit = ft)
    one <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                     fit = ft, fit_groups = "b")
    expect_lte(one$table$misfit_cells, all_groups$table$misfit_cells)
    expect_true(all(one$misfit$group == "b"))
    expect_error(mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = ft, fit_groups = "zz"), "fit_groups must name groups")
})

test_that("a refusal for want of a second component is not a failure", {
    z <- identification_model()
    refusal <- structure(class = c("micsurv_tail_unidentified", "error", "condition"),
        list(message = "No eligible reading lies above its top well.", call = NULL))
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = z$fit(z$model), mixture = refusal)
    expect_equal(r$table$component, "absent")
    expect_equal(r$table$branch, 1L)
    expect_true(r$verdict$tail_described)
})

test_that("the ratio is withheld when the component moves it out of its interval", {
    z <- identification_model(tail = TRUE)
    cc <- cluster_contrast(z$model, z$profiles, uncertainty = "cluster_sandwich")
    ft <- z$fit(z$model)
    row <- cc$table[cc$table$method == "cluster_sandwich", ]
    inside <- mic_identification_report(cc, uncertainty = "cluster_sandwich", fit = ft,
                                        mixture_ratio = row$ratio)
    outside <- mic_identification_report(cc, uncertainty = "cluster_sandwich", fit = ft,
                                         mixture_ratio = row$conf.high * 1.05)
    expect_true(inside$verdict$ratio_stable)
    expect_equal(inside$table$branch, 2L)
    expect_false(outside$verdict$ratio_stable)
    expect_equal(outside$table$branch, 3L)
})

test_that("the two-component ratio comes from the mixture's own coefficients", {
    z <- identification_model(tail = TRUE)
    mixture <- mic_tail_mixture(bounds ~ arm, z$data, component = "above_panel",
                                eligible = z$data$arm == "a")
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = z$fit(z$model), mixture = mixture)
    expect_equal(r$table$ratio_two_components, unname(exp(stats::coef(mixture)[["armb"]])))
})

test_that("the category split and the data-only bounds travel unchanged", {
    z <- identification_model()
    x <- import_mic_table(z$data[setdiff(names(z$data), "bounds")], list(P = c(.5, 1, 2, 4)),
                          "reading", "panel", default_unit = "mg/L")
    rep2 <- mic_distribution_report(x, bounds ~ arm, data.frame(arm = c("a", "b")),
                                    "Example", "Drug", aft = FALSE, single_pair = TRUE)
    cat2 <- mic_category_check(rep2, list("R >= 4" = 2), cluster = z$data$site, n_boot = 0L)
    bd <- mic_quantile_bounds(z$data$bounds, probs = .5)
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = z$fit(z$model), category = cat2, bounds = bd)
    expect_equal(r$category, cat2$table)
    expect_equal(r$table$share_shown, cat2$table$share_shown[1])
    expect_equal(r$table$index_readings, cat2$table$index_readings[1])
    expect_equal(r$bounds$lower[1], bd$lower[1])
    expect_true(any(r$evidence$source == "mic_category_check()"))
    expect_true(any(r$evidence$source == "mic_quantile_bounds()"))
})

test_that("bad input is refused", {
    z <- identification_model()
    ft <- z$fit(z$model)
    cc <- cluster_contrast(z$model, z$profiles, uncertainty = "cluster_sandwich")
    expect_error(mic_identification_report(z$model), "Supply profiles")
    expect_error(mic_identification_report(z$data, z$profiles), "cluster_contrast")
    expect_error(mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = z$data), "mic_fit_table")
    expect_error(mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = ft, mixture = 1), "mic_tail_mixture")
    expect_error(mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
        fit = ft, category = 1), "mic_category_check")
    expect_error(mic_identification_report(z$model, z$profiles, residual_cut = -1), "residual_cut")
    expect_error(mic_identification_report(cc, uncertainty = "cluster_cr2"),
                 "no row for uncertainty")
})

test_that("an identified component without a comparable ratio is refused", {
    z <- identification_model(tail = TRUE)
    cc <- cluster_contrast(z$model, z$profiles, uncertainty = "cluster_sandwich")
    mixture <- mic_tail_mixture(bounds ~ arm, z$data, component = "above_panel",
                                eligible = z$data$arm == "a")
    # The contrast was handed over, so the design the mixture was fitted on is
    # not available and the comparison cannot be made silently.
    expect_error(mic_identification_report(cc, uncertainty = "cluster_sandwich",
        fit = z$fit(z$model), mixture = mixture), "mixture_ratio")
})

test_that("printing names the branch and the sources", {
    z <- identification_model(tail = TRUE)
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                   fit = z$fit(z$model))
    out <- paste(capture.output(print(r)), collapse = "\n")
    expect_equal(r$table$branch, 2L)
    expect_match(out, "What to report: the ratio of medians, without fitted percentiles")
    expect_match(out, "For the report: The median MIC in ")
    expect_match(r$sentence, "times that in")
    expect_match(out, "cluster_contrast\\(\\)")
    expect_match(out, "Evidence")
})

test_that("the report sentence states the limit when the readings fix one side only", {
    z <- identification_model(tail = TRUE)
    r <- mic_identification_report(z$model, z$profiles, uncertainty = "cluster_sandwich",
                                   fit = z$fit(z$model))
    expect_identical(r$sentence, r$table$sentence)
    expect_match(r$sentence, "CI")
    expect_identical(r$table$branch, 2L)
})

test_that("the sentence names the groups and, once, the predictors held equal", {
    set.seed(7)
    n <- 480
    z <- data.frame(year = factor(rep(c("2023", "2024"), each = n / 2)),
                    laboratory = factor(rep(sprintf("lab%02d", 1:8), length.out = n)),
                    host = factor(rep(rep(c("cat", "dog"), each = 8), length.out = n)))
    v <- exp(stats::rnorm(n, ifelse(z$year == "2024", log(1.6), 0) + as.integer(z$laboratory) / 10, .5))
    z$reading <- as.character(cut(v, c(-Inf, .5, 1, 2, 4, Inf), labels = c("<=0.5", "1", "2", "4", ">4")))
    z$bounds <- mic_to_interval(z$reading, panel = c(.5, 1, 2, 4))
    pair <- data.frame(year = factor(c("2023", "2024")),
                       laboratory = factor("lab01", levels(z$laboratory)))
    m <- fit_micsurv(bounds ~ year + laboratory, z, cluster = "laboratory")
    cc <- cluster_contrast(m, pair, uncertainty = "cluster_cr2")
    expect_equal(cc$table$reference_label, "2023, lab01")
    expect_equal(c(cc$table$reference_short, cc$table$comparison_short), c("2023", "2024"))
    r <- mic_identification_report(cc, uncertainty = "cluster_cr2")
    expect_match(r$table$sentence,
        "^The median MIC in 2024 was [0-9.]+ times that in 2023 \\(95% CI [0-9.]+ to [0-9.]+\\), with laboratory held equal\\.$")
    expect_equal(r$table$held_fixed, "laboratory")
    expect_equal(r$table$reference_label, "2023, lab01")
    expect_equal(c(r$table$reference_short, r$table$comparison_short), c("2023", "2024"))
    expect_output(print(r), "2024 versus 2023\nHeld equal: laboratory")
    # The ratio does not depend on the laboratory named in the profiles.
    other <- pair
    other$laboratory <- factor("lab05", levels(z$laboratory))
    expect_equal(cluster_contrast(m, other, uncertainty = "cluster_cr2")$table$ratio, cc$table$ratio)
    # A limit comes from the readings of the two groups, so nothing is said to be held equal.
    open <- data.frame(target = "ratio", prob = .5, lower = 2, upper = Inf)
    lim <- mic_identification_report(cc, uncertainty = "cluster_cr2", bounds = open)
    expect_equal(lim$table$branch, 3L)
    expect_match(lim$table$sentence, "in 2024 was more than 2 times that in 2023;", fixed = TRUE)
    expect_false(grepl("held equal", lim$table$sentence))
    # With an interaction the ratio belongs to the laboratory given, and the labels keep it.
    mi <- fit_micsurv(bounds ~ year * laboratory, z, cluster = "laboratory")
    ci <- cluster_contrast(mi, pair, uncertainty = "model")
    expect_equal(c(ci$table$reference_short, ci$table$comparison_short), c("2023, lab01", "2024, lab01"))
    ri <- mic_identification_report(ci, uncertainty = "model")
    expect_match(ri$table$sentence, "in 2024, lab01 was", fixed = TRUE)
    expect_equal(ri$table$held_fixed, "")
    # One predictor: the sentence of earlier versions.
    m1 <- fit_micsurv(bounds ~ year, z, cluster = "laboratory")
    r1 <- mic_identification_report(cluster_contrast(m1, pair["year"], uncertainty = "cluster_cr2"),
                                    uncertainty = "cluster_cr2")
    expect_match(r1$table$sentence, "^The median MIC in 2024 was [0-9.]+ times that in 2023 \\(95% CI [0-9.]+ to [0-9.]+\\)\\.$")
    # Two predictors held equal are joined in words.
    m2 <- fit_micsurv(bounds ~ year + laboratory + host, z, cluster = "laboratory")
    pair2 <- cbind(pair, host = factor("dog", levels(z$host)))
    r2 <- mic_identification_report(cluster_contrast(m2, pair2, uncertainty = "cluster_cr2"),
                                    uncertainty = "cluster_cr2")
    expect_match(r2$table$sentence, ", with laboratory and host held equal.", fixed = TRUE)
    # A contrast table without the short names is reported with the labels it has.
    plain <- list(table = data.frame(reference_label = "before", comparison_label = "after", ratio = 2,
        conf.low = 1.5, conf.high = 2.7, method = "cluster_cr2", status = "ok", reason = "", df = 8,
        conf.level = .95, stringsAsFactors = FALSE))
    rp <- mic_identification_report(plain)
    # It carries no readings, so the sentence says that they were not looked at.
    expect_equal(rp$table$sentence, paste("The median MIC in after was 2.00 times that in before (95% CI 1.50 to 2.70).",
                                          "Whether the plates reach both medians was not checked."))
})

test_that("the report states an upper limit, and no limit when the readings set none", {
    cc <- list(table = data.frame(reference_label = "2021", comparison_label = "2022", ratio = 120,
        conf.low = 3, conf.high = 4400, method = "cluster_cr2", status = "ok", reason = "", df = 8,
        conf.level = .95, stringsAsFactors = FALSE))
    limits <- function(lower, upper) mic_identification_report(cc, bounds = data.frame(target = "ratio", prob = .5,
                                                                                       lower = lower, upper = upper))
    up <- limits(0, .25)
    expect_equal(up$table$branch, 3L)
    expect_match(up$sentence, "^Among the isolates tested, the median MIC in 2022 was less than 0.25 times that in 2021;")
    expect_match(up$table$reason, "it is below 0.25, with no lower limit", fixed = TRUE)
    expect_match(limits(0, 1)$sentence, "in 2022 was lower than that in 2021;", fixed = TRUE)
    expect_match(limits(1, Inf)$sentence, "in 2022 was higher than that in 2021;", fixed = TRUE)
    expect_match(limits(8, Inf)$sentence, "in 2022 was more than 8 times that in 2021;", fixed = TRUE)
    # a limit that does not exclude a ratio of 1 leaves the direction open
    expect_match(limits(.5, Inf)$sentence,
                 "in 2022 was more than 0.5 times that in 2021, which leaves open in which of the two it was higher;", fixed = TRUE)
    expect_match(limits(0, 2)$sentence,
                 "in 2022 was less than 2 times that in 2021, which leaves open in which of the two it was higher;", fixed = TRUE)
    none <- limits(0, Inf)
    expect_equal(none$table$branch, 3L)
    expect_true(none$table$ratio_withheld)
    expect_equal(none$sentence, "These MICs do not show how many times the median MIC of 2022 differs from that of 2021.")
    expect_match(none$table$reason, "set no limit", fixed = TRUE)
    expect_match(none$table$decision, "mic_cutoff_scan()", fixed = TRUE)
    expect_output(print(none), "What to report: no ratio; compare the percentage of isolates")
    expect_output(print(none), "set no limit to the ratio of the two MIC50", fixed = TRUE)
})
