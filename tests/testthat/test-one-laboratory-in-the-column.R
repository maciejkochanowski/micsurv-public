# A laboratory that names itself in the laboratory column asks whether the MICs changed there.
# There is no second laboratory to compare it with, so its isolates are the units, as without
# the column, and the print says so.

one_lab <- function() {
    x <- read.csv(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv", package = "micsurv"),
                  colClasses = c(reading = "character", plate = "character"))
    x$year <- factor(x$year)
    d <- x[rep(seq_len(nrow(x)), x$n), names(x) != "n"]
    both <- table(d$laboratory, d$year)
    d <- d[d$laboratory == rownames(both)[which.max(pmin(both[, 1L], both[, 2L]))], ]
    d$laboratory <- as.character(d$laboratory)
    plates <- lapply(stats::setNames(nm = unique(d$plate)), function(s) as.numeric(strsplit(s, " ")[[1L]]))
    list(import = import_mic_table(d, plates, "reading", "plate", laboratory = "laboratory", default_unit = "mg/L"),
         plates = plates)
}
said <- function(x) gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
one <- "All isolates come from one laboratory, so isolates are the units and the result holds for it alone."
pair <- data.frame(year = factor(c("2019", "2020")))
sp <- "Staphylococcus pseudintermedius"
ab <- "erythromycin"

test_that("two groups of one laboratory are compared by their isolates", {
    z <- one_lab()$import$data
    named <- mic_compare(z, "year", laboratory = "laboratory", breakpoint = 4, seed = 1)
    plain <- mic_compare(z, "year", breakpoint = 4, seed = 1)
    expect_lt(named$scan$p_value, 1)
    expect_equal(named$scan$table, plain$scan$table)
    expect_identical(named$scan$p_value, plain$scan$p_value)
    expect_equal(named$scan$beyond, plain$scan$beyond)
    text <- said(named)
    expect_match(text, one, fixed = TRUE)
    expect_match(text, ", 1 laboratory", fixed = TRUE)
    expect_no_match(text, "1 laboratories|No laboratory is given|Name the laboratory|below 1")
    s <- mic_cutoff_scan(z$bounds, z$year, strata = z$laboratory, cluster = z$laboratory, margin = 1L, seed = 1)
    expect_identical(s$p_value, mic_cutoff_scan(z$bounds, z$year, margin = 1L, seed = 1)$p_value)
    expect_match(said(s), "All isolates come from one cluster, so isolates are the units", fixed = TRUE)
    expect_no_match(said(s), "1 strata|1 cluster cannot")
    # a name in place of the column is still an error
    expect_error(mic_cutoff_scan(z$bounds, z$year, cluster = "laboratory", seed = 1), "one nonmissing value per reading")
})

test_that("one laboratory among several stays a unit of its own", {
    z <- one_lab()$import$data
    n <- nrow(z)
    several <- z[rep(seq_len(n), 4L), ]
    several$laboratory <- rep(c("A", "B", "C", "A"), each = n)
    several$antibiotic <- rep(c("A", "A", "A", "B"), each = n)
    # the second antibiotic was tested in one of the three laboratories, and all its MICs of 2020 are above the plate
    high <- which(several$antibiotic == "B" & several$year == "2020")
    several$bounds$left[high] <- several$bounds$panel_max[high]
    several$bounds$right[high] <- Inf
    several$bounds$censoring[high] <- "right"
    k <- mic_compare(several, "year", drug = "A", antibiotic = "antibiotic", laboratory = "laboratory",
                     n_perm = 999L, seed = 1)
    expect_identical(k$others$p_value, 1)
    expect_no_match(said(k), "All isolates come from one")
    # and with one laboratory throughout its isolates are the units for both
    k <- mic_compare(several[several$laboratory == "A", ], "year", drug = "A", antibiotic = "antibiotic", laboratory = "laboratory",
                     n_perm = 999L, seed = 1)
    expect_lt(k$others$p_value, .01)
})

test_that("a series of one laboratory is judged by its isolates, one year of one laboratory is not", {
    z <- one_lab()$import$data
    z$year <- as.character(z$year)
    last <- which(z$year == "2020")
    series <- z[c(seq_len(nrow(z)), last), ]
    series$year[-seq_len(nrow(z))] <- "2021"
    named <- mic_series_scan(series$bounds, series$year, strata = series$laboratory, cluster = series$laboratory,
                             n_perm = 999L, seed = 2)
    plain <- mic_series_scan(series$bounds, series$year, n_perm = 999L, seed = 2)
    expect_equal(named$table, plain$table)
    expect_match(said(named), "All isolates come from one cluster, so isolates are the units", fixed = TRUE)
    expect_no_match(said(named), "within 1 strata")
    # a second laboratory in the last year only: the first two years still have one unit
    mixed <- series[c(seq_len(nrow(series)), which(series$year == "2021")), ]
    mixed$laboratory[-seq_len(nrow(series))] <- "B"
    two <- mic_series_scan(mixed$bounds, mixed$year, cluster = mixed$laboratory, n_perm = 999L, seed = 2)
    expect_identical(two$table$p_value[1L], 1)
    expect_no_match(said(two), "All isolates come from one")
})

test_that("the model gives the interval of isolates and says so", {
    z <- one_lab()$import$data
    fit <- fit_micsurv(bounds ~ year, z, cluster = "laboratory")
    plain <- fit_micsurv(bounds ~ year, z)
    same <- c("fold_change", "conf.low", "conf.high", "method", "status")
    expect_equal(as.data.frame(tidy_micsurv(fit))[same], as.data.frame(tidy_micsurv(plain))[same])
    expect_match(said(tidy_micsurv(fit)), one, fixed = TRUE)
    expect_match(said(summary(fit)), one, fixed = TRUE)
    k <- cluster_contrast(fit, pair)
    expect_identical(k$table$status, "ok")
    expect_equal(k$table$conf.low, cluster_contrast(plain, pair)$table$conf.low)
    expect_match(said(k), one, fixed = TRUE)
    r <- mic_identification_report(fit, pair)
    expect_equal(r$table$conf.high, mic_identification_report(plain, pair)$table$conf.high)
    expect_match(said(r), one, fixed = TRUE)
    m <- compare_micsurv_dist(bounds ~ year, z, pair, cluster = "laboratory")
    expect_true(all(is.finite(m$table$ratio_low)))
    expect_match(said(m), one, fixed = TRUE)
    o <- suppressWarnings(mic_ordinal_contrast(fit, "year"))
    expect_equal(o$table, suppressWarnings(mic_ordinal_contrast(plain, "year"))$table)
    expect_match(said(o), one, fixed = TRUE)
    q <- predict_mic_quantiles(fit, pair)
    expect_true(all(is.finite(q$conf.low)))
    # a method that counts laboratories cannot be had from one of them
    for (method in c("cluster_cr2", "cluster_sandwich"))
        expect_error(cluster_contrast(fit, pair, uncertainty = method), "at least two clusters")
    expect_error(mic_cluster_vcov(fit), "at least two clusters")
    expect_identical(tidy_micsurv(fit, uncertainty = "cluster_bootstrap")$status, "unreplicated")
})

test_that("the MIC50 of one laboratory has limits", {
    z <- one_lab()$import$data
    ci <- function(...) mic_quantile_bound_ci(z$bounds, group = z$year, reference = "2019", comparison = "2020",
                                              n_boot = 199L, seed = 1, ...)
    named <- ci(cluster = z$laboratory)
    expect_equal(named$table, ci()$table)
    expect_match(said(named), one, fixed = TRUE)
    expect_match(said(named), "199 random draws of the isolates", fixed = TRUE)
})

test_that("the reports of one laboratory have limits and keep their checks", {
    x <- one_lab()
    named <- mic_distribution_report(x$import, bounds ~ year, pair, sp, ab, cluster = "laboratory", single_pair = TRUE)
    plain <- mic_distribution_report(x$import, bounds ~ year, pair, sp, ab, single_pair = TRUE)
    limits <- c("ci_lower", "ci_upper")
    expect_equal(named$distribution$table[limits], plain$distribution$table[limits])
    expect_equal(named$aft$table[c("ratio", "conf.low", "conf.high")], plain$aft$table[c("ratio", "conf.low", "conf.high")])
    expect_match(said(named), one, fixed = TRUE)
    expect_null(named$design$cluster)
    k <- mic_distribution_contrast(x$import$data, "year", "2019", "2020", x$plates[[1L]], cluster = "laboratory")
    expect_true(all(k$table$ci_upper < 1))
    r <- mic_contrast_report(x$import, bounds ~ year, pair, sp, ab, cluster = "laboratory", single_pair = TRUE)
    expect_identical(r$table$status, "ok")
    expect_match(said(r), one, fixed = TRUE)
    expect_match(said(mic_panel_comparability(named)), "All isolates come from one laboratory.", fixed = TRUE)
    # the checks that need independent isolates run
    expect_s3_class(mic_panel_audit(r), "mic_panel_audit")
    expect_s3_class(mic_well_report(r), "mic_well_report")
    expect_s3_class(mic_order_index(r), "mic_order_index")
    expect_match(said(mic_shift_bounds(r)), one, fixed = TRUE)
    s <- mic_prediction_check(named, folds = 2L, repeats = 1L, seed = 1)
    expect_no_match(said(s), "were left out together")
    v <- mic_review(x$import, bounds ~ year, pair, sp, ab, cluster = "laboratory", single_pair = TRUE, B = 0L)
    expect_match(said(v), one, fixed = TRUE)
    t <- mic_trajectory(x$import, "year", c("2019", "2020"), sp, ab, cluster = "laboratory", single_pair = TRUE)
    expect_true(all(t$thresholds$ci_upper < 1))
    expect_match(said(t), one, fixed = TRUE)
})

test_that("the categories of one laboratory are checked with its isolates as units", {
    x <- one_lab()
    named <- mic_distribution_report(x$import, bounds ~ year, pair, sp, ab, cluster = "laboratory", aft = FALSE, single_pair = TRUE)
    plain <- mic_distribution_report(x$import, bounds ~ year, pair, sp, ab, aft = FALSE, single_pair = TRUE)
    k <- mic_category_check(named, 4, n_boot = 200L, n_perm = 999L, seed = 1)
    expect_equal(k$table, mic_category_check(plain, 4, n_boot = 200L, n_perm = 999L, seed = 1)$table)
    expect_lt(k$table$p_readings, 1)
    expect_lt(k$table$readings_low, k$table$readings_high)
    expect_match(said(k), one, fixed = TRUE)
    # the same when the column is named in the check itself
    direct <- mic_category_check(plain, 4, cluster = "laboratory", n_boot = 200L, n_perm = 999L, seed = 1)
    expect_equal(direct$table, k$table)
    expect_match(said(direct), one, fixed = TRUE)
})

test_that("without a laboratory the limits of the category check come from isolates", {
    x <- one_lab()
    x$import$data$isolate <- as.character(seq_len(nrow(x$import$data)))
    r <- mic_distribution_report(x$import, bounds ~ year, pair, sp, ab, aft = FALSE, single_pair = TRUE)
    k <- mic_category_check(r, 4, n_boot = 2000L, n_perm = 999L, seed = 1)
    # each isolate drawn as a unit of its own is the same thing
    each <- mic_category_check(r, 4, cluster = "isolate", n_boot = 2000L, n_perm = 999L, seed = 1)
    expect_equal(k$table$readings_low, each$table$readings_low, tolerance = .03)
    expect_equal(k$table$readings_high, each$table$readings_high, tolerance = .03)
    # the print names the draws where it shows limits
    d <- data.frame(year = rep(c("2019", "2020"), each = 40), reading = c(rep(c("1", "2", "4", "8"), 10), rep(c("4", "8", "16", "32"), 10)), panel = "P")
    r <- mic_distribution_report(import_mic_table(d, list(P = 2^(0:5)), "reading", "panel", default_unit = "mg/L"),
                                 bounds ~ year, pair, "A", "B", aft = FALSE, single_pair = TRUE)
    text <- said(mic_category_check(r, 4, n_boot = 200L, n_perm = 999L, seed = 1))
    expect_match(text, "Every isolate counts as independent. The limits come from 200 draws of the isolates.", fixed = TRUE)
})

test_that("an isolate tested twice needs its own unit", {
    d <- data.frame(isolate = rep(sprintf("i%02d", 1:24), 2), panel = rep(c("one", "two"), each = 24),
                    reading = c(rep(c("1", "2", "4"), 8), rep(c("2", "4", "8"), 8)), laboratory = "L")
    x <- import_mic_table(d, list(one = 2^(-1:4), two = 2^(-1:4)), "reading", "panel", isolate_id = "isolate",
                          repeat_within = "panel", laboratory = "laboratory", default_unit = "mg/L")
    r <- mic_distribution_report(x, bounds ~ panel, data.frame(panel = c("one", "two")), sp, ab, cluster = "laboratory",
                                 aft = FALSE, single_pair = TRUE)
    expect_equal(range(r$distribution$table$ci_lower), c(-1, -1))
    expect_match(said(r), "All isolates have one value of the column laboratory, the independent unit", fixed = TRUE)
})
