# What a reader sees of a fitted ratio of MICs, on the package's own data: whether the
# plate fixes it, an interval that counts laboratories by default, and words that need
# no statistics.
pigs <- function(import = FALSE) {
    d <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    d <- d[d$year != 2019, ]
    d$year <- factor(d$year)
    d$plate <- "P"
    if (import) return(import_mic_table(d, list(P = 2^(0:5)), "reading", "plate", default_unit = "mg/L", count = "n"))
    d$bounds <- mic_to_interval(d$reading, panel = 2^(0:5))
    d
}
pig_years <- data.frame(year = factor(c("2017", "2018")))
dogs <- function() {
    d <- utils::read.csv(system.file("extdata", "fda_dogs_spseud_cefovecin_2023_2024.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    plates <- unique(d$plate)
    panels <- stats::setNames(lapply(strsplit(plates, " "), as.numeric), paste0("P", seq_along(plates)))
    d$p <- names(panels)[match(d$plate, plates)]
    d$year <- factor(d$year)
    import_mic_table(d, panels, "reading", "p", default_unit = "mg/L", count = "n", laboratory = "laboratory")
}
dog_years <- data.frame(year = factor(c("2023", "2024")))
shown <- function(x) gsub("\\s+", " ", paste(capture.output(print(x)), collapse = " "))
not_fixed <- "The plates do not reach the MIC50 of both groups, so this figure rests on the shape assumed"
jargon <- "AFT|Turnbull|[Ww]ald|slack|certificate|identification set|estimand|native|quantile|[Cc]luster(s|ed)?\\b(?!_)"
plain <- function(text) expect_no_match(gsub("cluster_[a-z_0-9]+|mic_[a-z_]+\\(\\)", "", text), jargon, perl = TRUE)

test_that("a ratio that the plate does not fix says so in every table and print", {
    d <- pigs()
    m <- fit_micsurv(bounds ~ year, d, count = n)
    effects <- tidy_micsurv(m)
    cc <- cluster_contrast(m, pig_years)
    cmp <- compare_micsurv_dist(bounds ~ year, d, pig_years, count = n)
    expect_equal(effects$fold_change, 119.7123, tolerance = 1e-5)
    for (t in list(effects, cc$table, cmp$table)) {
        expect_true(all(!is.na(t$fixed_by_plate) & !t$fixed_by_plate))
        expect_match(t$plate_note, not_fixed, fixed = TRUE)
        expect_true(all(t$status == "ok" | t$ratio_status == "ok"))
    }
    s <- mic_scale_sensitivity(m, profiles = pig_years)
    expect_false(any(s$table$fixed_by_plate, na.rm = TRUE))
    for (x in list(m, summary(m), effects, cc, cmp, s)) expect_match(shown(x), not_fixed, fixed = TRUE)
    for (x in list(m, summary(m), effects, cc, cmp, s)) plain(shown(x))
})

test_that("the column of a coefficient follows the rule of mic_identification_report()", {
    d <- dogs()$data
    m <- fit_micsurv(bounds ~ year + laboratory, d, count = n)
    effects <- tidy_micsurv(m)
    lab <- sort(unique(d$laboratory))
    pairs <- c(list(data.frame(year = factor(c("2023", "2024")), laboratory = lab[1L])),
               lapply(lab[-1L], function(l) data.frame(year = factor("2023", levels = c("2023", "2024")),
                                                       laboratory = c(lab[1L], l))))
    expect_equal(effects$term, c("year2024", paste0("laboratory", lab[-1L])))
    direct <- vapply(pairs, function(p) {
        found <- identification_auto_bounds(m, p, 1:2)
        if (is.null(found$table)) NA else is.null(plate_ratio_note(found))
    }, logical(1))
    expect_identical(effects$fixed_by_plate, direct)
    expect_true(any(direct) && any(!direct))
    expect_identical(cluster_contrast(m, pairs[[1L]])$table$fixed_by_plate, direct[1L])
    # one row per isolate gives the same column as the counts
    long <- d[rep(seq_len(nrow(d)), d$n), ]
    expect_identical(tidy_micsurv(fit_micsurv(bounds ~ year + laboratory, long))$fixed_by_plate, direct)
})

test_that("a coefficient without two groups to look at is left open", {
    d <- dogs()$data
    d$when <- as.numeric(as.character(d$year))
    d$age <- rep(c(1, 4, 9), length.out = nrow(d))
    m <- fit_micsurv(bounds ~ when * age, d, count = n)
    expect_true(all(is.na(tidy_micsurv(m)$fixed_by_plate)))
    m <- fit_micsurv(bounds ~ when + age, d, count = n)
    # a number with two values one apart is a pair of groups, a trend is not
    expect_identical(is.na(tidy_micsurv(m)$fixed_by_plate), c(FALSE, TRUE))
    m <- fit_micsurv(bounds ~ year, d, count = n, na.action = stats::na.omit)
    m$raw_predictors <- NULL
    m$plate_check <- NULL
    expect_true(is.na(tidy_micsurv(m)$fixed_by_plate))
    contrasts(d$year) <- stats::contr.sum(2)
    expect_true(is.na(tidy_micsurv(fit_micsurv(bounds ~ year, d, count = n))$fixed_by_plate))
})

test_that("a laboratory column gives an interval with laboratories as units by default", {
    x <- dogs()
    d <- x$data
    m <- fit_micsurv(bounds ~ year, d, count = n, cluster = laboratory)
    limits <- c(0.9513513, 1.569615)
    same <- function(low, high) expect_equal(c(low, high), limits, tolerance = 1e-6)
    effects <- tidy_micsurv(m)
    expect_identical(effects$method, "cluster_cr2")
    expect_identical(effects, tidy_micsurv(m, uncertainty = "cluster_cr2"))
    same(effects$conf.low, effects$conf.high)
    cc <- cluster_contrast(m, dog_years)
    expect_equal(cc$table, cluster_contrast(m, dog_years, uncertainty = "cluster_cr2")$table)
    same(cc$table$conf.low, cc$table$conf.high)
    cmp <- compare_micsurv_dist(bounds ~ year, d, dog_years, count = n, cluster = laboratory)
    row <- cmp$table[cmp$table$family == "loglogistic", ]
    expect_true(all(cmp$table$ratio_method == "cluster_cr2" & cmp$table$MIC50_method == "cluster_cr2"))
    same(row$ratio_low[1L], row$ratio_high[1L])
    expect_true(all(is.finite(row$MIC50_low) & is.finite(row$MIC90_high)))
    s <- summary(m, correlation = TRUE)
    expect_equal(s$effects, effects)
    expect_equal(sqrt(s$var["year2024", "year2024"]), effects$std.error)
    expect_equal(dim(s$correlation), c(3L, 3L))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    forest <- plot_micsurv(m, "forest")
    same(forest$conf.low, forest$conf.high)
    expect_true(all(is.finite(plot_micsurv(m, "quantiles", dog_years)$conf.low)))
    r <- mic_contrast_report(x, bounds ~ year, dog_years, "Staphylococcus pseudintermedius", "cefovecin",
                             cluster = "laboratory", single_pair = TRUE)
    e <- mic_contrast_report(x, bounds ~ year, dog_years, "Staphylococcus pseudintermedius", "cefovecin",
                             cluster = "laboratory", single_pair = TRUE,
                             uncertainty = c("cluster_cr2", "cluster_jackknife_t"))
    expect_identical(r$table$method, "cluster_cr2")
    same(r$table$conf.low, r$table$conf.high)
    same(e$table$conf.low[1L], e$table$conf.high[1L])
    direct <- mic_quantile_report(m, dog_years, uncertainty = "cluster_cr2")
    expect_equal(r$quantiles$conf.low, direct$conf.low)
    expect_equal(e$quantiles[e$quantiles$method == "cluster_cr2", "conf.high"], direct$conf.high)
    text <- shown(cc)
    expect_match(text, "For year 2024 the MICs are 1.22 times those for year 2023 (95% interval 0.951 to 1.57)", fixed = TRUE)
    expect_match(text, "+0.29 (-0.07 to +0.65)", fixed = TRUE)
    expect_match(text, "each laboratory as one unit: 40 in all", fixed = TRUE)
    for (x in list(m, s, effects, cc, cmp, r)) plain(shown(x))
    for (x in list(m, effects, cc, cmp, r)) expect_match(shown(x), "each laboratory as one unit", fixed = TRUE)
    # a vector of identifiers has no name to print, and a selection of rows keeps its sentence
    id <- as.vector(d$laboratory)
    nameless <- fit_micsurv(bounds ~ year, d, count = n, cluster = as.vector(id))
    for (x in list(nameless, subset(effects, conf.level == .95)))
        expect_match(shown(x), "The interval counts each laboratory( \\(or other unit\\))? as one unit: 40 in all")
})

test_that("an explicit method and resampling keep their answer, a single laboratory counts its isolates", {
    d <- dogs()$data
    m <- fit_micsurv(bounds ~ year, d, count = n, cluster = laboratory)
    old <- tidy_micsurv(m, uncertainty = "cluster_bootstrap")
    expect_identical(old$status, "too_few_refits")
    expect_true(is.na(old$conf.low))
    expect_identical(cluster_contrast(m, dog_years, uncertainty = "cluster_bootstrap")$table$status, "too_few_refits")
    b <- suppressWarnings(fit_micsurv(bounds ~ year, d, count = n, cluster = laboratory, n_boot = 20, seed = 3))
    expect_identical(tidy_micsurv(b)$method, "cluster_bootstrap")
    expect_identical(cluster_contrast(b, dog_years)$table$method, "cluster_bootstrap")
    d$one <- "a"
    single <- fit_micsurv(bounds ~ year, d, count = n, cluster = one)
    plain <- fit_micsurv(bounds ~ year, d, count = n)
    limits <- c("conf.low", "conf.high", "method", "status")
    expect_equal(as.data.frame(tidy_micsurv(single))[limits], as.data.frame(tidy_micsurv(plain))[limits])
    expect_equal(cluster_contrast(single, dog_years)$table[limits], cluster_contrast(plain, dog_years)$table[limits])
    expect_identical(cluster_contrast(single, dog_years, uncertainty = "cluster_bootstrap")$table$status, "unreplicated")
    x <- dogs()
    x$data$one <- "a"
    r <- mic_contrast_report(x, bounds ~ year, dog_years, "Staphylococcus pseudintermedius", "cefovecin",
                             cluster = "one", single_pair = TRUE)
    expect_identical(r$table$status, "ok")
    expect_match(shown(r), "so isolates are the units and the result holds for it alone", fixed = TRUE)
    expect_error(mic_contrast_report(x, bounds ~ year, dog_years, "Staphylococcus pseudintermedius", "cefovecin",
                             cluster = "laboratory", single_pair = TRUE, uncertainty = "cluster_bootstrap"), "n_boot")
})

test_that("laboratories with identical MICs give no interval by any laboratory method", {
    d <- expand.grid(mic = c("1", "2", "4", "8"), group = c("A", "B"), lab = 1:6)
    d$n <- ifelse(d$group == "A", c(4, 3, 2, 1), c(1, 2, 3, 4))
    d$bounds <- mic_to_interval(as.character(d$mic), panel = 2^(0:4))
    m <- fit_micsurv(bounds ~ group, d, count = n, cluster = lab)
    t <- cluster_contrast(m, data.frame(group = c("A", "B")),
        uncertainty = c("cluster_sandwich", "cluster_cr2", "cluster_jackknife_t"))$table
    expect_identical(t$status, rep("degenerate_draws", 3L))
    expect_true(all(is.na(t$conf.low) & is.na(t$conf.high) & is.na(t$std.error)))
    expect_match(t$reason, "identical")
    for (u in c("cluster_sandwich", "cluster_cr2"))
        expect_identical(tidy_micsurv(m, uncertainty = u)$status, "degenerate_draws")
})

test_that("the print of a fit counts isolates and gives ratios of MICs", {
    d <- pigs()
    m <- fit_micsurv(bounds ~ year, d, count = n)
    text <- shown(m)
    expect_match(text, "626 isolates", fixed = TRUE)
    expect_match(text, "119.7", fixed = TRUE)
    expect_no_match(text, "n= ?7\\b")
    expect_match(text, "Ratios of MICs", fixed = TRUE)
    out <- NULL
    capture.output(out <- withVisible(print(m)))
    expect_false(out$visible)
    expect_identical(out$value, m)
    expect_match(shown(summary(m)), "626 isolates", fixed = TRUE)
})

test_that("the new classes stay lists and data frames", {
    d <- pigs()
    m <- fit_micsurv(bounds ~ year, d, count = n)
    cc <- cluster_contrast(m, pig_years)
    expect_true(is.list(cc) && inherits(cc, "list"))
    expect_true(all(c("table", "deletions", "influence", "failures", "plate_bounds") %in% names(cc)))
    expect_s3_class(cc[["table"]], "data.frame")
    effects <- tidy_micsurv(m)
    expect_true(is.data.frame(effects))
    expect_match(shown(effects[c("term", "fold_change")]), "term fold_change", fixed = TRUE)
    expect_s3_class(rbind(effects, effects), "data.frame")
    expect_equal(nrow(rbind(effects, effects)), 2L)
})

test_that("the fit table prints the isolates observed and expected at each MIC", {
    m <- fit_micsurv(bounds ~ year, pigs(), count = n)
    f <- mic_fit_table(m)
    text <- capture.output(print(f))
    for (i in seq_len(nrow(f$table)))
        expect_true(any(grepl(f$table$reading[i], text, fixed = TRUE) &
                        grepl(paste0("\\b", f$table$observed[i], "\\b"), text) &
                        grepl(sprintf("%.1f", f$table$expected[i]), text, fixed = TRUE)))
    expect_match(shown(f), "The model does not reproduce the MICs", fixed = TRUE)
    plain(shown(f))
    fair <- expand.grid(mic = c("1", "2", "4", "8", "16"), group = c("A", "B"))
    fair$n <- c(10, 25, 25, 10, 3, 4, 14, 27, 20, 8)
    fair$bounds <- mic_to_interval(as.character(fair$mic), panel = 2^(0:4))
    good <- mic_fit_table(fit_micsurv(bounds ~ group, fair, count = n))
    expect_match(shown(good), "The model reproduces the MICs", fixed = TRUE)
})

test_that("the two-group check says in words what its p value means", {
    r <- mic_contrast_report(pigs(TRUE), bounds ~ year, pig_years, "Enterococcus faecalis", "tetracycline",
                             single_pair = TRUE)
    b <- mic_panel_bootstrap(r, B = 199L, seed = 1L)
    expect_equal(b$p.warning, .01)
    text <- shown(b)
    expect_match(text, "The model with one shift between the groups does not describe these MICs", fixed = TRUE)
    expect_match(text, "Do not report the one ratio of MICs", fixed = TRUE)
    b$p.warning <- b$p.joint <- .4
    b$alert <- FALSE
    expect_match(shown(b), "does not show that one shift describes them", fixed = TRUE)
    expect_no_match(shown(b), "Do not report", fixed = TRUE)
    plain(text)
})

test_that("the comparison without an assumed shape opens in plain words and prints its warning", {
    m <- fit_micsurv(bounds ~ year, pigs(), count = n)
    o <- suppressWarnings(mic_ordinal_contrast(m, "year"))
    text <- shown(o)
    expect_match(text, "^The odds that an MIC lies above a tested concentration are 1.74 times as high for year 2018 as for year 2017")
    expect_true(o$boundary)
    expect_match(text, "Caution", fixed = TRUE)
    expect_equal(o$table$odds_ratio, c(1.714533, 1.736036), tolerance = 1e-6)
    plain(text)
})

test_that("the contrast report opens with the ratio and prints a median outside the tested range", {
    r <- mic_contrast_report(pigs(TRUE), bounds ~ year, pig_years, "Enterococcus faecalis", "tetracycline",
                             single_pair = TRUE)
    expect_match(r$publication$limitation, "model median outside tested panel spans", fixed = TRUE)
    first <- gsub("\\s+", " ", paste(capture.output(print(r))[1:6], collapse = " "))
    expect_match(first, "For year 2018 the MICs are 119.7 times those for year 2017", fixed = TRUE)
    expect_match(first, not_fixed, fixed = TRUE)
    expect_match(shown(r), "MIC50 calculated by the model lies outside the tested range", fixed = TRUE)
    plain(shown(r))
})

test_that("plots keep their row labels on the page and name both kinds of percentages", {
    d <- dogs()$data
    d$source_of_the_isolates_as_recorded <- factor(rep(c("skin and soft tissue", "urinary tract, second visit"),
                                                       length.out = nrow(d)))
    m <- fit_micsurv(bounds ~ year + source_of_the_isolates_as_recorded, d, count = n)
    draw <- function(...) {
        path <- tempfile(fileext = ".pdf")
        on.exit(unlink(path))
        grDevices::pdf(path, width = 7, height = 5, compress = FALSE, useKerning = FALSE)
        before <- graphics::par("mar")
        plot_micsurv(m, ...)
        after <- graphics::par("mar")
        grDevices::dev.off()
        expect_equal(after, before)
        page <- grep("T[jJ]", readLines(path, warn = FALSE), value = TRUE)
        place <- regmatches(page, regexec("([-0-9.]+) ([-0-9.]+) Tm \\((.*)\\) Tj", page))
        place <- place[lengths(place) == 4L]
        data.frame(x = as.numeric(vapply(place, `[`, "", 2L)), text = vapply(place, `[`, "", 4L))
    }
    forest <- draw("forest")
    expect_true(any(grepl("urinary tract, second visit", forest$text, fixed = TRUE)))
    expect_true(all(forest$x >= 0))
    expect_true(all(draw("quantiles", newdata = data.frame(year = "2024",
        source_of_the_isolates_as_recorded = "urinary tract, second visit"))$x >= 0))
    check <- draw("turnbull_check", by = "year")
    expect_true(any(grepl("from the MICs", check$text)))
    expect_true(any(grepl("calculated by the model", check$text)))
    expect_no_match(c(forest$text, check$text), "AFT|Turnbull|Wald")
})

test_that("the help page of mic_cluster_vcov() shows laboratories that differ", {
    page <- tools::Rd_db("micsurv")[["mic_cluster_vcov.Rd"]]
    code <- tempfile(fileext = ".R")
    on.exit(unlink(code))
    tools::Rd2ex(page, code)
    env <- new.env(parent = globalenv())
    capture.output(sys.source(code, env, chdir = FALSE))
    matrices <- Filter(is.matrix, as.list(env))
    expect_true(length(matrices) >= 1L)
    for (v in matrices) expect_gt(min(diag(v)), 1e-6)
})

test_that("a missing optional package is named with a way that needs none", {
    skip_if(requireNamespace("ctqr", quietly = TRUE) && requireNamespace("pch", quietly = TRUE))
    r <- mic_contrast_report(pigs(TRUE), bounds ~ year, pig_years, "Enterococcus faecalis", "tetracycline",
                             single_pair = TRUE)
    expect_error(mic_median_sensitivity(r, seq(-1, 6)), "mic_quantile_bound_ci()", fixed = TRUE)
})
