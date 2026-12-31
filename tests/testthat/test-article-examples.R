article_counts <- function(file) {
    x <- utils::read.csv(system.file("extdata", file, package = "micsurv", mustWork = TRUE),
                         colClasses = c(reading = "character", plate = "character"))
    x$year <- factor(x$year)
    if (!is.null(x$laboratory)) x$laboratory <- factor(x$laboratory, unique(x$laboratory))
    x
}
article_isolates <- function(x) x[rep(seq_len(nrow(x)), x$n), names(x) != "n"]
article_plates <- function(d) lapply(stats::setNames(nm = unique(d$plate)),
                                     function(s) as.numeric(strsplit(s, " ")[[1]]))
article_import <- function(d) suppressWarnings(suppressMessages(
    import_mic_table(d, article_plates(d), value = "reading", panel = "plate", default_unit = "mg/L")))

test_that("the count tables of the article hold the stated isolates, laboratories and plates", {
    pigs <- article_counts("narms_efaecalis_pigs_tetracycline_2017_2019.csv")
    expect_equal(as.integer(tapply(pigs$n, pigs$year, sum)), c(306L, 320L, 321L))
    expect_identical(unique(pigs$plate), "1 2 4 8 16 32")
    ery <- article_counts("fda_dogs_spseud_erythromycin_2019_2020.csv")
    expect_equal(c(sum(ery$n), nlevels(ery$laboratory), length(unique(ery$plate))), c(2941, 38, 8))
    expect_equal(as.integer(tapply(ery$n, ery$year, sum)), c(1462L, 1479L))
    cef <- article_counts("fda_dogs_spseud_cefovecin_2023_2024.csv")
    expect_equal(c(sum(cef$n), nlevels(cef$laboratory), length(unique(cef$plate))), c(3769, 40, 11))
    expect_equal(as.integer(tapply(cef$n, cef$year, sum)), c(1986L, 1783L))
    for (x in list(pigs, ery, cef)) {
        expect_false(anyDuplicated(x[names(x) != "n"]) > 0)
        expect_true(all(x$n >= 1L))
    }
})

test_that("tetracycline in pigs: both medians beyond the plate and the shares above 32 mg/L", {
    pigs <- article_isolates(article_counts("narms_efaecalis_pigs_tetracycline_2017_2019.csv"))
    d <- droplevels(pigs[pigs$year %in% c("2017", "2018"), ])
    tab <- article_import(d)
    expect_equal(nrow(tab$problems), 0)
    b <- mic_quantile_bounds(tab$data$bounds[tab$data$year == "2018", ], 0.5)
    expect_equal(c(b$lower, b$upper), c(32, Inf))
    s <- mic_cutoff_scan(tab$data$bounds, tab$data$year, n_perm = 999L, seed = 1L)
    top <- s$table[s$table$cutoff == 32, ]
    expect_equal(round(100 * c(top$above_reference, top$above_comparison), 1), c(70.6, 81.6))
    expect_equal(s$cutoff, 32)
    d <- droplevels(pigs[pigs$year %in% c("2018", "2019"), ])
    s <- mic_cutoff_scan(article_import(d)$data$bounds, d$year, n_perm = 999L, seed = 1L)
    expect_equal(round(100 * s$table$above_comparison[s$table$cutoff == 32], 1), 64.2)
})

test_that("erythromycin in dogs: the change lies at 0.25 mg/L and not at the boundary of the categories", {
    d <- article_isolates(article_counts("fda_dogs_spseud_erythromycin_2019_2020.csv"))
    tab <- article_import(d)
    expect_equal(nrow(tab$problems), 0)
    s <- mic_cutoff_scan(tab$data$bounds, tab$data$year, breakpoint = 4, strata = tab$data$laboratory,
                         n_perm = 999L, seed = 1L)
    expect_equal(s$cutoff, 0.25)
    expect_true(s$differ)
    top <- s$table[s$table$cutoff == 0.25, ]
    expect_equal(round(100 * c(top$above_reference, top$above_comparison), 1), c(52.9, 60.1))
    expect_equal(c(top$isolates, top$strata), c(2662, 34))
    bp <- s$table[s$table$cutoff == 4, ]
    expect_equal(round(100 * c(bp$above_reference, bp$above_comparison), 1), c(40.6, 39.0))
    expect_equal(c(bp$isolates, bp$strata), c(2941, 38))
    expect_gt(bp$p_single, 0.4)
})

test_that("cefovecin in dogs: the ratio and its two intervals", {
    d <- article_isolates(article_counts("fda_dogs_spseud_cefovecin_2023_2024.csv"))
    tab <- article_import(d)
    fit <- suppressWarnings(fit_micsurv(bounds ~ year + laboratory, tab$data, cluster = "laboratory"))
    pair <- data.frame(year = factor(levels(d$year), levels(d$year)),
                       laboratory = factor(levels(d$laboratory)[1], levels(d$laboratory)))
    ci <- suppressWarnings(cluster_contrast(fit, pair, group = "year",
                                            uncertainty = c("model", "cluster_cr2")))$table
    model <- ci[ci$method == "model", ]; cr2 <- ci[ci$method == "cluster_cr2", ]
    expect_equal(signif(c(model$ratio, model$conf.low, model$conf.high), 3), c(1.21, 1.03, 1.43))
    expect_equal(signif(c(cr2$conf.low, cr2$conf.high, cr2$df), 3), c(0.954, 1.54, 26.1))
    expect_equal(cr2$n_clusters, 40)
})

test_that("the report printed in the article is the output of its two calls", {
    d <- article_isolates(article_counts("fda_dogs_spseud_erythromycin_2019_2020.csv"))
    tab <- suppressWarnings(suppressMessages(import_mic_table(d, article_plates(d), value = "reading", panel = "plate",
                                                              laboratory = "laboratory", default_unit = "mg/L")))
    x <- mic_compare(tab$data, "year", laboratory = "laboratory", breakpoint = 4, seed = 1)
    old_width <- options(width = 80L)
    on.exit(options(old_width), add = TRUE)
    said <- gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
    for (part in c("2020 (1479 isolates) versus 2019 (1462 isolates), 38 laboratories",
                   "60.1% and 52.9% of the isolates have an MIC above 0.25 mg/L (p = 0.021 over 5 concentrations, 9999 permutations, variance between 38 laboratories)",
                   "This comparison rests on 34 of the 38 laboratories (2662 of the 2941 isolates)",
                   "The difference is not shown to be larger than a shift of every MIC by one twofold dilution",
                   "At the breakpoint of 4 mg/L alone, 39.0% and 40.6% of the isolates have a higher MIC: no difference is shown (p = 0.5351).",
                   "No results of a control strain were given, so a shift of the test itself is not excluded."))
        expect_true(grepl(part, said, fixed = TRUE), info = part)
})
