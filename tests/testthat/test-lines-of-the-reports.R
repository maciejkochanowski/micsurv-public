# The erythromycin MICs of the dogs, 2019 and 2020, printed on lines of 78 characters

dogs <- local({
    x <- utils::read.csv(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv", package = "micsurv"),
                         colClasses = c(reading = "character", plate = "character"))
    x$year <- factor(x$year); x$laboratory <- factor(x$laboratory, unique(x$laboratory))
    d <- x[rep(seq_len(nrow(x)), x$n), names(x) != "n"]
    plates <- lapply(stats::setNames(nm = unique(d$plate)), function(s) as.numeric(strsplit(s, " ")[[1]]))
    import_mic_table(d, plates, value = "reading", panel = "plate", laboratory = "laboratory", default_unit = "mg/L")
})
pair <- data.frame(year = factor(c("2019", "2020")), laboratory = dogs$data$laboratory[1])
fit <- fit_micsurv(bounds ~ year + laboratory, dogs$data, cluster = "laboratory")
lines_of <- function(x) {
    old <- options(width = 78L); on.exit(options(old))
    utils::capture.output(print(x))
}

test_that("the report of the ratio keeps to the line and counts laboratories, not levels", {
    out <- lines_of(mic_identification_report(fit, pair, group = "year", uncertainty = "cluster_cr2"))
    expect_true(all(nchar(out) <= 78L))
    said <- paste(trimws(out), collapse = " ")
    expect_match(said, paste("Why: With each laboratory taken separately, both MIC50 lie on the plate in only 8 of 38,",
                             "which hold 16.7% of the isolates."), fixed = TRUE)
    expect_false(grepl("levels", said, fixed = TRUE))
    # quantity, value and source of the evidence stand on one line
    expect_true(any(grepl("MIC50 on the plate within laboratory +16.7% of isolates +mic_quantile_bounds\\(\\)", out)))
})

test_that("a factor with two columns held equal is named by both", {
    expect_equal(micsurv:::each_held("laboratory"), "each laboratory")
    expect_equal(micsurv:::each_held(c("host", "state")), "each combination of host and state")
})

test_that("the scan and the isolates needed keep to the line", {
    scan <- mic_cutoff_scan(dogs$data$bounds, dogs$data$year, breakpoint = 4, strata = dogs$data$laboratory,
                            n_perm = 999L, seed = 1)
    expect_true(all(nchar(lines_of(scan)) <= 78L))
    dist <- mic_distribution_report(dogs, bounds ~ year + laboratory, pair, "Staphylococcus pseudintermedius", "erythromycin",
                                    strata = "laboratory", aft = FALSE, organism_col = "organism", antibiotic_col = "antibiotic")
    check <- mic_category_check(dist, list("S or R at 4 mg/L" = 4), n_boot = 0L, n_perm = 999L, seed = 1)
    out <- lines_of(mic_information_ladder(fit, pair, check, uncertainty = "model"))
    expect_true(all(nchar(out) <= 78L))
    # each record has its three numbers on its own line
    expect_true(any(grepl("^ *MIC on these plates +[0-9]+% +[0-9]+% +[0-9,]+ \\(", out)))
    expect_true(any(grepl("^ *categories S or R at 4 mg/L +[0-9]+% +[0-9]+% +none suffices \\(", out)))
})
