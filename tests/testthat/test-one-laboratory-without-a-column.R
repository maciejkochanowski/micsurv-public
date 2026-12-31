# A laboratory that works alone has no column of laboratories; the report must answer all the same.

pigs <- local({
    x <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv", package = "micsurv"),
                         colClasses = c(reading = "character"))
    d <- x[rep(seq_len(nrow(x)), x$n), c("year", "reading")]
    d <- d[d$year %in% 2017:2018, ]
    d$year <- factor(d$year)
    d$bounds <- mic_to_interval(d$reading, panel = 2^(0:5))
    d
})
years <- data.frame(year = factor(c("2017", "2018")))
same <- function(a, b) expect_equal(a$table, b$table)

test_that("without laboratories the report uses the isolates and sets no limit that is not there", {
    m <- fit_micsurv(bounds ~ year, pigs)
    r <- mic_identification_report(m, years, group = "year")
    same(r, mic_identification_report(m, years, group = "year", uncertainty = "model"))
    expect_equal(r$table$contrast_status, "ok")
    expect_match(r$table$decision, "Report no ratio; compare the percentage of isolates", fixed = TRUE)
    expect_equal(r$table$reason, paste("The MICs set no limit to the ratio of the MIC50, neither above nor below.",
                                       "A single fitted figure would rest on the shape assumed there."))
    # a method that needs laboratories, named by the user: the reason in plain words, and no limit announced
    asked <- mic_identification_report(m, years, group = "year", uncertainty = "cluster_cr2")
    expect_match(asked$table$decision, "Report no ratio", fixed = TRUE)
    expect_equal(asked$table$reason, paste("The comparison cannot be estimated from these MICs: the model was fitted",
                                           "without a column of laboratories or other units."))
})

on_plate <- local({
    d <- data.frame(arm = rep(c("a", "b"), each = 60),
                    mic = c(rep(c("<=0.5", "1", "2", "4"), c(10, 30, 15, 5)), rep(c("<=0.5", "1", "2", "4", ">4"), c(4, 14, 24, 14, 4))),
                    site = rep(letters[1:12], 10))
    d$bounds <- mic_to_interval(d$mic, panel = c(.5, 1, 2, 4))
    d
})
arms <- data.frame(arm = c("a", "b"))

test_that("without laboratories a ratio that the plate fixes is reported with its interval", {
    r <- mic_identification_report(fit_micsurv(bounds ~ arm, on_plate), arms)
    expect_lt(r$table$branch, 3L)
    expect_true(is.finite(r$table$ratio) && is.finite(r$table$conf.low) && is.finite(r$table$conf.high))
    expect_match(r$table$sentence, "^The median MIC in .* was [0-9.]+ times that in .* \\(95% CI ")
})

test_that("with laboratories the laboratory stays the unit", {
    m <- fit_micsurv(bounds ~ arm, on_plate, cluster = site, n_boot = 0L)
    r <- mic_identification_report(m, arms)
    expect_equal(r$table$method, "cluster_cr2")
    same(r, mic_identification_report(m, arms, uncertainty = "cluster_cr2"))
    # a contrast that was calculated before
    same(mic_identification_report(cluster_contrast(m, arms, uncertainty = "cluster_cr2")), r)
    plain <- fit_micsurv(bounds ~ arm, on_plate)
    same(mic_identification_report(cluster_contrast(plain, arms)), mic_identification_report(plain, arms))
})

test_that("the isolates needed do not ask for laboratories either", {
    x <- import_mic_table(transform(on_plate[c("arm", "mic")], plate = "P", organism = "O", antibiotic = "A"),
                          list(P = c(.5, 1, 2, 4)), "mic", "plate", default_unit = "mg/L")
    r <- mic_distribution_report(x, bounds ~ arm, arms, "O", "A", organism_col = "organism", antibiotic_col = "antibiotic")
    check <- mic_category_check(r, list("S<=2, R>2" = 2), n_boot = 0L, n_perm = 999L, seed = 1)
    m <- fit_micsurv(bounds ~ arm, x$data)
    same(mic_information_ladder(m, arms, check), mic_information_ladder(m, arms, check, uncertainty = "model"))
})
