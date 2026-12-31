# A sentence for a report must hold for the MICs behind it: a limit is advised only where the MICs
# of the group give it too, and "between 0 and Inf" is said as what it is, no limit.

said <- function(x) gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))

dogs_of_one_lab <- function() {
    x <- read.csv(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv", package = "micsurv"),
                  colClasses = c(reading = "character", plate = "character"))
    d <- x[rep(seq_len(nrow(x)), x$n), ]
    d <- d[d$laboratory == "New York / NAHLN", ]
    d$year <- factor(d$year)
    d$bounds <- mic_to_interval(d$reading, panel = c(.25, .5, 4))
    d
}

test_that("a limit is advised only where the MICs of the group give it too", {
    d <- dogs_of_one_lab()
    fit <- fit_micsurv(bounds ~ year, d)
    p <- predict_mic_quantiles(fit, data.frame(year = factor(c("2019", "2020"))))
    # the model puts the MIC50 of 2020 above 4 mg/L, the isolates have an MIC50 of 0.5 mg/L
    expect_identical(p$tested_range, c("below", "above", "above", "above"))
    expect_identical(mic_quantile_bounds(d$bounds[d$year == "2020", ], .5)$mic, "0.5")
    expect_identical(p$report_as, c("<=0.25", ">4", NA, ">4"))
    text <- said(p)
    expect_match(text, "3 lie above the highest tested concentration, 4 mg/L. One lies below the lowest tested concentration, 0.25 mg/L: report <=0.25 mg/L.", fixed = TRUE)
    expect_match(text, "For 1 of them the MICs of the group give another value: report that one. mic_quantile_report() puts the values from the MICs beside them.", fixed = TRUE)
    expect_match(text, "2020 MIC50 [^ ]+ [^ ]+ to [^ ]+ not measured, MICs disagree")
    expect_match(text, "2020 MIC90 [^ ]+ [^ ]+ to [^ ]+ not measured, report >4")
    r <- mic_quantile_report(fit, data.frame(year = factor(c("2019", "2020"))))
    expect_identical(r$report_as, p$report_as)
    expect_no_match(said(r), "4 mg/L: report >4")
    # a group without isolates has no MICs to agree with
    w <- data.frame(mic = rep(c("<=1", "2", "2", "4", "4", "8", ">8"), 2), age = rep(1:2, each = 7))
    m <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4, 8)) ~ age, w)
    expect_true(is.na(predict_mic_quantiles(m, data.frame(age = 9), probs = .9)$report_as))
})

test_that("a difference between two groups of isolates is named as one of these isolates", {
    d <- dogs_of_one_lab()
    fit <- fit_micsurv(bounds ~ year, d)
    r <- mic_identification_report(fit, data.frame(year = factor(c("2019", "2020"))))
    expect_match(r$sentence, "^Among the isolates tested, the median MIC in 2020 was higher than that in 2019;")
    text <- said(r)
    expect_match(text, "The MICs alone place the ratio of the two MIC50 above 1. This holds for the isolates tested.", fixed = TRUE)
    expect_match(text, "mic_compare() tests whether the MICs of the two groups differ", fixed = TRUE)
    expect_no_match(text, "Inf")
    cc <- cluster_contrast(fit, data.frame(year = factor(c("2019", "2020"))))
    limits <- function(lower, upper) mic_identification_report(cc, bounds = data.frame(target = "ratio", prob = .5, lower = lower, upper = upper))
    value <- function(x) x$evidence$value[x$evidence$quantity == "bound from the MICs alone"]
    none <- limits(0, Inf)
    expect_match(said(none), "The MICs alone set no limit to the ratio of the two MIC50.", fixed = TRUE)
    expect_no_match(said(none), "Inf|This holds for the isolates tested")
    expect_identical(value(none), "no limit")
    expect_identical(value(limits(0, .25)), "below 0.25")
    expect_identical(value(limits(8, Inf)), "above 8")
    expect_identical(value(limits(.5, 2)), "0.5 to 2")
})

test_that("a group is not compared with itself", {
    d <- dogs_of_one_lab()
    expect_error(mic_quantile_bound_ci(d$bounds, group = d$year, reference = "2019", comparison = 2019, n_boot = 20L),
                 "two different groups")
})

test_that("two tested concentrations that count as one are named in plain words", {
    fit <- fit_micsurv(bounds ~ year, dogs_of_one_lab())
    expect_warning(o <- mic_ordinal_contrast(fit, "year"), "no isolates at one of the tested concentrations", fixed = TRUE)
    expect_match(said(o), "the calculation places no isolates at an MIC of 4 mg/L", fixed = TRUE)
})

test_that("a distance that the model cannot fix is not printed as Inf times", {
    m <- mic_tail_mixture(bounds ~ year, dogs_of_one_lab(), component = "shift")
    expect_false(is.finite(exp(abs(m$shift))))
    expect_match(said(m), "the distance between the groups in the model rests on the shape assumed for the model", fixed = TRUE)
    expect_no_match(said(m), "Inf")
})
