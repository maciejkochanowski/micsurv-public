fit_table_data <- function() {
    data.frame(arm = rep(c("early", "late"), each = 60),
        mic = c(rep(c("<=1", "2", "4", ">4"), c(30, 20, 7, 3)),
                rep(c("<=1", "2", "4", ">4"), c(10, 20, 20, 10))),
        stringsAsFactors = FALSE)
}

test_that("observed counts are the readings and expected counts are a distribution", {
    d <- fit_table_data()
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d)
    out <- mic_fit_table(fit, by = "arm")
    expect_s3_class(out, "mic_fit_table")
    expect_identical(sum(out$table$observed), 120)
    counts <- out$table[out$table$group == "late", ]
    expect_identical(counts$observed, c(10, 20, 20, 10))
    # Cell probabilities of a panel sum to one for every reading.
    totals <- tapply(out$table$expected, out$table$group, sum)
    expect_equal(as.vector(totals), c(60, 60), tolerance = 1e-10)
    expect_identical(nrow(out$table), 8L)
    expect_identical(out$summary$n, c(60, 60))
    expect_true(out$reconstructed_panels)
})

test_that("expected counts use each row's own panel and predictor", {
    d <- fit_table_data()
    d$panel <- rep(c("wide", "narrow"), 60)
    panels <- list(wide = c(1, 2, 4), narrow = c(1, 2))
    reading <- ifelse(d$panel == "narrow" & d$mic %in% c("4", ">4"), ">2", d$mic)
    fit <- fit_micsurv(mic_to_interval(reading, panel = panels[d$panel]) ~ arm, d)
    out <- mic_fit_table(fit, panels = panels, by = "arm")
    expect_setequal(out$summary$panel, c("wide", "narrow"))
    expect_identical(sum(out$table$observed), 120)
    narrow <- out$table[out$table$panel == "narrow", ]
    expect_true(all(narrow$upper[narrow$reading == ">2"] == Inf))
    expect_false(any(narrow$reading == "4"))
    # Each panel's cells still carry a complete distribution for its own rows.
    totals <- tapply(out$table$expected, list(out$table$group, out$table$panel), sum)
    expect_equal(as.vector(totals), rep(30, 4), tolerance = 1e-10)
    expect_false(out$reconstructed_panels)
})

test_that("a documented well that no reading touched keeps its own cell", {
    d <- fit_table_data()
    # 8 mg/L is on the panel but was never the reading of any isolate.
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d)
    reconstructed <- mic_fit_table(fit)
    expect_identical(nrow(reconstructed$table), 4L)
    wide <- fit_micsurv(mic_to_interval(ifelse(mic == ">4", ">8", mic),
                                        panel = c(1, 2, 4, 8)) ~ arm, d)
    supplied <- mic_fit_table(wide, panels = list(plate = c(1, 2, 4, 8)))
    expect_identical(nrow(supplied$table), 5L)
    empty <- supplied$table[supplied$table$reading == "8", ]
    expect_identical(empty$observed, 0)
    expect_gt(empty$expected, 0)
})

test_that("the table locates a misfit that a ratio hides", {
    set.seed(2)
    # Most of the late arm is unchanged; a tenth of it sits at the top well.
    d <- data.frame(arm = rep(c("early", "late"), each = 200), stringsAsFactors = FALSE)
    early <- sample(c("<=1", "2", "4"), 200, TRUE, c(.6, .3, .1))
    late <- c(sample(c("<=1", "2", "4"), 180, TRUE, c(.6, .3, .1)), rep(">4", 20))
    d$mic <- c(early, late)
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d)
    out <- mic_fit_table(fit, by = "arm")
    top <- out$table[out$table$reading == ">4" & out$table$group == "late", ]
    expect_gt(top$std_residual, 2)
    expect_identical(out$table$reading[which.max(out$table$pearson)], ">4")
    expect_match(out$note, "descriptive")
})

test_that("a reading off the supplied panel is refused by name", {
    d <- fit_table_data()
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm, d)
    expect_error(mic_fit_table(fit, panels = list(other = c(.5, 1, 2))),
                 "No single supplied panel")
    expect_error(mic_fit_table(fit, panels = list(plate = c(2, 1))), "strictly increasing")
})
