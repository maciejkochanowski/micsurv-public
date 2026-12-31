# The printed result of mic_series_scan(): one change is not "changes", and a column without an entry is not printed.
series_with <- function(high) {
    years <- 2018 + seq_along(high) - 1
    d <- do.call(rbind, lapply(seq_along(high), function(k) data.frame(year = years[k], MIC = rep(c("0.25", "1"), c(200 - high[k], high[k])))))
    mic_series_scan(mic_to_interval(d$MIC, panel = 2^(-3:3)), d$year, margin = 1, n_perm = 999L, seed = 1L)
}
said <- function(x) paste(trimws(capture.output(print(x))), collapse = " ")

test_that("a single change that lasted is written in the singular", {
    one <- said(series_with(c(20, 90, 90, 90)))
    expect_match(one, "show a change in 1 of 3 comparisons", fixed = TRUE)
    expect_match(one, "Of 1 with two or more later periods, 1 differs from the period before in every one of them.", fixed = TRUE)
    expect_false(grepl("the 1 changes", one, fixed = TRUE))
})

test_that("changes of which none exceeds the margin are named once", {
    x <- mic_series_scan(mic_to_interval(rep(c("0.25", "0.5", "0.25", "0.5", "0.25", "0.5"), c(150, 50, 100, 100, 100, 100)), panel = 2^(-3:3)),
                         rep(2018:2020, each = 200), margin = 1, n_perm = 999L, seed = 1L)
    expect_identical(x$summary["readings", "changes"], 1L)
    expect_match(said(x), "A shift of every MIC by more than 1 twofold dilution is not shown for this change.", fixed = TRUE)
    expect_false(grepl("beyond_margin", said(x), fixed = TRUE))
    expect_true("beyond" %in% names(x$table))
})

test_that("a change that exceeds the margin is marked in the printed table", {
    d <- rep(rep(c("0.125", "4"), 3), c(190, 10, 20, 180, 20, 180))
    x <- mic_series_scan(mic_to_interval(d, panel = 2^(-3:3)), rep(2018:2020, each = 200), margin = 1, n_perm = 999L, seed = 1L)
    expect_match(said(x), "beyond_margin", fixed = TRUE)
    expect_match(said(x), "A shift of every MIC by more than 1 twofold dilution is shown for this change.", fixed = TRUE)
})
