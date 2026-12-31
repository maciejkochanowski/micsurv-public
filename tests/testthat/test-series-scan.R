series_fixture <- function(counts, plate = c(1, 2, 4, 8)) {
    lab <- c(paste0("<=", plate[1]), as.character(plate[-1]), paste0(">", plate[length(plate)]))
    list(bounds = mic_to_interval(unlist(lapply(counts, function(n) rep(lab, n))), panel = plate),
         period = rep(names(counts), vapply(counts, sum, numeric(1))))
}
low <- c(120, 60, 10, 6, 4); high <- c(60, 120, 10, 6, 4)

test_that("a swing of one dilution is returned and a lasting change is kept", {
    f <- series_fixture(list("2019" = low, "2020" = high, "2021" = low, "2022" = high, "2023" = high))
    s <- mic_series_scan(f$bounds, f$period, n_perm = 1999L, seed = 5L)
    expect_s3_class(s, "mic_series_scan")
    expect_equal(s$table$period, c("2020", "2021", "2022", "2023"))
    expect_equal(s$table$differ, c(TRUE, TRUE, TRUE, FALSE))
    expect_equal(s$table$status, c("returned", "returned", "kept", NA))
    expect_equal(s$table$cutoff[1:3], rep(1, 3))
    expect_equal(s$table$judged_in[1:3], c("2021", "2022", "2023"))
    expect_equal(unname(s$summary["readings", c("compared", "changes", "kept", "partly", "returned", "open", "last", "followed", "lasting")]), c(4, 3, 1, 0, 2, 0, 0, 2, 0))
    expect_equal(s$table$later_periods, c(3L, 2L, 1L, NA))
    expect_equal(s$table$later_kept, c(2L, 0L, 1L, NA))
    expect_equal(s$table$lasting, c(FALSE, FALSE, NA, NA))
})

test_that("a change that the next period takes back by half is partly kept", {
    mid <- c(90, 90, 10, 6, 4)
    f <- series_fixture(list("1" = 4 * low, "2" = 4 * high, "3" = 4 * mid))
    s <- mic_series_scan(f$bounds, f$period, n_perm = 1999L, seed = 8L)
    expect_equal(s$table$status[1], "partly")
    expect_lt(s$table$p_kept[1], .05)
    expect_lt(s$table$p_returned[1], .05)
    expect_gt(s$table$above_later[1], s$table$above_previous[1])
    expect_lt(s$table$above_later[1], s$table$above_period[1])
})

test_that("each comparison is the scan of the two periods", {
    f <- series_fixture(list(a = low, b = high, c = high))
    s <- mic_series_scan(f$bounds, factor(f$period, levels = c("a", "b", "c")), n_perm = 999L, seed = 2L)
    i <- f$period %in% c("a", "b")
    one <- mic_cutoff_scan(f$bounds[i, ], factor(f$period[i], levels = c("a", "b")), n_perm = 999L, seed = 2L + 6L)
    expect_equal(s$table$p_value[1], one$p_value)
    expect_equal(s$table$cutoff[1], one$cutoff)
    expect_equal(s$table$status, c("kept", NA))
})

test_that("a change in the last period has no later period, and one without later readings at its concentration is last", {
    f <- series_fixture(list("1" = low, "2" = low, "3" = high))
    s <- mic_series_scan(f$bounds, f$period, n_perm = 999L, seed = 3L)
    expect_equal(s$table$status, c(NA, "last"))
    expect_equal(unname(s$summary["readings", "last"]), 1)
})

test_that("categories are followed in the same way and S, I, R are ordered", {
    f <- series_fixture(list("2019" = low, "2020" = high, "2021" = high))
    cat3 <- ifelse(f$bounds$right <= 2, "S", ifelse(f$bounds$right <= 4, "I", "R"))
    s <- mic_series_scan(f$bounds, f$period, category = cat3, n_perm = 999L, seed = 4L)
    expect_equal(s$table$differ, c(TRUE, FALSE))
    expect_equal(s$table$categories_differ, c(FALSE, FALSE))       # the change lies inside S
    expect_true(all(s$categories$boundary %in% c("S | I", "I | R")))
    expect_equal(length(s$sentence), 3L)
    cat2 <- ifelse(f$bounds$right <= 1, "low", "high")
    s2 <- mic_series_scan(f$bounds, f$period, category = factor(cat2, levels = c("low", "high")), n_perm = 999L, seed = 4L)
    expect_equal(s2$table$categories_differ, c(TRUE, FALSE))
    expect_equal(s2$categories$status[1], "kept")
    expect_error(mic_series_scan(f$bounds, f$period, category = rep(c("a", "b", "c"), length.out = nrow(f$bounds))), "factor")
})

test_that("strata are passed on and inputs are checked", {
    f <- series_fixture(list("1" = low, "2" = high, "3" = high))
    lab <- rep(c("x", "y"), length.out = nrow(f$bounds))
    s <- mic_series_scan(f$bounds, f$period, strata = lab, n_perm = 999L, seed = 6L)
    expect_equal(s$strata, 2L)
    expect_equal(s$table$status[1], "kept")
    expect_error(mic_series_scan(f$bounds, rep(c("1", "2"), length.out = nrow(f$bounds))), "three periods")
    expect_error(mic_series_scan(f$bounds, f$period, n_perm = 10L), "999")
    seed_before <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
    mic_series_scan(f$bounds, f$period, n_perm = 999L, seed = 6L)
    expect_identical(if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL, seed_before)
    expect_output(print(s), "kept")
})

test_that("a change is lasting when every later period still shows it, and not when one of them does not", {
    f <- series_fixture(list("1" = low, "2" = high, "3" = high, "4" = high, "5" = high))
    s <- mic_series_scan(f$bounds, f$period, n_perm = 1999L, seed = 9L)
    expect_equal(s$table$status[1], "kept")
    expect_equal(s$table$later_periods[1], 3L)
    expect_equal(s$table$later_kept[1], 3L)
    expect_true(s$table$lasting[1])
    expect_equal(unname(s$summary["readings", c("followed", "lasting")]), c(1, 1))
    g <- series_fixture(list("1" = low, "2" = high, "3" = high, "4" = low, "5" = low))
    s2 <- mic_series_scan(g$bounds, g$period, n_perm = 1999L, seed = 9L)
    expect_equal(s2$table$status[1], "kept")                   # the next period agrees
    expect_equal(s2$table$later_kept[1], 1L)
    expect_false(s2$table$lasting[1])                          # the two after it do not
    expect_output(print(s2), "1 of 3")
})
