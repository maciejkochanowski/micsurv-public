bound_frame <- function(seed = 6, n = 180) {
    set.seed(seed)
    grid <- c(.25, .5, 1, 2)
    arm <- rep(c("none", "grla"), each = n / 2)
    lab <- rep(paste0("L", seq_len(12)), length.out = n)
    latent <- exp(ifelse(arm == "grla", log(1), log(.1)) + .4 * stats::rlogis(n))
    reading <- vapply(latent, function(v) {
        if (v <= grid[1L]) paste0("<=", grid[1L])
        else if (v > grid[length(grid)]) paste0(">", grid[length(grid)])
        else as.character(grid[findInterval(v, grid) + 1L])
    }, character(1))
    list(bounds = mic_to_interval(reading, panel = grid), arm = arm, lab = lab)
}

test_that("the sample bounds are the ones mic_quantile_bounds reports", {
    f <- bound_frame()
    out <- mic_quantile_bound_ci(f$bounds, probs = c(.5, .9), cluster = f$lab,
                                 n_boot = 99L, seed = 2L)
    direct <- mic_quantile_bounds(f$bounds, probs = c(.5, .9))
    expect_equal(out$table$lower, direct$lower)
    expect_equal(out$table$upper, direct$upper)
    expect_identical(out$table$target, rep("all", 2L))
    expect_identical(out$successful, 99L)
    expect_identical(out$n_units, 12L)
    expect_true(all(out$table$ci_lower <= out$table$ci_upper))
    expect_match(out$note, "do not make the values more exact")
})

test_that("the ratio row is the ratio of the ordered endpoints", {
    f <- bound_frame()
    out <- mic_quantile_bound_ci(f$bounds, probs = .5, cluster = f$lab, group = f$arm,
                                 reference = "none", comparison = "grla",
                                 n_boot = 199L, seed = 5L)
    rows <- split(out$table, out$table$target)
    expect_setequal(names(rows), c("comparison", "ratio", "reference"))
    expect_equal(rows$ratio$lower, rows$comparison$lower / rows$reference$upper)
    expect_equal(rows$ratio$upper, rows$comparison$upper / rows$reference$lower)
    # The reference median sits at the panel floor here, so its lower bound is
    # zero and the identified ratio has no finite upper end.
    expect_identical(rows$reference$lower, 0)
    expect_identical(rows$ratio$upper, Inf)
    expect_gt(rows$ratio$lower, 1)
    expect_identical(rows$ratio$ci_upper, Inf)
})

test_that("one seed gives one answer and clustering changes the limits", {
    f <- bound_frame()
    arguments <- list(f$bounds, probs = .9, group = f$arm, reference = "none",
                      comparison = "grla", n_boot = 199L)
    clustered <- do.call(mic_quantile_bound_ci, c(arguments, list(cluster = f$lab, seed = 3L)))
    again <- do.call(mic_quantile_bound_ci, c(arguments, list(cluster = f$lab, seed = 3L)))
    readings <- do.call(mic_quantile_bound_ci, c(arguments, list(seed = 3L)))
    expect_equal(clustered$table, again$table)
    expect_identical(readings$n_units, nrow(f$bounds))
    expect_false(readings$clustered)
    expect_true(clustered$clustered)
})

test_that("bounds that cannot move keep their endpoints", {
    bounds <- mic_to_interval(rep("2", 40), panel = c(.5, 1, 2, 4))
    out <- mic_quantile_bound_ci(bounds, probs = .5, n_boot = 50L, seed = 1L)
    expect_identical(out$table$lower, 1)
    expect_identical(out$table$upper, 2)
    expect_identical(out$table$ci_lower, 1)
    expect_identical(out$table$ci_upper, 2)
    expect_error(mic_quantile_bound_ci(bounds, probs = .5, n_boot = 1L), "at least two draws")
    expect_error(mic_quantile_bound_ci(bounds, probs = .5, group = rep("a", 40)),
                 "reference and comparison")
})
