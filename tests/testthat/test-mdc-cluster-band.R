band_frame <- function(seed = 3, n = 200, nested = FALSE) {
    set.seed(seed)
    grid <- c(.5, 1, 2, 4)
    # Laboratories test both arms unless the design is deliberately nested, so
    # an ordinary draw keeps both arms and no refit is lost.
    lab <- if (nested) rep(paste0("L", seq_len(10)), each = n / 10) else
        rep(paste0("L", seq_len(10)), length.out = n)
    arm <- rep(c("early", "late"), each = n / 2)
    shift <- stats::rnorm(10, 0, .4)[match(lab, unique(lab))]
    latent <- exp(log(1) + .9 * (arm == "late") + shift + .5 * stats::rlogis(n))
    reading <- vapply(latent, function(v) {
        if (v <= grid[1L]) paste0("<=", grid[1L])
        else if (v > grid[length(grid)]) paste0(">", grid[length(grid)])
        else as.character(grid[findInterval(v, grid) + 1L])
    }, character(1))
    d <- data.frame(lab = lab, arm = arm, stringsAsFactors = FALSE)
    d$bounds <- mic_to_interval(reading, panel = grid)
    d
}

test_that("the studentized band is the max-|t| quantile times each endpoint error", {
    d <- band_frame()
    out <- mic_distribution_contrast(d, "arm", "early", "late", thresholds = c(1, 2),
        cluster = "lab", inference = "cluster_bootstrap", n_boot = 199L, seed = 7L)
    b <- out$bootstrap
    expect_identical(b$requested, 199L)
    expect_identical(b$successful, 199L)
    expect_identical(b$n_clusters, 10L)
    expect_true(all(b$source == "cluster_bootstrap"))
    expect_equal(out$table$ci_lower, pmax(-1, out$table$delta_lower - b$critical * b$se_lower))
    expect_equal(out$table$ci_upper, pmin(1, out$table$delta_upper + b$critical * b$se_upper))
    expect_true(all(out$table$ci_lower <= out$table$delta_lower))
    expect_true(all(out$table$ci_upper >= out$table$delta_upper))
    expect_match(out$method, "max-\\|t\\|")
    expect_identical(out$inference_used, "cluster_bootstrap")
})

test_that("one seed gives one band and the draws respect whole clusters", {
    d <- band_frame()
    arguments <- list(d, "arm", "early", "late", thresholds = c(1, 2), cluster = "lab",
                      inference = "cluster_bootstrap", n_boot = 99L)
    first <- do.call(mic_distribution_contrast, c(arguments, list(seed = 21L)))
    again <- do.call(mic_distribution_contrast, c(arguments, list(seed = 21L)))
    other <- do.call(mic_distribution_contrast, c(arguments, list(seed = 22L)))
    expect_equal(first$table$ci_lower, again$table$ci_lower)
    expect_equal(first$bootstrap$critical, again$bootstrap$critical)
    expect_equal(first$bootstrap$critical_bootstrap, again$bootstrap$critical_bootstrap)
    expect_equal(first$bootstrap$se_lower, again$bootstrap$se_lower)
    # A different seed moves the resampling quantile and the standard errors.
    expect_false(isTRUE(all.equal(first$bootstrap$critical_bootstrap,
                                  other$bootstrap$critical_bootstrap)))
    expect_false(isTRUE(all.equal(first$bootstrap$se_lower, other$bootstrap$se_lower)))
    # The t(G-1) floor is a property of the design, not of the draws, and it binds
    # in this small example, so the critical value itself is the floor in both runs.
    expect_equal(first$bootstrap$critical_t, other$bootstrap$critical_t)
    expect_gte(first$bootstrap$critical, first$bootstrap$critical_t)
    expect_gte(first$bootstrap$critical, first$bootstrap$critical_bootstrap)
    # The point estimates never depend on the resampling.
    plain <- mic_distribution_contrast(d, "arm", "early", "late", thresholds = c(1, 2),
                                       cluster = "lab", inference = "pinelis",
                                       population_quantiles = FALSE)
    expect_equal(first$table$delta_lower, plain$table$delta_lower)
    expect_equal(first$table$delta_upper, plain$table$delta_upper)
})

test_that("a threshold with no resampling spread keeps the distribution-free bound", {
    d <- band_frame()
    # Every reading is at or below the top well here, so both endpoints at
    # 8 mg/L are zero in every draw and the bootstrap can say nothing there.
    reading <- ifelse(d$bounds$censoring == "right", "4", d$bounds$raw)
    d$bounds <- mic_to_interval(reading, panel = c(.5, 1, 2, 4))
    out <- mic_distribution_contrast(d, "arm", "early", "late", thresholds = c(1, 8),
        cluster = "lab", inference = "cluster_bootstrap", n_boot = 99L, seed = 4L)
    expect_identical(out$bootstrap$source, c("cluster_bootstrap", "distribution_free_fallback"))
    expect_identical(out$table$band_source[2L], "distribution_free_fallback")
    expect_identical(out$bootstrap$bootstrap_share, 0.5)
    # Half the budget goes to each part, so the fallback row is a valid
    # Pinelis bound at its own level and is wider than zero.
    expect_lt(out$table$ci_lower[2L], 0)
    expect_gt(out$table$ci_upper[2L], 0)
    expect_identical(out$table$direction[2L], "unresolved")
})

test_that("a draw that fails is recorded, not silently dropped", {
    # A draw can lose an arm when laboratories hold one arm each. Failures are
    # forced here so the accounting itself is tested rather than chance.
    groups <- split(seq_len(10L), rep(seq_len(5L), each = 2L))
    point <- cbind(.2, .4)
    attempt <- 0L
    refit <- function(rows, label) {
        attempt <<- attempt + 1L
        if (attempt %% 7L == 0L) stop("Both comparison groups need positive frequency.", call. = FALSE)
        cbind(.2 + attempt / 1000, .4 + attempt / 500)
    }
    expect_warning(out <- mdc_cluster_band(refit, groups, point, .95, 1, function(i, a) c(-1, 1),
                                           50L, 1L), "cluster draws failed")
    expect_identical(out$successful, 43L)
    expect_identical(out$requested, 50L)
    expect_identical(nrow(out$failures), 7L)
    expect_match(out$failures$reason[1L], "positive frequency")
    expect_true(all(is.finite(unlist(out$table))))
})

test_that("the bootstrap band refuses families it does not cover", {
    d <- band_frame()
    expect_error(mic_distribution_contrast(d, "arm", "early", "late", thresholds = 1,
        inference = "cluster_bootstrap"), "require a cluster column")
    expect_error(mic_distribution_contrast(d, "arm", "early", "late", thresholds = 1,
        cluster = "lab", inference = "cluster_bootstrap", population_quantiles = TRUE),
        "exceedance contrasts only")
    expect_error(mic_distribution_contrast(d, "arm", "early", "late", thresholds = 1,
        cluster = "lab", inference = "cluster_bootstrap", n_boot = 1L), "at least two draws")
})
