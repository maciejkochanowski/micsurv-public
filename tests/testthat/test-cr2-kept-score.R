# The score of a cluster in the directions in which its observed information is not
# positive enters the bias-reduced variance unadjusted.

# Laboratories that differ in level by a standard deviation of 1 on the log scale,
# in a model without a level for each laboratory.
level_data <- function(seed, labs = 20L, size = 60L, sd = 1) {
    set.seed(seed)
    grid <- 2^(-3:4)
    lab <- rep(seq_len(labs), each = size)
    mic <- exp(stats::rnorm(labs, 0, sd)[lab] + 0.6 * stats::rlogis(length(lab)))
    below <- findInterval(mic, grid, left.open = TRUE)
    reading <- ifelse(below == 0L, paste0("<=", grid[1]),
               ifelse(below == length(grid), paste0(">", grid[length(grid)]),
                      format(grid[below + 1L], trim = TRUE, drop0trailing = TRUE)))
    d <- data.frame(lab = sprintf("lab%02d", lab))
    d$bounds <- mic_to_interval(reading, panel = grid)
    d
}
not_positive <- function(blocks) vapply(blocks, function(I) {
    v <- eigen(I, symmetric = TRUE, only.values = TRUE)$values
    min(v) <= 1e-10 * max(abs(v))
}, logical(1))

test_that("the adjustment leaves the score alone where the information is not positive", {
    d <- level_data(20261225L)
    fit <- fit_micsurv(bounds ~ 1, d, cluster = lab)
    parts <- cr2_parts(fit, d$lab)
    flagged <- which(not_positive(parts$blocks))
    expect_gt(length(flagged), 0L)
    for (g in flagged) {
        e <- eigen(parts$blocks[[g]], symmetric = TRUE)
        out <- e$vectors[, e$values <= 1e-10 * max(abs(e$values)), drop = FALSE]
        # along these directions the adjusted score is the score itself
        expect_equal(drop(crossprod(out, parts$adjust[[g]] %*% parts$totals[g, ])),
                     drop(crossprod(out, parts$totals[g, ])), tolerance = 1e-8)
    }
    # with that part removed, as before 0.6.20, the variance of the MIC50 is smaller
    gradient <- c(1, 0)
    kept <- cr2_contrast(parts, gradient)$variance
    parts$adjust <- lapply(seq_len(parts$G), function(g) {
        half <- symmetric_root(parts$blocks[[g]])
        parts$adjust[[g]] - (diag(2) - half %*% symmetric_root(parts$blocks[[g]], inverse = TRUE))
    })
    expect_gt(kept, cr2_contrast(parts, gradient)$variance)
})

test_that("clusters with positive information give the adjustment of the formula", {
    d <- cr2_test_data(balanced = TRUE)
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl)
    parts <- cr2_parts(fit, d$cl)
    expect_false(any(not_positive(parts$blocks)))
    for (g in seq_len(parts$G)) {
        I <- parts$blocks[[g]]
        half <- symmetric_root(I)
        middle <- diag(3) - half %*% parts$Ai %*% half
        expect_equal(parts$adjust[[g]],
                     half %*% symmetric_root(middle, inverse = TRUE) %*% symmetric_root(I, inverse = TRUE),
                     tolerance = 1e-8, ignore_attr = TRUE)
    }
})

test_that("the variance of the MIC50 matches its spread over repeated samples", {
    skip_on_cran()
    one <- vapply(seq_len(150L), function(k) {
        d <- level_data(1000L + k)
        fit <- fit_micsurv(bounds ~ 1, d, cluster = lab)
        c(unname(stats::coef(fit)), cr2_contrast(cr2_parts(fit, d$lab), c(1, 0))$variance)
    }, numeric(2))
    # the estimate has a standard error of about 12% here; before 0.6.20 the ratio was near 0.6
    expect_gt(mean(one[2L, ]) / stats::var(one[1L, ]), 0.75)
    expect_lt(mean(one[2L, ]) / stats::var(one[1L, ]), 1.4)
})

test_that("mic_category_check says when there are too few clusters for a p-value below the level", {
    check <- function(sites) {
        d <- data.frame(arm = rep(c("a", "b"), each = 4L * sites),
                        mic = rep(rep(c("<=1", "2", "4", ">4"), sites), 2L), panel = "P",
                        site = rep(rep(letters[seq_len(sites)], each = 4L), 2L),
                        count = c(rep(c(12, 6, 4, 2), sites), rep(c(3, 5, 6, 10), sites)))
        x <- import_mic_table(d, list(P = c(1, 2, 4)), "mic", "panel", default_unit = "mg/L", count = "count")
        r <- mic_distribution_report(x, bounds ~ arm, data.frame(arm = c("a", "b")), "Example", "Drug",
                                     single_pair = TRUE, aft = FALSE)
        mic_category_check(r, list("cut 2" = 2), cluster = d$site, n_boot = 0L, n_perm = 999L, seed = 1L)
    }
    five <- check(5L)
    expect_identical(five$clusters_contributing, 5L)
    expect_gt(five$table$p_readings, 0.05)
    printed <- function(x) gsub("\\s+", " ", paste(capture.output(print(x)), collapse = " "))
    expect_match(printed(five), "5 clusters add to the comparison: no p-value below 0.0625 is possible",
                 fixed = TRUE)
    expect_match(printed(five), "At least 6 clusters that hold both groups are needed.", fixed = TRUE)
    six <- check(6L)
    expect_identical(six$clusters_contributing, 6L)
    expect_no_match(printed(six), "is possible", fixed = TRUE)
    expect_lt(six$table$p_readings, 0.05)
})
