# Degrees of freedom of the bias-reduced sandwich when the contrast varies
# between clusters.
varying_change_data <- function(sd_between, seed = 20261221L) {
    set.seed(seed)
    size <- c(260L, 240L, 200L, 60L, 50L, 45L, 40L, 40L, 35L, 35L, 30L, 30L, 30L, 30L)
    labs <- length(size)
    lab <- rep(sprintf("lab%02d", seq_len(labs)), size)
    index <- rep(seq_len(labs), size)
    year <- stats::rbinom(length(lab), 1L, 0.5)
    grid <- 2^(-3:4)
    level <- stats::rnorm(labs, 0, 0.5)
    change <- log(1.5) + sd_between * stats::rnorm(labs)
    mic <- exp(level[index] + change[index] * year + 0.6 * stats::rlogis(length(lab)))
    below <- findInterval(mic, grid, left.open = TRUE)
    reading <- ifelse(below == 0L, paste0("<=", grid[1]),
               ifelse(below == length(grid), paste0(">", grid[length(grid)]),
                      format(grid[below + 1L], trim = TRUE, drop0trailing = TRUE)))
    d <- data.frame(year = year, lab = factor(lab))
    d$bounds <- mic_to_interval(reading, panel = grid)
    d
}

# The same degrees of freedom from the full matrices: the variance estimate is
# z'Pz for the stacked cluster score sums z, and df = tr(PW)^2 / tr(PWPW).
explicit_df <- function(parts, gradient, between) {
    G <- parts$G
    size <- ncol(parts$A)
    base <- parts$Ai %*% gradient
    P <- matrix(0, G * size, G * size)
    for (g in seq_len(G)) {
        w <- crossprod(parts$adjust[[g]], base)
        v <- parts$Ai %*% (parts$blocks[[g]] %*% w)
        m <- unlist(lapply(seq_len(G), function(h) if (h == g) w - v else -v))
        P <- P + tcrossprod(m)
    }
    direction <- gradient / sum(gradient^2)
    W <- matrix(0, G * size, G * size)
    for (h in seq_len(G)) {
        rows <- (h - 1L) * size + seq_len(size)
        shift <- parts$blocks[[h]] %*% direction
        block <- parts$blocks[[h]] + between * tcrossprod(shift)
        root <- symmetric_root(block)
        W[rows, rows] <- root %*% root
    }
    PW <- P %*% W
    sum(diag(PW))^2 / sum(diag(PW %*% PW))
}

test_that("degrees of freedom fall below the working ones when the change differs between clusters", {
    d <- varying_change_data(0.6)
    fit <- fit_micsurv(bounds ~ year + lab, d, cluster = "lab")
    pair <- data.frame(year = c(0, 1), lab = factor(rep(levels(d$lab)[1], 2), levels = levels(d$lab)))
    row <- cluster_contrast(fit, pair, uncertainty = "cluster_cr2")$table
    expect_identical(row$status, "ok")
    expect_lt(row$df, row$df_working)
    expect_gt(row$df, 1)
    gradient <- c(0, 1, rep(0, length(stats::coef(fit)) - 2L), 0)
    parts <- cr2_parts(fit, as.character(d$lab))
    one <- cr2_contrast(parts, gradient)
    expect_gt(one$between, 0)
    expect_equal(row$df, one$df)
    expect_equal(row$df_working, one$df_working)
    expect_equal(one$df, min(one$df_working, explicit_df(parts, gradient, one$between)), tolerance = 1e-8)
    expect_lt(explicit_df(parts, gradient, one$between), one$df_working)
    expect_equal(one$df_working, explicit_df(parts, gradient, 0), tolerance = 1e-8)
    # the interval uses the lower degrees of freedom
    half <- stats::qt(0.975, row$df) * row$std.error
    expect_equal(log(row$conf.high) - log(row$ratio), half, tolerance = 1e-8)
})

test_that("the estimated variation between clusters is the excess of the variance over its working expectation", {
    d <- varying_change_data(0.6)
    fit <- fit_micsurv(bounds ~ year + lab, d, cluster = "lab")
    gradient <- c(0, 1, rep(0, length(stats::coef(fit)) - 2L), 0)
    parts <- cr2_parts(fit, as.character(d$lab))
    one <- cr2_contrast(parts, gradient)
    G <- parts$G
    base <- parts$Ai %*% gradient
    expected <- 0
    gain <- 0
    for (g in seq_len(G)) {
        w <- crossprod(parts$adjust[[g]], base)
        v <- parts$Ai %*% (parts$blocks[[g]] %*% w)
        for (h in seq_len(G)) {
            m <- if (h == g) w - v else -v
            root <- symmetric_root(parts$blocks[[h]])
            expected <- expected + sum((root %*% m)^2)
            gain <- gain + drop(crossprod(m, parts$blocks[[h]] %*% gradient))^2
        }
    }
    expect_equal(one$between, (one$variance - expected) / gain, tolerance = 1e-8)
})

test_that("with no excess the working degrees of freedom are returned", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl)
    parts <- cr2_parts(fit, d$cl)
    for (gradient in list(c(0, 1, 0), c(1, 0, 0), c(0, 0, 1), c(1, 1, 0))) {
        one <- cr2_contrast(parts, gradient)
        expect_lte(one$df, one$df_working + 1e-10)
        if (one$between == 0) {
            expect_identical(one$df, one$df_working)
        }
    }
    # the scale of a rescaled gradient does not matter
    a <- cr2_contrast(parts, c(0, 1, 0))
    b <- cr2_contrast(parts, c(0, 7, 0))
    expect_equal(a$df, b$df, tolerance = 1e-8)
    expect_equal(a$df_working, b$df_working, tolerance = 1e-8)
    expect_equal(b$variance, 49 * a$variance, tolerance = 1e-8)
})

test_that("other interval methods carry no working degrees of freedom", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl)
    pair <- data.frame(x = c(0, 1))
    out <- cluster_contrast(fit, pair, uncertainty = c("cluster_sandwich", "model"))$table
    expect_true(all(is.na(out$df_working)))
})
