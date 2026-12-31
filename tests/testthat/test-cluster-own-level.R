# A level for each cluster together with the same clusters for uncertainty:
# the difference between groups within laboratories.
own_level_fit <- function() {
    d <- cr2_test_data()
    d$lab <- factor(d$cl)
    list(data = d, fit = fit_micsurv(bounds ~ x + lab, d, cluster = cl))
}

test_that("a level for each cluster and the same clusters give a cluster-robust contrast", {
    case <- own_level_fit()
    d <- case$data
    fit <- case$fit
    pair <- data.frame(x = c(0, 1), lab = factor(c("1", "1"), levels = levels(d$lab)))
    for (method in c("cluster_cr2", "cluster_sandwich")) {
        row <- cluster_contrast(fit, pair, uncertainty = method)$table
        expect_identical(row$status, "ok")
        expect_equal(row$n_essential, 0L)
        expect_equal(row$n_clusters, 9L)
        # The three clusters without the comparison group carry nothing about x.
        expect_equal(row$n_contributing, 6L)
        expect_true(is.finite(row$conf.low) && is.finite(row$conf.high))
        expect_lt(row$conf.low, row$ratio)
        expect_gt(row$conf.high, row$ratio)
        expect_gt(row$df, 0)
    }
    plain <- cluster_contrast(fit_micsurv(bounds ~ x + lab, d), pair, uncertainty = "model")$table
    expect_equal(cluster_contrast(fit, pair, uncertainty = "cluster_cr2")$table$ratio, plain$ratio)
})

test_that("a cluster's own level is reported as unreplicated, the group difference is not", {
    terms <- tidy_micsurv(own_level_fit()$fit, uncertainty = "cluster_cr2")
    expect_identical(terms$status[terms$term == "x"], "ok")
    levels_only <- terms[grepl("^lab", terms$term), ]
    expect_true(all(levels_only$status == "unreplicated"))
    expect_true(all(is.na(levels_only$conf.low)))
})

test_that("each cluster's share of the design is finite and matches its rows", {
    case <- own_level_fit()
    fit <- case$fit
    id <- as.character(case$data$cl)
    q <- qr.Q(qr(fit$x))
    design <- fit$bootstrap$design
    expect_identical(names(design$parts), unique(id))
    for (lab in names(design$parts)) {
        part <- design$parts[[lab]]
        rows <- which(id == lab)
        expect_false(anyNA(part$r))
        expect_equal(crossprod(part$r), crossprod(q[rows, , drop = FALSE]), tolerance = 1e-10)
        # Without this cluster exactly one direction of the design is left
        # without rows: its own level.
        expect_equal(ncol(part$lost), 1L)
        expect_lt(max(abs(q[-rows, , drop = FALSE] %*% part$lost)), 1e-7)
        expect_equal(sum(part$lost^2), 1, tolerance = 1e-10)
    }
})

test_that("blocks far below full rank keep the design finite with many laboratories", {
    set.seed(20261221)
    labs <- 30L
    size <- sample(8:60, labs, replace = TRUE)
    lab <- rep(sprintf("lab%02d", seq_len(labs)), size)
    year <- stats::rbinom(length(lab), 1L, 0.5)
    grid <- 2^(-3:4)
    level <- stats::rnorm(labs, 0, 0.5)[match(lab, unique(lab))]
    mic <- exp(level + log(1.5) * year + 0.6 * stats::rlogis(length(lab)))
    below <- findInterval(mic, grid, left.open = TRUE)
    reading <- ifelse(below == 0L, paste0("<=", grid[1]),
               ifelse(below == length(grid), paste0(">", grid[length(grid)]),
                      format(grid[below + 1L], trim = TRUE, drop0trailing = TRUE)))
    d <- data.frame(year = year, lab = factor(lab))
    d$bounds <- mic_to_interval(reading, panel = grid)
    fit <- fit_micsurv(bounds ~ year + lab, d, cluster = "lab")
    expect_false(any(vapply(fit$bootstrap$design$parts, function(p) anyNA(p$r) || anyNA(p$lost), TRUE)))
    pair <- data.frame(year = c(0, 1), lab = factor(rep(levels(d$lab)[1], 2), levels = levels(d$lab)))
    row <- cluster_contrast(fit, pair, uncertainty = "cluster_cr2")$table
    expect_identical(row$status, "ok")
    expect_equal(row$n_clusters, labs)
    expect_true(is.finite(row$conf.low) && is.finite(row$conf.high))
})

test_that("the share of the design is unchanged for a model without cluster levels", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl)
    q <- qr.Q(qr(fit$x))
    for (lab in names(fit$bootstrap$design$parts)) {
        part <- fit$bootstrap$design$parts[[lab]]
        rows <- which(as.character(d$cl) == lab)
        expect_equal(crossprod(part$r), crossprod(q[rows, , drop = FALSE]), tolerance = 1e-10)
        expect_null(part$lost)
    }
})
