test_that("the analytic cluster information sums to the model's own observed information", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl, n_boot = 0L)
    blocks <- cluster_information(fit, d$cl)
    expect_length(blocks, length(unique(d$cl)))
    total <- Reduce(`+`, blocks)
    expect_equal(dimnames(total), dimnames(stats::vcov(fit)))
    # survreg reports the inverse observed information in the same parameterization.
    expect_equal(total, solve(stats::vcov(fit)), tolerance = 1e-8)
    # Every block is a symmetric non-negative-definite matrix.
    for (I in blocks) {
        expect_equal(I, t(I))
        expect_gte(min(eigen(I, symmetric = TRUE, only.values = TRUE)$values), -1e-8)
    }
})

test_that("the analytic second derivatives match central differences for all three families", {
    d <- cr2_test_data()
    bounds <- d$bounds
    for (family in c("loglogistic", "lognormal", "weibull")) {
        fit <- fit_micsurv(bounds ~ x, d, dist = family, cluster = cl, n_boot = 0L)
        analytic <- Reduce(`+`, cluster_information(fit, d$cl))
        cdf <- switch(family, loglogistic = stats::plogis, lognormal = stats::pnorm,
                      weibull = function(z) -expm1(-exp(z)))
        X <- cbind("(Intercept)" = 1, x = d$x)
        loglik <- function(par) {
            eta <- drop(X %*% par[1:2]); s <- exp(par[3])
            upper <- ifelse(is.infinite(bounds$right), 1, cdf((log(bounds$right) - eta) / s))
            lower <- ifelse(bounds$left <= 0, 0, cdf((log(pmax(bounds$left, 1e-300)) - eta) / s))
            sum(log(pmax(upper - lower, 1e-300)))
        }
        par <- c(stats::coef(fit), log(fit$scale))
        step <- 1e-4
        numeric_hessian <- outer(seq_along(par), seq_along(par), Vectorize(function(i, j) {
            ei <- replace(numeric(length(par)), i, step)
            ej <- replace(numeric(length(par)), j, step)
            (loglik(par + ei + ej) - loglik(par + ei - ej) -
             loglik(par - ei + ej) + loglik(par - ei - ej)) / (4 * step^2)
        }))
        expect_equal(unname(analytic), unname(-numeric_hessian), tolerance = 1e-5,
                     info = family)
    }
})

test_that("CR2 widens the interval and lowers the degrees of freedom in an unbalanced design", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl, n_boot = 0L)
    profiles <- data.frame(x = c(0, 1))
    out <- cluster_contrast(fit, profiles, c(1L, 2L),
                            uncertainty = c("model", "cluster_sandwich", "cluster_cr2"))
    row <- function(m) out$table[out$table$method == m, ]
    expect_true(all(out$table$status == "ok"))
    expect_equal(row("cluster_sandwich")$df, length(unique(d$cl)) - 1L)
    # The comparison group sits in six of nine clusters, so the effective degrees
    # of freedom are well below G-1 and the interval is wider than CR1's.
    expect_lt(row("cluster_cr2")$df, length(unique(d$cl)) - 1L)
    expect_gt(row("cluster_cr2")$conf.high, row("cluster_sandwich")$conf.high)
    expect_lt(row("cluster_cr2")$conf.low, row("cluster_sandwich")$conf.low)
    # Point estimates are untouched by the choice of uncertainty method.
    expect_equal(length(unique(round(out$table$ratio, 12))), 1L)
})

test_that("a balanced design leaves CR2 close to CR1 with nearly G-1 degrees of freedom", {
    d <- cr2_test_data(balanced = TRUE)
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl, n_boot = 0L)
    out <- cluster_contrast(fit, data.frame(x = c(0, 1)), c(1L, 2L),
                            uncertainty = c("cluster_sandwich", "cluster_cr2"))
    cr1 <- out$table[out$table$method == "cluster_sandwich", ]
    cr2 <- out$table[out$table$method == "cluster_cr2", ]
    G <- length(unique(d$cl))
    expect_gt(cr2$df, G - 2L)
    expect_lt(abs(log(cr2$std.error / cr1$std.error)), 0.05)
})

test_that("mic_cluster_vcov returns either sandwich on request and refuses an unknown type", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl, n_boot = 0L)
    v1 <- mic_cluster_vcov(fit, type = "CR1")
    v2 <- mic_cluster_vcov(fit, type = "CR2")
    expect_equal(dim(v1), dim(v2))
    expect_equal(attr(v2, "n_clusters"), length(unique(d$cl)))
    expect_equal(v2, t(v2))
    # CR2 inflates the variance of the group coefficient in this design.
    expect_gt(v2["x", "x"], v1["x", "x"])
    expect_error(mic_cluster_vcov(fit, type = "CR3"), "arg")
    expect_error(mic_cluster_vcov(fit, cluster = d$cl[-1]), "one cluster ID per analysis row")
})

test_that("the CR2 variance of a contrast equals the quadratic form of its matrix", {
    d <- cr2_test_data()
    fit <- fit_micsurv(bounds ~ x, d, cluster = cl, n_boot = 0L)
    parts <- cr2_parts(fit, d$cl)
    gradient <- c(0, 1, 0)
    contrast <- cr2_contrast(parts, gradient)
    quadratic <- drop(crossprod(gradient, cluster_cr2_vcov(fit, d$cl) %*% gradient))
    expect_equal(contrast$variance, quadratic, tolerance = 1e-10)
    expect_length(contrast$contributions, parts$G)
    expect_error(cr2_contrast(parts, c(0, 1)), "dimensions disagree")
})

test_that("two clusters are the minimum and a single cluster is refused", {
    d <- cr2_test_data()
    d$one <- "only"
    fit <- fit_micsurv(bounds ~ x, d, cluster = one, n_boot = 0L)
    expect_error(cluster_information(fit, d$one), "at least two clusters")
})
