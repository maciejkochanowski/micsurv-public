turnbull_tie <- function(counts) {
    d <- data.frame(mic = c("<=1", "2", "4", "<=2"), n = counts)
    d$b <- mic_to_interval(d$mic, panel = c(rep(list(c(1,2,4)),3), list(c(2,4))))
    fit_micsurv(b ~ 1, d, count = n)
}

test_that("disjoint cells use integer ranks with equality and open tails", {
    d <- data.frame(mic = c("<=1", "2", ">2"), n = c(55, 35, 10))
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(1,2)) ~ 1, d, count = n)
    p <- .55 + c(-1, 0, 1) * .Machine$double.eps / 2
    q <- mic_quantile_report(fit, d[1, ], probs = c(p, .9, .901), max_iter = 1L,
                             algorithm = "em_icm")
    expect_true(all(q$turnbull_iterations == 0L & q$turnbull_algorithm == "ranks"))
    expect_equal(q$turnbull_left, c(0,0,1,1,2))
    expect_equal(q$turnbull_right, c(1,1,2,2,Inf))
    expect_equal(q$turnbull_left, q$sample_quantile_lower)
    expect_equal(q$turnbull_right, q$sample_quantile_upper)
    t <- turnbull_diagnostic(fit, max_iter = 1L)
    expect_equal(t$summary$algorithm, "ranks")
    expect_equal(t$support$cdf_lower, c(.55, .9, 1))
    expect_identical(t$support$cdf_lower, t$support$cdf_upper)
    expect_error(turnbull_diagnostic(fit, algorithm = "bogus"), "arg")
    expect_error(mic_quantile_report(fit, algorithm = "bogus"), "arg")
})

test_that("mixed panels do not silently move a tied MIC50 or MIC90", {
    for (n in list(c(2,1,2,3), c(18,1,2,19))) {
        fit <- turnbull_tie(n)
        # F(1) = P(T <= 2) P(T <= 1 | T <= 2)
        p <- ((n[1]+n[2]+n[4]) * n[1]) / (sum(n) * (n[1]+n[2]))
        expect_true(p %in% c(.5,.9))
        for (algo in c("em","em_icm")) {
            t <- turnbull_diagnostic(fit, algorithm = algo)
            z <- t$quantiles[t$quantiles$prob == p, ]
            q <- mic_quantile_report(fit, data.frame(x = 0), probs = p + c(-.0001, 0, .0001),
                                     algorithm = algo)
            expect_true(t$summary$converged)
            expect_equal(t$summary$algorithm, algo)
            expect_lte(t$support$cdf_lower[1L], p)
            expect_gte(t$support$cdf_upper[1L], p)
            expect_equal(q$turnbull_left, c(0, NA, 1))
            expect_equal(q$turnbull_right, c(1, NA, 2))
            expect_equal(q$turnbull_status[2L], "unresolved")
            expect_equal(c(z$first_cell,z$last_cell), c(1,2))
            expect_equal(c(z$possible_left,z$possible_right), c(0,2))
            for (field in setdiff(names(z), c("group", "prob")))
                expect_equal(q[[paste0("turnbull_", field)]][2L], z[[field]])
        }
    }
})

test_that("EM-ICM increases the likelihood and falls back on a failed proposal", {
    b <- data.frame(left = c(0,1,2,0), right = c(1,2,4,2))
    w <- c(2,1,2,3)
    path <- lapply(1:24, function(j) turnbull_mass(b, 1e-7, j, w, algorithm = "em_icm"))
    expect_true(all(diff(vapply(path, "[[", numeric(1L), "loglik")) >= -1e-12))
    expect_gt(path[[24L]]$icm_steps, 0L)
    ref <- turnbull_mass(b, 1e-7, 1000L, w)
    expect_equal(path[[24L]]$loglik, ref$loglik, tolerance = 1e-10)
    expect_equal(path[[24L]]$support$mass, c(.5,.25,.25), tolerance = 1e-7)
    a <- diag(2)
    expect_identical(turnbull_icm(c(.5,.5), a, matrix(c(-1,1)), c(2,1)), c(.5,.5))
    expect_equal(turnbull_isotonic(c(.6,.5,.1,1.1), c(1,2,1,1)), c(.425,.425,.425,1))
})

test_that("dual path bounds enclose the LP extrema and distinguish nonunique masses", {
    # Two indistinguishable central cells. Only their sum is constrained.
    a <- rbind(c(1,0,0,0), c(0,1,1,0), c(0,0,0,1), c(1,1,1,0))
    lo <- c(.25,.5,.125,.75)
    hi <- c(.25,.5,.25,.875)
    result <- turnbull_cdf_bounds(a, lo, hi)
    expect_lte(result$lower[2L], .25)
    expect_gte(result$upper[2L], .75)
    expect_equal(result$lower, c(.25,.25,.75,1), tolerance = 1e-12)
    expect_equal(result$upper, c(.25,.75,.75,1), tolerance = 1e-12)
    support <- data.frame(left = 0:3, right = c(1,2,3,Inf),
                          cdf_lower = result$lower, cdf_upper = result$upper)
    q <- turnbull_quantile_cells(support, c(.1,.5,.9))
    expect_equal(q$status, c("left_censored","unresolved","right_unbounded"))
    expect_equal(q$possible_left, c(0,1,3))
    expect_equal(q$possible_right, c(1,3,Inf))

    # Nontrivial chains of overlapping constraints. Check against a generic LP.
    a <- rbind(diag(4), c(1,1,0,0), c(0,1,1,0), c(0,0,1,1))
    center <- drop(a %*% c(.1,.2,.3,.4))
    width <- c(.05,.01,.03,.04,.01,.02,.02)
    lo <- center - width
    hi <- center + width
    result <- turnbull_cdf_bounds(a, lo, hi)
    for (i in seq_len(4L)) {
        objective <- as.numeric(seq_len(4L) <= i)
        endpoint <- function(direction) {
            fit <- lpSolve::lp(direction, objective, rbind(a,-a,1),
                               c(rep("<=",2L*nrow(a)),"="), c(hi,-lo,1))
            expect_equal(fit$status, 0)
            fit$objval
        }
        expect_equal(result$lower[i], endpoint("min"), tolerance = 1e-11)
        expect_equal(result$upper[i], endpoint("max"), tolerance = 1e-11)
    }
})

test_that("an unresolved crossing is reported distinctly from an open tail", {
    q <- data.frame(profile = c(1,1,2,2), prob = rep(c(.5,.9),2),
                    turnbull_left = c(NA,2,1,16), turnbull_right = c(NA,4,2,32),
                    turnbull_status = c("unresolved", rep("finite_interval",3)),
                    n_matched = 30, n_profile_clusters = 5)
    expect_equal(shift_cells(q)$pattern, "unassessable")
    expect_match(shift_cells(q)$reason, "unresolved")
})

test_that("distinct numeric grouping values cannot merge at display precision", {
    d <- data.frame(mic = rep(c("<=1", "2", ">2"), 2))
    fit <- fit_micsurv(mic_to_interval(mic, panel = c(1,2)) ~ 1, d)
    labels <- rep(c(.1, .1 + .Machine$double.eps / 16), each = 3)
    expect_equal(turnbull_diagnostic(fit, by = labels)$summary$n, c(3,3))
})
