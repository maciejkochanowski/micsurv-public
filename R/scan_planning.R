# mic_cutoff_scan() on counts by plate cell, for mic_category_check() and
# mic_information_ladder(). The plate readings are compared at every
# concentration, a set of categories at its breakpoints only, with the same
# statistic: readings and categories are judged by one criterion.
#
# counts: per stratum the cell counts of the reference and the comparison group
# (cells 0..length(grid)); grids: the concentrations of each stratum.

scan_cells <- function(counts, grids) {
    cuts <- sort(unique(unlist(grids, use.names = FALSE)))
    if (length(cuts) > 1L) cuts <- cuts[c(TRUE, diff(cuts) > 1e-9 * cuts[-1L])]
    tabs <- lapply(seq_along(counts), function(h) {
        a <- counts[[h]][[1L]]
        b <- counts[[h]][[2L]]
        if (!sum(a) || !sum(b)) return(NULL)
        list(idx = vapply(grids[[h]], function(g) which.min(abs(cuts - g)), integer(1)),
             total = a + b, cmp = b, m = sum(b))
    })
    list(cuts = cuts, tabs = tabs, stat = scan_statistic(tabs, length(cuts)))
}

# The summed difference at each concentration, its covariance when the groups do
# not differ and at the two distributions as observed. Isolates above a
# concentration are among those above every lower one, so the covariance of two
# shares k < l is p_l (1 - p_k). A study t times this one multiplies all three by t.
scan_moments <- function(cells) {
    J <- length(cells$cuts)
    effect <- weight <- numeric(J)
    null <- observed <- matrix(0, J, J)
    above <- function(v) rev(cumsum(rev(v)))[-1L] / sum(v)
    shared <- function(p) {
        l <- outer(p, p, pmin)
        l * (1 - outer(p, p, pmax))
    }
    for (s in cells$tabs) if (!is.null(s)) {
        i <- s$idx
        m <- as.numeric(s$m)
        r <- sum(s$total) - m
        w <- m * r / (m + r)
        p1 <- above(s$cmp)
        p0 <- above(s$total - s$cmp)
        weight[i] <- weight[i] + w
        effect[i] <- effect[i] + w * (p1 - p0)
        null[i, i] <- null[i, i] + w * shared(above(s$total))
        observed[i, i] <- observed[i, i] + w^2 * (shared(p1) / m + shared(p0) / r)
    }
    list(effect = effect, null = null, observed = observed, weight = weight)
}

# The scan when several isolates come from one cluster (a farm, a laboratory): what
# each cluster adds to the difference at each concentration. counts: clusters by
# columns; columns(h, g): the columns of stratum h and group g. The statistic is the
# summed contribution over the root of its variance. That variance is the summed
# squares of the contributions, but never less than the sampling variance of the
# isolates: with a small group most clusters can by chance add the same small amount,
# and their squares alone would then stand for no variation at all.
#
# Where clusters hold both groups (laboratories), the reference values come from the
# same statistic after permuting the group labels within strata. Where every cluster
# holds one group (two kinds of farm), labels cannot be permuted among isolates; the
# reference values then come from random signs given to whole clusters (wild cluster
# score test), with normal noise for what the variance between clusters lacks to the
# sampling variance. With k clusters no p-value below the chance that all of them
# lean the same way by accident, 2^(1 - k), is given (2^-k for one direction): that
# share of the reference values is set out of reach. inflation is the variance over clusters at the two distributions
# as observed, against the variance for independent isolates. With signed, the
# reference values keep their sign.
scan_clusters <- function(counts, columns, cells, moments, n_perm, signed = FALSE) {
    J <- length(cells$cuts)
    G <- nrow(counts)
    null <- observed <- alone <- alone_weight <- matrix(0, G, J)
    two <- logical(G)
    for (h in seq_along(cells$tabs)) if (!is.null(cells$tabs[[h]])) {
        i <- cells$tabs[[h]]$idx
        a <- counts[, columns(h, 1L), drop = FALSE]
        b <- counts[, columns(h, 2L), drop = FALSE]
        ra <- rowSums(a)
        rb <- rowSums(b)
        two <- two | (ra > 0 & rb > 0)
        r <- sum(ra)
        m <- sum(rb)
        a <- scan_tails(a)
        b <- scan_tails(b)
        score <- function(p0, p1) (r * (b - outer(rb, p1)) - m * (a - outer(ra, p0))) / (m + r)
        pooled <- (colSums(a) + colSums(b)) / (m + r)
        u <- score(pooled, pooled)
        null[, i] <- null[, i] + u
        # A cluster that holds the whole stratum has no residual about the stratum's
        # own difference; it is compared with the difference common to such strata.
        held <- which(ra + rb > 0)
        if (length(held) == 1L) {
            alone[held, i] <- alone[held, i] + u[held, ]
            alone_weight[held, i] <- alone_weight[held, i] + m * r / (m + r)
        } else observed[, i] <- observed[, i] + score(colSums(a) / r, colSums(b) / m)
    }
    common <- colSums(alone) / pmax(colSums(alone_weight), .Machine$double.xmin)
    observed <- observed + alone - sweep(alone_weight, 2L, common, "*")
    sampling <- cells$stat$V
    keep <- cells$stat$keep
    variance <- pmax(colSums(null^2), sampling)
    expected <- diag(moments$observed)
    ratio <- colSums(observed^2) * G / (G - 1) / ifelse(expected > 0, expected, NA)
    z <- rep(NA_real_, J)
    z[keep] <- colSums(null)[keep] / sqrt(variance[keep])
    reference <- if (!any(keep)) NULL else if (any(two)) {
        scan_permuted_clusters(counts, columns, cells, n_perm)
    } else {
        cov0 <- moments$null[keep, keep, drop = FALSE]
        lack <- pmax(sampling[keep] - colSums(null^2)[keep], 0)
        root <- scan_root(cov0 / sqrt(outer(diag(cov0), diag(cov0))))
        # in blocks of draws, so that many clusters do not need one large matrix
        do.call(rbind, lapply(scan_blocks(n_perm), function(i) {
            flips <- matrix(sample(c(-1, 1), length(i) * G, replace = TRUE), length(i), G) %*% null[, keep, drop = FALSE]
            noise <- matrix(stats::rnorm(length(i) * sum(keep)), length(i)) %*% root
            sweep(flips + sweep(noise, 2L, sqrt(lack), "*"), 2L, sqrt(variance[keep]), "/")
        }))
    }
    contributing <- sum(rowSums(abs(null[, keep, drop = FALSE])) > 1e-9)
    if (!is.null(reference)) {
        if (!signed) reference <- abs(reference)
        lowest <- min(1, 2^((if (signed) 0 else 1) - contributing))
        reference[seq_len(max(0, ceiling(lowest * (n_perm + 1)) - 1)), ] <- Inf
    }
    list(z = z, keep = keep, contributing = contributing,
         permuted = any(two), reference = reference, inflation = ifelse(is.finite(ratio) & ratio > 0, ratio, 1))
}

scan_blocks <- function(n_perm, size = 1000L) split(seq_len(n_perm), (seq_len(n_perm) - 1L) %/% size)

# The statistic of scan_clusters() after permuting the group labels within strata:
# draws by the concentrations compared. The labels of a stratum fall on its clusters
# and plate cells together, so a cluster keeps its isolates and their readings.
scan_permuted_clusters <- function(counts, columns, cells, n_perm) {
    J <- length(cells$cuts)
    keep <- cells$stat$keep
    strata <- which(!vapply(cells$tabs, is.null, logical(1)))
    part <- lapply(strata, function(h) {
        tot <- counts[, columns(h, 1L), drop = FALSE] + counts[, columns(h, 2L), drop = FALSE]
        at <- which(rowSums(tot) > 0)
        list(idx = cells$tabs[[h]]$idx, at = at, tot = tot[at, , drop = FALSE],
             m = sum(counts[, columns(h, 2L)]))
    })
    present <- sort(unique(unlist(lapply(part, `[[`, "at"))))
    out <- lapply(scan_blocks(n_perm), function(i) {
        nb <- length(i)
        u <- lapply(present, function(g) matrix(0, nb, J))
        for (s in part) {
            width <- ncol(s$tot)
            total <- as.vector(t(s$tot))
            drawn <- scan_draw(total, s$m, nb)
            all_tails <- scan_tails(matrix(colSums(s$tot), 1L))[1L, ]
            n <- sum(total)
            share <- s$m / n
            for (k in seq_along(s$at)) {
                d <- drawn[, (k - 1L) * width + seq_len(width), drop = FALSE]
                own <- scan_tails(matrix(s$tot[k, ], 1L))[1L, ]
                g <- match(s$at[k], present)
                # comparison isolates above each concentration, less their number times the
                # pooled share, less the cluster's share of the pooled expectation
                u[[g]][, s$idx] <- u[[g]][, s$idx] + scan_tails(d) - outer(rowSums(d), all_tails / n) -
                    rep(share * (own - sum(s$tot[k, ]) * all_tails / n), each = nb)
            }
        }
        sum_u <- Reduce(`+`, u)[, keep, drop = FALSE]
        squares <- Reduce(`+`, lapply(u, `^`, 2))[, keep, drop = FALSE]
        sum_u / sqrt(pmax(squares, rep(cells$stat$V[keep], each = nb)))
    })
    do.call(rbind, out)
}

# Points spread evenly over the unit cube (Richtmyer lattice), as independent
# standard normal columns: the same at every call, so no seed is involved.
scan_lattice <- function(d, n = 16384L) {
    primes <- integer(0)
    v <- 2L
    while (length(primes) < d) {
        if (all(v %% primes[primes^2 <= v] != 0L)) primes <- c(primes, v)
        v <- v + 1L
    }
    vapply(primes, function(p) stats::qnorm((seq_len(n) * sqrt(p) + .5 / n) %% 1), numeric(n))
}

# Studies drawn from the two distributions as observed, each times[k] times this one,
# and each judged by the permutation test itself: does it show a difference of the
# direction found? The isolates of each group fall into the strata in the proportions of
# this study, so a drawn study holds as many isolates as its size says, however few of
# them a stratum gets; a stratum that gets one group alone adds nothing, as in the scan.
scan_drawn <- function(cells, use, up, times, conf.level, n_perm = 999L) {
    # only the concentrations compared, with the cells between them joined
    tabs <- lapply(cells$tabs, function(s) {
        if (is.null(s) || !any(at <- s$idx %in% use)) return(NULL)
        cell <- c(0L, cumsum(at)) + 1L
        join <- function(v) as.numeric(rowsum(v, cell))
        list(idx = match(s$idx[at], use), cmp = join(s$cmp), ref = join(s$total - s$cmp))
    })
    tabs <- tabs[!vapply(tabs, is.null, logical(1))]
    held <- function(group) vapply(tabs, function(s) sum(s[[group]]), numeric(1))
    in_ref <- held("ref")
    in_cmp <- held("cmp")
    vapply(times, function(t) {
        spread <- function(held) stats::rmultinom(1L, max(1, round(sum(held) * t)), held)[, 1L]
        r <- spread(in_ref)
        m <- spread(in_cmp)
        study <- lapply(seq_along(tabs), function(h) if (r[h] > 0 && m[h] > 0) {
            cmp <- stats::rmultinom(1L, m[h], tabs[[h]]$cmp)[, 1L]
            list(idx = tabs[[h]]$idx, cmp = cmp, m = m[h],
                 total = cmp + stats::rmultinom(1L, r[h], tabs[[h]]$ref)[, 1L])
        })
        stat <- scan_statistic(study, length(use))
        if (!any(stat$keep)) return(FALSE)
        z <- stat$z[stat$keep]
        top <- do.call(pmax, as.data.frame(scan_permuted(study, stat, n_perm)))
        k <- which.max(abs(z))
        z[k] * up[stat$keep][k] > 0 && (1 + sum(top >= abs(z[k]) - 1e-9)) / (n_perm + 1) < 1 - conf.level
    }, logical(1))
}

# The same with clusters of several isolates: whole clusters are drawn with replacement,
# those with isolates of the reference group only, of the comparison group only and of
# both in the proportions of this study, and judged by the test on clusters.
scan_drawn_clusters <- function(counts, columns, grids, use, up, times, conf.level, n_perm = 499L) {
    has <- vapply(1:2, function(g) rowSums(counts[, unlist(lapply(seq_along(grids), columns, g)), drop = FALSE]) > 0,
                  logical(nrow(counts)))
    kinds <- split(seq_len(nrow(counts)), has[, 1L] + 2L * has[, 2L])
    vapply(times, function(t) {
        i <- unlist(lapply(kinds, function(k) k[sample.int(length(k), max(1, round(length(k) * t)), replace = TRUE)]))
        if (length(i) < 2L) return(FALSE)
        drawn <- counts[i, , drop = FALSE]
        total <- colSums(drawn)
        cells <- scan_cells(lapply(seq_along(grids), function(h) list(total[columns(h, 1L)], total[columns(h, 2L)])), grids)
        s <- scan_clusters(drawn, columns, cells, scan_moments(cells), n_perm)
        at <- which(s$keep) %in% use
        if (!any(at)) return(FALSE)
        k <- which(s$keep)[at]
        z <- s$z[k]
        top <- do.call(pmax, as.data.frame(s$reference[, at, drop = FALSE]))
        j <- which.max(abs(z))
        z[j] * up[match(k[j], use)] > 0 && (1 + sum(top >= abs(z[j]) - 1e-9)) / (n_perm + 1) < 1 - conf.level
    }, logical(1))
}

# The size of study with the stated power, from drawn studies of sizes around start;
# draw(times) says for each size whether a study drawn at that size shows the difference.
# In the root of the size the chance follows a normal curve, which is fitted to all
# drawn studies.
scan_drawn_size <- function(draw, start, power, floor) {
    t <- shown <- NULL
    centre <- start
    solve <- function() {
        fit <- suppressWarnings(stats::glm.fit(cbind(1, sqrt(t)), as.numeric(shown),
                                               family = stats::binomial("probit"))$coefficients)
        if (!all(is.finite(fit)) || fit[2L] <= 0) return(NA_real_)
        max((stats::qnorm(power) - fit[1L]) / fit[2L], 0)^2
    }
    for (round in 1:12) {
        new <- centre * 2^seq(-1, 1, length.out = 500L)
        t <- c(t, new)
        shown <- c(shown, draw(new))
        recent <- mean(utils::tail(shown, 500L))
        found <- if (recent > .98) centre / 2 else if (recent < .05) centre * 2 else solve()
        if (is.na(found)) found <- if (recent < power) centre * 2 else centre / 2
        if (found <= floor && centre / 2 <= floor) return(floor)
        near <- found > centre / 1.3 && found < centre * 1.3
        centre <- min(max(found, centre / 4), centre * 4)
        if (near && length(t) >= 1500L) break
    }
    max(centre, floor)
}

# The symmetric square root of a covariance. It is unique, so it does not depend on the
# sign that the linear algebra library gives an eigenvector, and the points of the
# lattice fall in the same places on every machine.
scan_root <- function(s) {
    e <- eigen(s, symmetric = TRUE)
    e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
}

# Chance that the scan over the concentrations in use shows a difference of the
# direction found, and the size of study, as a multiple of this one, that brings the
# chance to the stated power. inflation is the variance of each difference over
# clusters against its variance for independent isolates. low and high are the sizes
# when every difference is taken at its simultaneous limits, statistic plus and minus
# the critical value of the scan of this study; high is therefore infinite
# exactly when the scan shows no difference.
#
# The statistics are jointly normal in large samples. Where a study of the size found
# would leave fewer than ten isolates of the smaller group expected on one side of a
# concentration, the size comes from drawn studies judged by the permutation test, and
# all sizes are multiplied by the ratio of the two. With clusters the same is done
# where the study found would hold fewer than 200 clusters.
#
# direction, 1 or -1, is given when the difference to be shown was found on another
# record of the same MICs: a concentration where the groups differ the other way does
# not show it, whatever the size of the study.
scan_plan <- function(cells, moments, statistic, use, inflation, critical_here, conf.level, power, floor,
                      clusters = NULL, direction = NULL) {
    use <- use[is.finite(statistic[use])]
    if (!length(use)) return(c(times = Inf, low = NA_real_, high = NA_real_, chance = 1 - conf.level))
    # random signs of g clusters give no p-value below 2^(1 - g)
    if (!is.null(clusters)) floor <- max(floor, (base::floor(1 - log2(1 - conf.level)) + 1) / nrow(clusters$counts))
    scale <- sqrt(diag(moments$null)[use])
    raw <- moments$effect[use] / scale
    up <- if (is.null(direction)) ifelse(raw < 0, -1, 1) else rep(direction, length(use))
    towards <- raw * up                             # negative where the groups differ the other way
    mu <- towards / sqrt(inflation[use])
    sigma0 <- moments$null[use, use, drop = FALSE] / outer(scale, scale)
    sigma1 <- moments$observed[use, use, drop = FALSE] / outer(scale, scale)
    if (length(use) > 1L) {
        points <- scan_lattice(length(use))
        noise <- function(s) points %*% scan_root(s)
        critical <- unname(stats::quantile(do.call(pmax, as.data.frame(abs(noise(sigma0)))), conf.level))
        # what each point still lacks to the critical value, at each concentration
        lacks <- critical - sweep(noise(sigma1), 2L, up, "*")
    } else {
        # one concentration: the comparison of two proportions
        critical <- stats::qnorm(1 - (1 - conf.level) / 2)
        sd1 <- sqrt(sigma1[1L])
    }
    # The statistic grows with the square root of the size, so each point has a
    # size from which on it shows the difference.
    size <- function(mu) {
        if (all(mu <= 0)) return(Inf)
        root <- if (length(mu) == 1L) (critical + stats::qnorm(power) * sd1) / mu else {
            at <- mu > 0
            stats::quantile(do.call(pmin, as.data.frame(sweep(lacks[, at, drop = FALSE], 2L, mu[at], "/"))), power)
        }
        max(unname(root), 0)^2
    }
    chance <- if (all(mu == 0)) 1 - conf.level else if (length(mu) == 1L)
        stats::pnorm((mu - critical) / sd1) else mean(rowSums(sweep(lacks, 2L, mu, "<=")) > 0)
    times <- max(size(mu), floor)
    # smallest expected number of isolates on one side of a concentration in the smaller group
    spread <- diag(moments$null)[use] / moments$weight[use]
    group <- rowSums(vapply(cells$tabs, function(s) if (is.null(s)) c(0, 0) else
        c(s$m, sum(s$total) - s$m), numeric(2)))
    sparse <- min((1 - sqrt(pmax(1 - 4 * spread, 0))) / 2) * min(group)
    exact <- 1
    start <- if (is.null(clusters)) max(size(towards), floor) else times
    few <- is.finite(start) && if (is.null(clusters)) sparse * start < 10 else nrow(clusters$counts) * start < 200
    here_few <- any(mu > 0) && if (is.null(clusters)) sparse < 10 else nrow(clusters$counts) < 200
    draw <- function(t) if (is.null(clusters)) scan_drawn(cells, use, up, t, conf.level) else
        scan_drawn_clusters(clusters$counts, clusters$columns, clusters$grids, use, up, t, conf.level)
    if (few || here_few) {
        # the same draws at every call, and the caller's random state untouched
        had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had) old <- get(".Random.seed", envir = .GlobalEnv)
        on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv)
                else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
        set.seed(1L)
        if (few) exact <- scan_drawn_size(draw, start, power, floor) / start
        if (here_few) chance <- mean(draw(rep(1, 500L)))
    }
    # The statistic of the cluster test is bounded by the root of the number of
    # clusters and does not grow as the size does: its limits are taken on the
    # scale of the plan, the difference over its variance between clusters.
    # with clusters an infinite critical value means that too few of them are there
    limits <- if (is.na(critical_here) || (is.null(clusters) && !is.finite(critical_here))) c(NA_real_, NA_real_) else
        if (is.null(clusters)) {
        here <- if (is.null(direction)) abs(statistic[use]) else statistic[use] * up
        c(size(here + critical_here), size(pmax(here - critical_here, 0)))
    } else {
        shown <- max(if (is.null(direction)) abs(statistic[use]) else statistic[use] * up) > critical_here - 1e-9
        c(size(mu + critical), if (shown) size(pmax(mu - critical, 0)) else Inf)
    }
    if (!is.null(clusters)) limits <- pmax(limits, floor)
    c(times = times * exact, low = limits[1L] * exact, high = limits[2L] * exact, chance = chance)
}
