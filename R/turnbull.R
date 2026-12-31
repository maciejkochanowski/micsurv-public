# Difference-constraints LP for the CDF F. Each row covers consecutive
# cells a+1,...,b and bounds F[b]-F[a]. A path from 0 to j sums valid
# inequalities, giving a dual upper bound for F[j]. Reverse every edge
# for a bound on -F[j]. Vertex 1 here denotes F[0].
turnbull_path_bounds <- function(from, to, cost, k) {
    d <- c(0, rep(Inf, k))
    edge <- integer(k + 1L)
    for (pass in seq_len(k)) {
        changed <- FALSE
        for (h in seq_along(cost)) {
            candidate <- d[from[h]] + cost[h]
            if (candidate < d[to[h]]) {
                d[to[h]] <- candidate
                edge[to[h]] <- h
                changed <- TRUE
            }
        }
        if (!changed) break
    }
    # Reconstruct each path to verify the telescoping dual certificate.
    # Re-sum its edges with an outward guard even if relaxation rounded
    # downward. A missing or cyclic witness gives no improvement.
    vapply(seq_len(k) + 1L, function(v) {
        path <- integer(k)
        for (i in seq_len(k)) {
            h <- edge[v]
            if (h == 0L || to[h] != v) break
            path[i] <- h
            v <- from[h]
            if (v == 1L) {
                w <- cost[path[seq_len(i)]]
                return(sum(w) + 8 * .Machine$double.eps * i * (1 + sum(abs(w))))
            }
        }
        Inf
    }, numeric(1L))
}

turnbull_cdf_bounds <- function(incidence, lower, upper) {
    k <- ncol(incidence)
    cells <- seq_len(k)
    a <- max.col(incidence, ties.method = "first")
    b <- max.col(incidence, ties.method = "last") + 1L
    # Include monotonicity and F[k]-F[0] = 1.
    from <- c(a, b, cells + 1L, 1L, k + 1L)
    to <- c(b, a, cells, k + 1L, 1L)
    cost <- c(upper, -lower, rep(0, k), 1, -1)
    hi <- pmin(1, turnbull_path_bounds(from, to, cost, k))
    lo <- pmax(0, -turnbull_path_bounds(to, from, cost, k))
    lo[k] <- hi[k] <- 1
    list(lower = cummax(lo), upper = rev(cummin(rev(hi))))
}

turnbull_certificate <- function(incidence, freq, mass) {
    # Positive sums only. Normalize the current iterate and pad both
    # the computed gap and the observation probabilities before inversion.
    f <- freq / sum(freq)
    q <- drop(incidence %*% mass) / sum(mass)
    score <- max(crossprod(incidence, f / q))
    guard <- 16 * .Machine$double.eps * (length(mass) + length(freq) + 2)
    g <- max(score - 1, 0) + guard * max(1, score)
    # First-order optimality gives sum f_i (q_i-q*_i)^2/(q_i q*_i)
    # <= gap. Since q*_i <= 1 this bounds each |q_i-q*_i| separately.
    radius <- sqrt(g * q / f) * (1 + guard) + guard
    turnbull_cdf_bounds(incidence, pmax(0, q - radius), pmin(1, q + radius))
}

# Weighted pool-adjacent-violators projection for the ICM proposal.
turnbull_isotonic <- function(x, w) {
    last <- integer(length(x))
    j <- 0L
    for (i in seq_along(x)) {
        j <- j + 1L
        x[j] <- x[i]
        w[j] <- w[i]
        while (j > 1L && x[j-1L] > x[j]) {
            weight <- w[j-1L] + w[j]
            x[j-1L] <- x[j-1L] + (x[j] - x[j-1L]) * (w[j] / weight)
            w[j-1L] <- weight
            j <- j - 1L
        }
        last[j] <- i
    }
    index <- seq_len(j)
    rep(pmax(0, pmin(1, x[index])), diff(c(0L, last[index])))
}

turnbull_icm <- function(em, incidence, derivative, freq) {
    # The cumulative coordinates have diagonal information sum f_i (D_ij/q_i)^2.
    # Try a projected Newton step from the EM update, retaining the latter
    # if no interior proposal strictly increases the likelihood.
    q <- drop(incidence %*% em)
    d <- derivative / q
    h <- drop(crossprod(d^2, freq))
    h[h == 0] <- 1
    target <- cumsum(em)[-length(em)] + drop(crossprod(d, freq)) / h
    if (any(!is.finite(c(target, h)))) return(em)
    proposal <- diff(c(0, turnbull_isotonic(target, h), 1))
    ll <- sum(freq * log(q))
    for (step in 2^-(0:15)) {
        candidate <- em + step * (proposal - em)
        if (all(candidate > 0)) {
            candidate <- candidate / sum(candidate)
            new_ll <- sum(freq * log(drop(incidence %*% candidate)))
            if (new_ll > ll) return(candidate)
        }
    }
    em
}

turnbull_mass <- function(bounds, tol, max_iter, frequency = rep(1, nrow(bounds)),
                          probs = c(.5, .9), algorithm = "em") {
    ord <- order(bounds$left, bounds$right)
    ordered <- bounds[ord, c("left", "right"), drop = FALSE]
    first <- !duplicated(ordered)
    freq <- as.vector(rowsum(as.double(frequency[ord]), cumsum(first), reorder = FALSE))
    pattern <- ordered[first, , drop = FALSE]
    # The observations themselves, not a panel name, must be disjoint.
    # Compare normalized integer ranks to p without multiplying p by N.
    if (all(pattern$left[-1L] >= pattern$right[-nrow(pattern)])) {
        support <- pattern
        rownames(support) <- NULL
        support$mass <- freq / sum(freq)
        support$cdf_lower <- support$cdf_upper <- cumsum(freq) / sum(freq)
        return(list(support = support, iterations = 0L, converged = TRUE, gap = 0,
                    loglik = sum(freq * log(support$mass)), algorithm = "ranks", icm_steps = 0L))
    }
    # Maximal intersections start at a left endpoint and end at the next
    # endpoint, which must be a right endpoint. All intervals are (L, R].
    knots <- sort(unique(c(pattern$left, pattern$right)))
    lower <- knots[-length(knots)]
    upper <- knots[-1L]
    use <- lower %in% pattern$left & upper %in% pattern$right
    support <- data.frame(left = lower[use], right = upper[use])
    incidence <- outer(pattern$left, support$left, "<=") & outer(pattern$right, support$right, ">=")
    storage.mode(incidence) <- "double"
    k <- nrow(support)
    mass <- rep(1 / k, k)
    support$mass <- mass
    icm_steps <- 0L
    if (algorithm == "em_icm")
        derivative <- incidence[, -k, drop = FALSE] - incidence[, -1L, drop = FALSE]
    target <- tol
    for (iter in seq_len(max_iter)) {
        probability <- drop(incidence %*% mass)
        score <- drop(crossprod(incidence, freq / probability)) / sum(freq)
        gap <- max(0, max(score) - 1)
        if (gap <= target || iter == max_iter) {
            envelope <- turnbull_certificate(incidence, freq, mass)
            support$cdf_lower <- envelope$lower
            support$cdf_upper <- envelope$upper
            cells <- turnbull_quantile_cells(support, probs)
            if (iter == max_iter || gap <= 1e-13 || all(cells$first_cell == cells$last_cell)) break
            # One prespecified refinement within the original iteration budget.
            target <- 1e-13
        }
        mass <- mass * score
        mass <- mass / sum(mass)
        if (algorithm == "em_icm") {
            proposal <- turnbull_icm(mass, incidence, derivative, freq)
            if (!identical(proposal, mass)) icm_steps <- icm_steps + 1L
            mass <- proposal
        }
    }
    support$mass <- mass
    list(support = support, iterations = iter, converged = gap <= tol, gap = gap,
         loglik = sum(freq * log(probability)), algorithm = algorithm, icm_steps = icm_steps)
}

turnbull_quantile_cells <- function(support, probs, converged = TRUE, bounds = NULL) {
    crossing <- function(cdf)
        vapply(probs, function(p) which(cdf >= p)[1L], integer(1))
    first <- crossing(support$cdf_upper)
    last <- crossing(support$cdf_lower)
    resolved <- converged & first == last
    left <- support$left[first]
    right <- support$right[last]
    status <- ifelse(left == 0, "left_censored",
                     ifelse(is.infinite(right), "right_unbounded", "finite_interval"))
    status[!resolved] <- if (converged) "unresolved" else "not_converged"
    out <- data.frame(left = ifelse(resolved, left, NA_real_),
                      right = ifelse(resolved, right, NA_real_), status = status,
                      possible_left = left, possible_right = right, first_cell = first, last_cell = last)
    # The value as a laboratory writes it; the whole possible range if the MICs
    # leave more than one step open. Not needed inside the iterations.
    if (!is.null(bounds)) out$mic <- if (converged)
        pw_mic(left, right, pw_seen(bounds$left, bounds$right, left, right)) else NA_character_
    out
}

diagnostic_groups <- function(model, by) {
    n <- nrow(model$x)
    if (is.null(by)) return(rep("All", n))
    if (is.character(by) && length(by) == 1L) {
        if (by %in% names(model$model)[-1L]) by <- model$model[[by]]
        else if (by == "cluster" && !is.null(model$bootstrap)) by <- model$bootstrap$cluster_id
        else stop("Unknown grouping column; supply a fitted predictor or a grouping vector.")
    } else if (!is.null(model$input_n) && length(by) == model$input_n && model$input_n != n) {
        by <- by[model$analysis_rows]
    }
    if (!is.atomic(by) || !is.null(dim(by)) || length(by) != n || anyNA(by)) {
        stop("Supply one nonmissing group label per analysis row.")
    }
    # Preserve distinct raw numeric groups when ordinary display labels coincide.
    ids <- unique(by)
    labels <- mdc_display(ids)
    if (anyDuplicated(labels)) stop("Supply unambiguous group labels.")
    labels[match(by, ids)]
}

turnbull_diagnostic <- function(model, by = NULL, tol = 1e-7, max_iter = 10000L,
                                algorithm = c("em", "em_icm")) {
    algorithm <- match.arg(algorithm)
    check_mic_model(model)
    if (!is_numeric_vector(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 ||
        !is_count(max_iter) || max_iter < 1L) stop("Use a positive tolerance and iteration limit.")
    labels <- diagnostic_groups(model, by)
    groups <- split(seq_along(labels), factor(labels, levels = unique(labels)))
    bounds <- mic_intervals(model$y)
    parts <- lapply(names(groups), function(label) {
        rows <- groups[[label]]
        b <- bounds[rows, , drop = FALSE]
        w <- model_frequency(model)[rows]
        fit <- turnbull_mass(b, tol, max_iter, w, algorithm = algorithm)
        support <- fit$support
        cuts <- sort(unique(c(b$left[b$left > 0], b$right[is.finite(b$right)])))
        empirical <- vapply(cuts, function(t) sum(support$mass[support$right > t]), numeric(1))
        predicted <- vapply(cuts, function(t) {
            stats::weighted.mean(mic_survival(t, model$linear.predictors[rows], model$scale, model$dist), w)
        }, numeric(1))
        curve <- data.frame(group = label, concentration = cuts, turnbull_survival = empirical,
                            aft_survival = predicted, difference = predicted - empirical)
        # Withhold a single interval if the crossing is unresolved.
        prob <- c(0.5, 0.9)
        quantiles <- data.frame(group = label, prob = prob,
                                turnbull_quantile_cells(support, prob, fit$converged, b[w > 0, , drop = FALSE]))
        # The fit joins plates with different concentrations. Counting the
        # isolates does not, so the two values can differ.
        sharp <- mdc_quantiles(b[w > 0, , drop = FALSE], w[w > 0], prob, sum(w))
        counted <- data.frame(group = label, prob = prob, lower = sharp$lower, upper = sharp$upper,
                              mic = pw_mic(sharp$lower, sharp$upper,
                                           pw_seen(b$left[w > 0], b$right[w > 0], sharp$lower, sharp$upper)))
        pleft <- stats::weighted.mean(b$left == 0,w)
        pright <- stats::weighted.mean(is.infinite(b$right),w)
        summary <- data.frame(group = label, n = sum(w), frac_left = pleft, frac_right = pright,
                              heavy_censoring = max(pleft, pright) > .7,
                              max_abs_difference = max(abs(curve$difference)),
                              loglik = fit$loglik, iterations = fit$iterations,
                              optimality_gap = fit$gap, converged = fit$converged,
                              algorithm = fit$algorithm, icm_steps = fit$icm_steps)
        list(curve = curve, summary = summary, support = data.frame(group = label, support),
             quantiles = quantiles, counted = counted)
    })
    result <- lapply(names(parts[[1L]]), function(name) {
        value <- do.call(rbind, lapply(parts, "[[", name))
        rownames(value) <- NULL
        value
    })
    names(result) <- names(parts[[1L]])
    if (any(!result$summary$converged)) {
        warning("Turnbull iteration limit reached; inspect summary before interpreting curves.",
                call. = FALSE)
    }
    result$distribution <- model$dist
    structure(result, class = c("turnbull_diagnostic", "list"))
}

print.turnbull_diagnostic <- function(x, ...) {
    s <- x$summary
    q <- x$quantiles
    value <- function(p) q$mic[match(paste(s$group, p), paste(q$group, q$prob))]
    half <- value(.5)
    ninety <- value(.9)
    if (nrow(s) <= 6L) {
        pw_say("The MICs alone, without a model, give these values:")
        for (i in seq_len(nrow(s)))
            pw_say("  ", if (nrow(s) == 1L && s$group == "All") "All isolates" else s$group[i], ": MIC50 ", pw_unit(half[i]),
                   ", MIC90 ", pw_unit(ninety[i]), " (", pw_isolates(s$n[i]), ")")
    } else pw_say("The table gives MIC50 and MIC90 of ", nrow(s), " groups from the MICs alone, without a model.")
    for (v in pw_mic_notes(q$mic)) pw_say(v)
    # Both tables have the same rows: each group with MIC50 and MIC90
    joined <- unique(q$group[q$mic != x$counted$mic & !is.na(q$mic)])
    if (length(joined)) {
        own <- vapply(joined, function(a) paste0(if (nrow(s) > 1L) paste0("in ", a, " "),
            paste(pw_quantile(q$prob[q$group == a]), pw_unit(x$counted$mic[q$group == a]), collapse = ", ")), character(1))
        pw_say("These values join plates with different concentrations, as if the isolates tested on each plate had the same ",
               "distribution of MICs. Without this assumption",
               if (length(joined) <= 3L) paste0(": ", paste(own, collapse = "; "), ".") else
                   paste0(", ", length(joined), " groups have other values; see mic_quantile_bounds()."))
    }
    if (any(!s$converged)) pw_say("Not calculated: the calculation reached max_iter before it was exact. ",
                                  "Repeat it with a larger max_iter.")
    # Where does the fitted curve depart most from the MICs?
    exact <- x$curve[x$curve$group %in% s$group[s$converged], ]
    k <- exact[which.max(abs(exact$difference)), ]
    dist <- if (!is.null(x$distribution)) paste0(" (", pw_curve(x$distribution), ")")
    if (nrow(k)) pw_say("The model", dist, " departs most from the MICs ", if (nrow(s) > 1L) paste0("in ", k$group, " "), "at ",
           pw_number(k$concentration), " mg/L: ", pw_percent(100 * k$aft_survival), " of isolates have an MIC above it as ",
           "calculated by the model, ", pw_percent(100 * k$turnbull_survival), " from the MICs alone (",
           sprintf("%.1f", 100 * abs(k$difference)), " percentage points).")
    cat("\n")
    tab <- data.frame(s$group, pw_number(s$n), ifelse(is.na(half), "-", half), ifelse(is.na(ninety), "-", ninety),
                      pw_percent(100 * s$frac_left), pw_percent(100 * s$frac_right),
                      sprintf("%.1f", 100 * s$max_abs_difference))
    names(tab) <- c("group", "isolates", "MIC50", "MIC90", "at or below lowest", "above highest", "largest difference")
    pw_table(tab, ...)
    pw_say("MIC50 and MIC90 in mg/L. Lowest and highest: the ends of the tested range. Largest difference between ",
           "the model and the MICs, in percentage points.")
    invisible(x)
}
