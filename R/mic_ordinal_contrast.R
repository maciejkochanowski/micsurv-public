# Proportional-odds companion to the fitted AFT contrast.
#
# A common-scale log-logistic AFT is a proportional-odds model whose cutpoints
# are forced onto the line log(well): for every threshold t
#   logit P(MIC > t | x) = (x'beta + offset - log t)/sigma,
# so the group odds ratio for exceeding any well is exp(beta_group/sigma),
# the same number at every well. The ordinal companion keeps proportional odds
# but lets the cutpoints take any increasing values, so the comparison isolates
# what the parametric baseline contributes. The two agree when the baseline
# shape is right and separate when it is not.
#
# The likelihood is interval censored on the union of the documented wells,
# which is what lets panels with different grids enter one fit: a reading of
# "<=0.5" on a panel whose floor is 0.5 covers every union cell at or below
# 0.5, and contributes the corresponding cumulative probability.
ordinal_contrast_design <- function(model, group, panels) {
    x <- model$x
    assign <- attr(x, "assign")
    terms <- attr(stats::terms(model$terms), "term.labels")
    if (!is.character(group) || length(group) != 1L || !group %in% terms)
        stop("group must name one fitted model term.", call. = FALSE)
    columns <- if (!is.null(assign) && length(assign) == ncol(x))
        which(assign == match(group, terms)) else
        which(colnames(x) %in% c(group, paste0(group, levels(factor(model$model[[group]])))))
    if (length(columns) != 1L)
        stop("The group term must contribute exactly one design column: use a two-level factor or a binary column.",
             call. = FALSE)
    intercept <- which(colnames(x) == "(Intercept)")
    if (!length(intercept))
        stop("The ordinal companion needs a fitted intercept to replace by cutpoints.", call. = FALSE)
    values <- sort(unique(model$model[[group]]))
    if (length(values) != 2L)
        stop("The group term must have exactly two observed values.", call. = FALSE)
    list(group_column = columns, covariates = setdiff(seq_len(ncol(x)), c(columns, intercept)),
         levels = as.character(values))
}

ordinal_contrast_cells <- function(model, panels) {
    design <- mic_panel_keys(model, panels)
    wells <- sort(unique(unlist(design$grids, use.names = FALSE)))
    bounds <- mic_intervals(model$y)
    n <- nrow(bounds)
    lower <- upper <- integer(n)
    for (i in seq_len(n)) {
        # The union index of a reading (L,U]: lower counts the wells at or below
        # L, upper the wells at or below U. A reading must end on a well.
        lower[i] <- sum(wells <= bounds$left[i] * (1 + 1e-8))
        upper[i] <- if (is.infinite(bounds$right[i])) length(wells) + 1L else
            sum(wells <= bounds$right[i] * (1 + 1e-8))
        off <- (bounds$left[i] > 0 && !any(same_well(wells, bounds$left[i]))) ||
            (is.finite(bounds$right[i]) && !any(same_well(wells, bounds$right[i])))
        if (off)
            stop(sprintf("Analysis row %d has an endpoint off the documented wells.", i), call. = FALSE)
    }
    if (any(upper <= lower)) stop("A reading spans no union cell.", call. = FALSE)
    list(wells = wells, lower = lower, upper = upper, panels = design$grids,
         reconstructed = design$reconstructed)
}

# Cumulative basis: theta_k = phi_1 + sum of the first k-1 increments.
ordinal_contrast_basis <- function(index, K) {
    basis <- matrix(0, length(index), K)
    at <- index >= 1L & index <= K
    basis[at, 1L] <- 1
    for (k in which(at)) if (index[k] > 1L) basis[k, 2:index[k]] <- 1
    basis
}

mic_ordinal_contrast <- function(model, group, cluster = NULL, conf.level = .95, panels = NULL) {
    unit <- substitute(cluster)
    check_mic_model(model)
    check_conf_level(conf.level)
    if (length(model$scale) != 1L) stop("Use a common-scale AFT fit.", call. = FALSE)
    design <- ordinal_contrast_design(model, group, panels)
    cells <- ordinal_contrast_cells(model, panels)
    K <- length(cells$wells)
    if (K < 2L) stop("The ordinal companion needs at least two documented wells.", call. = FALSE)
    x <- cbind(model$x[, design$group_column, drop = FALSE], model$x[, design$covariates, drop = FALSE])
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- numeric(nrow(x))
    w <- model_frequency(model)
    MU <- ordinal_contrast_basis(cells$upper, K)
    ML <- ordinal_contrast_basis(cells$lower, K)
    hasU <- cells$upper <= K
    hasL <- cells$lower >= 1L
    p <- ncol(x)
    # Start from the AFT solution: cutpoints at log(well)/sigma and the same
    # standardized coefficients. Then the first step already has the right scale.
    sigma <- model$scale
    theta0 <- log(cells$wells) / sigma
    start <- c(theta0[1L], pmax(1e-6, diff(theta0)), stats::coef(model)[c(design$group_column, design$covariates)] / sigma)
    lower <- c(-1e3, rep(1e-7, K - 1L), rep(-1e3, p))
    upper <- rep(1e3, length(start))
    # Work in logs throughout: a trial step of the optimizer can push a cell
    # probability below the smallest positive double, and a likelihood written
    # as a difference of two cumulative probabilities then loses it entirely.
    # With P(cell) = plogis(-lower) * plogis(upper) * (1 - exp(-gap)) the three
    # factors stay representable, and the same algebra gives the exact gradient.
    middle <- hasU & hasL
    parts <- function(phi) {
        theta <- phi[seq_len(K)]
        eta <- drop(x %*% phi[K + seq_len(p)]) + offset / sigma
        low <- drop(ML %*% theta) - eta
        high <- drop(MU %*% theta) - eta
        list(low = low, high = high, gap = high[middle] - low[middle])
    }
    row_loglik <- function(v) {
        value <- hasL * stats::plogis(-v$low, log.p = TRUE) + hasU * stats::plogis(v$high, log.p = TRUE)
        value[middle] <- value[middle] + log(-expm1(-v$gap))
        value
    }
    negative <- function(phi) {
        value <- row_loglik(parts(phi))
        if (any(!is.finite(value))) return(sqrt(.Machine$double.xmax))
        -sum(w * value)
    }
    row_scores <- function(phi) {
        v <- parts(phi)
        d_low <- -hasL * stats::plogis(v$low)
        d_high <- hasU * stats::plogis(-v$high)
        adjust <- 1 / expm1(v$gap)
        d_low[middle] <- d_low[middle] - adjust
        d_high[middle] <- d_high[middle] + adjust
        cbind(ML * d_low + MU * d_high, -(d_low + d_high) * x) * w
    }
    gradient <- function(phi) -colSums(row_scores(phi))
    fit <- stats::optim(start, negative, gradient, method = "L-BFGS-B", lower = lower, upper = upper,
                        control = list(maxit = 1000, factr = 10, pgtol = 1e-9, lmm = 15))
    projected <- function(phi) max(abs(phi - pmax(lower, pmin(upper, phi - gradient(phi)))))
    if (fit$convergence != 0L || projected(fit$par) > 1e-4) {
        alternative <- stats::nlminb(fit$par, negative, gradient, lower = lower, upper = upper,
                                     control = list(iter.max = 1000, eval.max = 2000, rel.tol = 1e-13))
        if (is.finite(alternative$objective) && alternative$objective <= fit$value + 1e-7 &&
            projected(alternative$par) < projected(fit$par))
            fit <- list(par = alternative$par, value = alternative$objective, convergence = 0L)
    }
    score <- projected(fit$par)
    if (!is.finite(fit$value) || score > 1e-3)
        stop("The ordinal companion failed its projected gradient check.", call. = FALSE)
    phi <- fit$par
    boundary <- any(phi <= lower + 1e-6 | phi >= upper - 1e-6)
    if (boundary)
        warning("The calculation places no isolates at one of the tested concentrations, so two of them count as one and the interval is approximate.",
                call. = FALSE)
    # Observed information from a central-difference Jacobian of the analytic
    # gradient: the gradient is exact, so this is the only numerical step.
    step <- pmax(1e-5, abs(phi) * 1e-5)
    information <- vapply(seq_along(phi), function(j) {
        up <- phi; down <- phi
        up[j] <- phi[j] + step[j]; down[j] <- phi[j] - step[j]
        (gradient(up) - gradient(down)) / (2 * step[j])
    }, numeric(length(phi)))
    information <- (information + t(information)) / 2
    bread <- tryCatch(solve(information), error = function(e) NULL)
    if (is.null(bread)) stop("The ordinal information matrix is singular.", call. = FALSE)
    index <- K + 1L
    id <- cluster
    if (is.null(id) && !is.null(model$bootstrap)) id <- model$bootstrap$cluster_id
    if (!is.null(id) && length(id) != nrow(x)) stop("Supply one cluster ID per analysis row.", call. = FALSE)
    one <- one_unit(id)
    if (one) id <- NULL
    if (is.null(id)) {
        variance <- bread[index, index]
        df <- Inf
        method <- "model"
    } else {
        labels <- unique(as.character(id))
        G <- length(labels)
        if (G < 2L) stop("Cluster-robust variance requires at least two clusters.", call. = FALSE)
        totals <- rowsum(row_scores(phi), match(as.character(id), labels), reorder = FALSE)
        meat <- crossprod(totals) * (G / (G - 1))
        variance <- (bread %*% meat %*% bread)[index, index]
        df <- G - 1L
        method <- "cluster_sandwich"
    }
    if (!is.finite(variance) || variance < 0) stop("Invalid ordinal variance.", call. = FALSE)
    critical <- if (is.finite(df)) stats::qt((1 - conf.level) / 2, df, lower.tail = FALSE) else
        wald_critical(conf.level)
    se <- sqrt(variance)
    # The AFT-implied odds ratio is exp(beta_group/sigma); its delta-method
    # variance uses the fitted covariance in the (beta, log scale) coordinates.
    beta <- stats::coef(model)[design$group_column]
    aft_estimate <- beta / sigma
    gradient_aft <- numeric(length(stats::coef(model)) + 1L)
    gradient_aft[design$group_column] <- 1 / sigma
    gradient_aft[length(gradient_aft)] <- -beta / sigma
    aft_vcov <- stats::vcov(model)
    if (!is.null(id) && !is.null(model$bootstrap))
        aft_vcov <- tryCatch(cluster_sandwich_vcov(model, id), error = function(e) aft_vcov)
    aft_se <- sqrt(drop(crossprod(gradient_aft, aft_vcov %*% gradient_aft)))
    out <- data.frame(
        source = c("AFT (parametric wells)", "ordinal (free cutpoints)"),
        term = group, reference = design$levels[1L], comparison = design$levels[2L],
        odds_ratio = exp(c(aft_estimate, phi[index])),
        conf.low = exp(c(aft_estimate - wald_critical(conf.level) * aft_se, phi[index] - critical * se)),
        conf.high = exp(c(aft_estimate + wald_critical(conf.level) * aft_se, phi[index] + critical * se)),
        std.error = c(aft_se, se), method = c(if (!is.null(id)) method else "model", method),
        df = c(if (!is.null(id)) df else NA_real_, if (is.finite(df)) df else NA_real_),
        conf.level = conf.level, stringsAsFactors = FALSE)
    structure(list(table = out, wells = cells$wells, cutpoints = cumsum(c(phi[1L], phi[2:K])),
                   coefficients = phi, logLik = -fit$value, projected_gradient = score,
                   n = sum(w), n_clusters = if (one) 1L else if (is.null(id)) NA_integer_ else length(unique(id)),
                   reconstructed_panels = cells$reconstructed, boundary = boundary, dist = model$dist,
                   held = setdiff(attr(stats::terms(model$terms), "term.labels"), group),
                   unit = if (one || !is.null(id)) unit_name(if (is.null(cluster)) model$call$cluster else unit),
                   note = paste("Both rows are odds ratios for exceeding any documented well.",
                       "The AFT row forces the cutpoints onto log(well)/scale; the ordinal row",
                       "estimates them. A difference between the rows is a baseline-shape effect,",
                       "not sampling error.")),
              class = "mic_ordinal_contrast")
}

print.mic_ordinal_contrast <- function(x, ...) {
    t <- x$table
    free <- t[2L, , drop = FALSE]
    fitted <- t[1L, , drop = FALSE]
    words <- paste(free$term, c(free$reference, free$comparison))
    with_limits <- function(r) sprintf("%s (%s interval %s to %s)", plain_number(r$odds_ratio), plain_level(r$conf.level),
                                       plain_number(r$conf.low), plain_number(r$conf.high))
    say(sprintf("The odds that an MIC lies above a tested concentration are %s times as high for %s as for %s%s%s.",
                plain_number(free$odds_ratio), words[2L], words[1L],
                sprintf(" (%s interval %s to %s)", plain_level(free$conf.level), plain_number(free$conf.low),
                        plain_number(free$conf.high)),
                if (length(x$held)) sprintf(", with %s held equal", paste(x$held, collapse = ", ")) else ""),
        "The ratio of the odds is taken to be the same at every tested concentration; no other shape is assumed for the MICs.")
    # exp(coefficient/scale) is a ratio of odds for the log-logistic distribution only
    if (is.null(x$dist) || identical(x$dist, "loglogistic")) {
        say(paste0("The fitted model, which assumes the loglogistic shape, gives ", with_limits(fitted), "."),
            "Both use the same isolates, so a difference between the two figures comes from the assumed shape.")
    } else say(sprintf(paste("The fitted model assumes the %s shape, for which the row of the fitted model is no ratio",
                             "of odds; compare the two rows after a loglogistic fit only."), x$dist))
    if (isTRUE(x$boundary)) {
        K <- length(x$wells)
        empty <- which(x$coefficients[2:K] <= 2e-6)
        say(if (length(empty)) sprintf(paste("Caution: the calculation places no isolates at an MIC of %s mg/L. Two tested",
                "concentrations then count as one, and the interval is approximate."),
                paste(format(x$wells[empty + 1L], trim = TRUE, drop0trailing = TRUE), collapse = " and ")) else
            "Caution: the calculation ran to the end of its search range, so these MICs do not fix the odds from both sides.")
    }
    say(unit_words(free$method, x$unit, x$n_clusters))
    print_plain(data.frame(shape = c("fitted model", "none assumed"), odds_ratio = plain_number(t$odds_ratio),
        low = plain_number(t$conf.low), high = plain_number(t$conf.high), uncertainty = t$method, stringsAsFactors = FALSE))
    say(sprintf("%s isolates, tested concentrations %s mg/L%s.", format(x$n, big.mark = ","),
                paste(format(x$wells, trim = TRUE, drop0trailing = TRUE), collapse = ", "),
                if (isTRUE(x$reconstructed_panels)) " as far as the MICs name them (panels gives the whole plate)" else ""))
    invisible(x)
}
