# A two-component model for the upper tail of an MIC distribution.
#
# The fit tables of the rifampicin and gentamicin analyses say the same thing:
# the body of the distribution is described and the top of the plate is not. In
# both, a handful of readings sit above the top well where the fitted model
# expects a fraction of one. A single accelerated failure time component cannot
# hold both, because widening its scale to reach those readings spoils the body.
#
# The model here keeps the body in the AFT component and gives the excess its
# own. Writing P1 for the probability the AFT assigns to a reading's interval,
# the likelihood of a reading that may belong to the second component is
#
#   (1 - pi) P1 + pi P2,
#
# and P1 alone for a reading that may not. Which readings may belong is the
# user's statement about the biology, not something the data decide: in the
# rifampicin analysis only wild-type isolates could carry the high component,
# because the mutant groups are the comparison.
#
# P2 is one of two things. With component = "above_panel" it is degenerate above
# the reading's own top well: a subpopulation that the plate cannot measure, so
# every member of it is recorded as growth at the highest concentration. With
# component = "shift" it is the same AFT shifted by delta on the log scale, with
# the covariate effects shared, which is the two-component fit the gentamicin
# example needs.
#
# What the model cannot do is invent the evidence for itself. If no eligible
# reading lies in the second component's support, pi is identified only at its
# boundary and the fit is refused rather than returned, the same way
# fit_micsurv refuses a location that the readings leave unbounded.

# Interval probability on the log scale. Above the median both endpoints are
# computed in the upper tail, where subtracting two numbers near one would lose
# the difference.
tail_log_interval <- function(zl, zu, dist) {
    family <- aft_score_family(dist)
    upper_tail <- function(z) switch(dist,
        loglogistic = stats::plogis(z, lower.tail = FALSE),
        lognormal = stats::pnorm(z, lower.tail = FALSE),
        weibull = exp(-exp(z)))
    both_high <- is.finite(zl) & zl > 0
    value <- numeric(length(zl))
    value[!both_high] <- family$cdf(zu[!both_high]) - family$cdf(zl[!both_high])
    value[both_high] <- upper_tail(zl[both_high]) - upper_tail(zu[both_high])
    log(pmax(value, .Machine$double.xmin))
}

# log(exp(a) + exp(b)) without overflow, for a mixture of two log probabilities.
log_add <- function(a, b) {
    high <- pmax(a, b)
    low <- pmin(a, b)
    ifelse(is.infinite(high) & high < 0, high, high + log1p(exp(low - high)))
}

tail_mixture_design <- function(formula, data, strata, eligible, count) {
    if (!inherits(formula, "formula") || length(formula) != 3L || !is.data.frame(data))
        stop("Supply a two-sided MIC formula and a data frame.", call. = FALSE)
    # The response is a two-column interval, which model.frame will not carry, so
    # it is evaluated on its own and the design matrix comes from the right side.
    response <- eval(formula[[2L]], data, environment(formula))
    if (is.null(response) || !is.data.frame(response) ||
        !all(c("left", "right") %in% names(response)))
        stop("Use a mic_to_interval() result as the response.", call. = FALSE)
    predictors <- formula
    predictors[[2L]] <- NULL
    frame <- stats::model.frame(predictors, data, na.action = stats::na.fail)
    x <- stats::model.matrix(stats::terms(frame), frame)
    n <- nrow(x)
    if (nrow(response) != n)
        stop("Supply one MIC reading per analysis row.", call. = FALSE)
    weight <- frequency_counts(count, n)
    pick <- function(value, role) {
        if (is.null(value)) return(NULL)
        if (is.character(value) && length(value) == 1L && value %in% names(data)) value <- data[[value]]
        if (length(value) != n) stop("Supply one ", role, " value per analysis row.", call. = FALSE)
        value
    }
    strata <- pick(strata, "strata")
    eligible <- pick(eligible, "eligible")
    if (is.null(eligible)) eligible <- rep(TRUE, n)
    if (!is.logical(eligible) || anyNA(eligible))
        stop("eligible must be a nonmissing logical value per analysis row.", call. = FALSE)
    if (!any(eligible))
        stop("No reading may belong to the second component.", call. = FALSE)
    level <- if (is.null(strata)) rep(1L, n) else match(as.character(strata), unique(as.character(strata)))
    list(x = x, left = response$left, right = response$right, weight = weight,
         eligible = eligible, level = level,
         strata_labels = if (is.null(strata)) NULL else unique(as.character(strata)))
}

# Negative log likelihood and its gradient. Parameters are beta, log scale of the
# first stratum, the log ratio of each further stratum, logit(pi), and for the
# shift component the location offset delta.
tail_mixture_objective <- function(design, dist, component) {
    k <- ncol(design$x)
    strata_count <- max(design$level)
    has_shift <- identical(component, "shift")
    size <- k + strata_count + 1L + as.integer(has_shift)
    family <- aft_score_family(dist)
    log_left <- ifelse(design$left <= 0, -Inf, log(design$left))
    log_right <- log(design$right)
    above <- design$eligible & is.infinite(design$right)
    list(size = size, k = k, strata_count = strata_count, has_shift = has_shift,
         value = function(par) {
        eta <- drop(design$x %*% par[1:k])
        sigma <- tail_mixture_sigma(par, k, strata_count, design$level)
        logit_pi <- par[k + strata_count + 1L]
        pi <- stats::plogis(logit_pi)
        zl <- (log_left - eta) / sigma
        zu <- (log_right - eta) / sigma
        log_p1 <- tail_log_interval(zl, zu, dist)
        if (has_shift) {
            delta <- par[size]
            log_p2 <- tail_log_interval((log_left - eta - delta) / sigma,
                                        (log_right - eta - delta) / sigma, dist)
        } else {
            log_p2 <- ifelse(above, 0, -Inf)
        }
        total <- log_p1
        mix <- design$eligible
        total[mix] <- log_add(log(1 - pi) + log_p1[mix], log(pi) + log_p2[mix])
        -sum(design$weight * total)
    })
}

# A scale per stratum is parameterized as the first stratum's log scale plus a
# log ratio for each further one, so that a single-stratum fit has one scale.
tail_mixture_sigma <- function(par, k, strata_count, level) {
    logs <- par[k + seq_len(strata_count)]
    if (strata_count > 1L) logs[-1L] <- logs[1L] + logs[-1L]
    exp(logs[level])
}

# Starting points for the two-component fit. The likelihood of two groups has more than
# one maximum, so a single start can end at a poor one. The first start is the fit of one
# curve; the others divide the readings at each concentration of the plate into a lower
# and a higher group and take the location of each, the spread within them (in each
# stratum) and the share of the higher one from that division. All are carried on.
tail_mixture_starts <- function(design, dist, has_shift, support, negative) {
    x <- design$x
    w <- design$weight
    used <- w > 0
    left <- ifelse(design$left <= 0, NA, design$left)
    right <- ifelse(is.infinite(design$right), NA, design$right)
    curve <- function(rows) {
        x1 <- x[rows, , drop = FALSE]
        w1 <- w[rows]
        survival::survreg(survival::Surv(left[rows], right[rows], type = "interval2") ~ x1 - 1,
                          weights = w1, dist = dist)
    }
    strata_count <- max(design$level)
    extra <- rep(0, strata_count - 1L)
    # standard deviation and mean of the standard error distribution of each family
    unit_sd <- switch(dist, loglogistic = pi / sqrt(3), lognormal = 1, weibull = pi / sqrt(6))
    unit_mean <- switch(dist, loglogistic = 0, lognormal = 0, weibull = digamma(1))
    constant <- tail_mixture_constant(x)
    base <- curve(which(used))
    share <- stats::qlogis(max(min(support / sum(w), .2), 1e-3))
    first <- c(stats::coef(base), log(base$scale), extra, share, if (has_shift) 2 * log(2))
    if (anyNA(first)) return(list(first))
    others <- list()
    if (has_shift) {
        # a value for each reading: the middle of its interval on the log scale, or half a
        # dilution beyond the end of the plate
        y <- ifelse(is.na(left), log(design$right) - log(2) / 2,
                    ifelse(is.na(right), log(design$left) + log(2) / 2, (log(design$left) + log(design$right)) / 2))
        cuts <- sort(unique(design$left[used & design$left > 0]))
        for (v in cuts) {
            high <- design$left >= v & design$eligible
            part <- sum(w[high]) / sum(w[design$eligible])
            if (part <= 0 || part >= 1) next
            f <- stats::lm.wfit(cbind(x, high)[used, , drop = FALSE], y[used], w[used])
            b <- f$coefficients
            if (anyNA(b) || b[length(b)] <= 0) next
            at <- design$level[used]
            spread <- vapply(seq_len(strata_count), function(s)
                sqrt(sum((w[used] * f$residuals^2)[at == s]) / sum(w[used][at == s])), numeric(1)) / unit_sd
            spread <- log(pmax(spread, .1))
            beta <- b[-length(b)]
            if (!is.null(constant)) beta <- beta - unit_mean * exp(spread[1L]) * constant
            others[[length(others) + 1L]] <- unname(c(beta, spread[1L], spread[-1L] - spread[1L],
                                                      stats::qlogis(part), b[length(b)]))
        }
    } else {
        # the lower group without the readings above the plate
        rows <- which(used & !(design$eligible & is.infinite(design$right)))
        body <- tryCatch(suppressWarnings(curve(rows)), error = function(e) NULL)
        part <- min(max(support / sum(w[design$eligible]), 1e-3), 1 - 1e-3)
        if (!is.null(body) && !anyNA(stats::coef(body)) && is.finite(body$scale) && body$scale > 0)
            others[[1L]] <- unname(c(stats::coef(body), log(body$scale), extra, stats::qlogis(part)))
    }
    if (length(others)) others <- others[is.finite(vapply(others, negative, numeric(1)))]
    c(list(first), others)
}

# The coefficients that add one to the location of every isolate, NULL when the design has
# none: the intercept, or all levels of a factor written without one.
tail_mixture_constant <- function(x) {
    b <- qr.coef(qr(x), rep(1, nrow(x)))
    b[is.na(b)] <- 0
    if (max(abs(x %*% b - 1)) < 1e-8) unname(b) else NULL
}

# With every isolate eligible, two groups fitted as (share, shift) and as (1 - share, -shift)
# are the same model. The second group is the higher one, so a negative shift is turned over.
tail_mixture_relabel <- function(fit, design, k, strata_count, negative, hessian = TRUE) {
    par <- fit$par
    size <- length(par)
    constant <- tail_mixture_constant(design$x)
    if (par[size] >= 0 || !all(design$eligible) || is.null(constant)) return(fit)
    par[seq_len(k)] <- par[seq_len(k)] + par[size] * constant
    par[k + strata_count + 1L] <- -par[k + strata_count + 1L]
    par[size] <- -par[size]
    fit$par <- par
    if (hessian) fit$hessian <- stats::optimHess(par, negative)
    fit
}

# The best of the fits from the starting points. Of equally good fits the first is kept,
# the one from the usual start.
tail_mixture_optimum <- function(design, dist, has_shift, support, negative, start = NULL, control = list(), hessian = TRUE) {
    starts <- if (is.null(start)) tail_mixture_starts(design, dist, has_shift, support, negative) else list(start)
    tried <- lapply(starts, function(from) tryCatch({
        f <- stats::optim(from, negative, method = "Nelder-Mead",
                          control = utils::modifyList(list(maxit = 4000L, reltol = 1e-12), control))
        stats::optim(f$par, negative, method = "BFGS", hessian = hessian,
                     control = utils::modifyList(list(maxit = 2000L, reltol = 1e-12), control))
    }, error = function(e) e))
    good <- !vapply(tried, inherits, logical(1), "error")
    if (!any(good)) stop(tried[[1L]])
    value <- vapply(tried[good], function(f) f$value, numeric(1))
    tried[good][[which(value <= min(value) + 1e-6)[1L]]]
}

mic_tail_mixture <- function(formula, data, dist = c("loglogistic", "lognormal", "weibull"),
                             component = c("above_panel", "shift"), eligible = NULL,
                             strata = NULL, count = NULL, start = NULL,
                             control = list(maxit = 2000L), min_support = 5) {
    if (!is.numeric(min_support) || length(min_support) != 1L || is.na(min_support) || min_support < 0)
        stop("min_support must be one nonnegative number.", call. = FALSE)
    dist <- match.arg(dist)
    component <- match.arg(component)
    design <- tail_mixture_design(formula, data, strata, eligible, count)
    k <- ncol(design$x)
    strata_count <- max(design$level)
    has_shift <- identical(component, "shift")
    size <- k + strata_count + 1L + as.integer(has_shift)
    log_left <- ifelse(design$left <= 0, -Inf, log(design$left))
    log_right <- log(design$right)
    above <- is.infinite(design$right)

    # Identification. The second component needs readings of its own.
    support <- if (has_shift) sum(design$weight[design$eligible]) else
        sum(design$weight[design$eligible & above])
    if (!has_shift) {
        if (support == 0)
            stop(structure(class = c("micsurv_tail_unidentified", "error", "condition"),
                 list(message = paste("No eligible reading lies above its top well, so the share of",
                      "the second component is identified only at zero. Fit the single-component",
                      "model instead."), call = NULL)))
        if (support == sum(design$weight[design$eligible]))
            stop(structure(class = c("micsurv_tail_unidentified", "error", "condition"),
                 list(message = paste("Every eligible reading lies above its top well, so the second",
                      "component and the first cannot be told apart."), call = NULL)))
    }

    negative <- tail_mixture_objective(design, dist, component)$value
    if (!is.null(start) && length(start) != size) stop("start must have ", size, " values.", call. = FALSE)
    fit <- tail_mixture_optimum(design, dist, has_shift, support, negative, start, control)
    if (has_shift) fit <- tail_mixture_relabel(fit, design, k, strata_count, negative)
    par <- fit$par
    share <- unname(stats::plogis(par[k + strata_count + 1L]))
    # The isolates that carry the second component: those above the top well, or for a
    # shifted group the number the fit puts in the smaller of the two.
    cue_support <- if (has_shift) support * min(share, 1 - share) else support
    status <- "ok"
    reason <- ""
    if (fit$convergence != 0L) {
        status <- "not_converged"
        reason <- "The optimizer did not converge; treat the estimates as provisional."
    } else if (share < 1e-4 || share > 1 - 1e-4) {
        status <- "boundary_share"
        reason <- if (has_shift) "The estimated share of the second component is at its boundary."
            else paste("No more isolates lie above the plate than one group gives.",
                       'A second group that the plate measures is looked for with component = "shift".')
    } else if (cue_support < min_support) {
        # A fitted share is not evidence of a subpopulation when a handful of
        # readings carry it. This is a reporting cue, like the cluster counts in
        # cluster_contrast: the fit is returned and the count travels with it.
        status <- "thin_support"
        reason <- if (has_shift) sprintf("The smaller group holds about %s isolate(s), so its share and distance rest on them alone.",
                                         format(round(cue_support, 1)))
            else sprintf(paste("Only %s reading(s) lie above the top well, so the second",
                               "component rests on them alone."), format(cue_support))
    }
    covariance <- tryCatch(solve(fit$hessian), error = function(e) NULL)
    if (is.null(covariance) || any(!is.finite(covariance)) || any(diag(covariance) < 0)) {
        covariance <- NULL
        if (identical(status, "ok")) {
            status <- "singular_information"
            reason <- "The information matrix is singular; standard errors are unavailable."
        }
    }
    names(par) <- c(colnames(design$x),
                    if (strata_count == 1L) "Log(scale)" else
                        c("Log(scale)", paste0("Log(scale ratio) ", design$strata_labels[-1])),
                    "logit(share)", if (has_shift) "shift")
    if (!is.null(covariance)) dimnames(covariance) <- list(names(par), names(par))
    sigma <- tail_mixture_sigma(par, k, strata_count, design$level)
    structure(list(coefficients = par[seq_len(k)], scale = unname(unique(sigma)), share = share,
                   shift = if (has_shift) unname(par[size]) else NA_real_,
                   par = par, vcov = covariance, loglik = -fit$value, convergence = fit$convergence,
                   status = status, reason = reason, dist = dist, component = component,
                   n = sum(design$weight), n_eligible = sum(design$weight[design$eligible]),
                   n_in_support = support, design = design, strata_labels = design$strata_labels,
                   formula = formula, call = match.call()),
              class = "micsurv_tail_mixture")
}

# The MIC50 of each group of isolates for every combination of the predictors
tail_mixture_medians <- function(x) {
    d <- x$design
    k <- ncol(d$x)
    centre <- if (identical(x$dist, "weibull")) log(log(2)) else 0
    # the spread moves the median of a Weibull curve only
    key <- paste(apply(d$x, 1L, paste, collapse = " "), if (centre != 0) d$level else 1L)
    first <- which(!duplicated(key))
    sigma <- tail_mixture_sigma(x$par, k, max(d$level), d$level)
    low <- drop(d$x[first, , drop = FALSE] %*% x$coefficients) + centre * sigma[first]
    label <- apply(d$x[first, , drop = FALSE], 1L, function(v) {
        on <- setdiff(colnames(d$x)[v == 1], "(Intercept)")
        if (length(on)) paste(on, collapse = ", ") else "first level"
    })
    if (centre != 0 && max(d$level) > 1L) label <- paste(label, x$strata_labels[d$level[first]], sep = ", ")
    # isolates that cannot belong to the second group have no MIC50 there
    member <- key[first] %in% key[d$eligible]
    list(label = label, first = exp(low), second = ifelse(member, exp(low + x$shift), NA_real_),
         simple = all(d$x[first, ] %in% 0:1))
}

print.micsurv_tail_mixture <- function(x, ...) {
    d <- x$design
    num <- function(v) format(signif(v, 3), scientific = FALSE, trim = TRUE, big.mark = ",", drop0trailing = TRUE)
    ends <- c(d$left[d$left > 0], d$right[is.finite(d$right)])
    lowest <- min(ends)
    highest <- max(ends)
    outside <- function(v) !is.na(v) & (v > highest | v < lowest)
    mic <- function(v) ifelse(v > highest, paste0("above ", num(highest), " mg/L, the highest concentration tested"),
        ifelse(v < lowest, paste0("below ", num(lowest), " mg/L, the lowest concentration tested"), paste(num(v), "mg/L")))
    short <- function(v) ifelse(is.na(v), "-", ifelse(v > highest, paste0(">", num(highest)), ifelse(v < lowest, paste0("<", num(lowest)), num(v))))
    pct <- sprintf("%.1f%%", 100 * x$share)
    whole <- function(v) format(v, big.mark = ",", scientific = FALSE, trim = TRUE)
    of <- if (x$n_eligible < x$n) sprintf("of the %s isolates that can belong to a second group", whole(x$n_eligible)) else "of the isolates"
    m <- tail_mixture_medians(x)
    one <- length(m$first) == 1L
    none <- identical(x$status, "boundary_share")
    if (identical(x$component, "above_panel")) {
        if (none) mdc_say("The model finds no second group of isolates above the plates: no more isolates lie above the highest concentration than one group gives.")
        else mdc_say(if (x$n_eligible < x$n) paste0("Of the ", whole(x$n_eligible), " isolates that can belong to a second group the model puts ", pct) else
            paste0("The model puts ", pct, " of the isolates"), " in a second group that lies above the highest concentration of its plate, so its MICs are not measured.",
            if (one) paste0(" MIC50 of the other isolates: ", mic(m$first), "."))
        if (none && one) mdc_say("MIC50 of the isolates: ", mic(m$first), ".")
        far <- FALSE
    } else if (none) {
        mdc_say("The model finds one group of isolates only; the second one is empty (", pct, " ", of, ").")
        far <- FALSE
    } else {
        higher <- x$shift >= 0
        way <- if (higher) c("higher", "lower") else c("lower", "higher")
        times <- exp(abs(x$shift))
        # one pair of MIC50 inside the range fixes the distance, which all isolates share
        far <- all(is.na(m$second) | outside(m$first) | outside(m$second))
        steps <- sprintf("%.1f twofold dilutions", abs(x$shift) / log(2))
        mdc_say("The model divides the isolates into two groups: ", pct, " ", of, " are in the group with ", way[1L], " MICs",
            if (!far) paste0("; they are ", num(times), " times ", way[1L], " (", steps, ") than those of the other group"), ".")
        if (one) mdc_say("MIC50 calculated by the model: ", mic(m$first), if (outside(m$first)) ",", " in the group with ", way[2L], " MICs and ",
            mic(m$second), if (outside(m$second)) ",", " in the group with ", way[1L], " MICs.")
        if (far) mdc_say("An MIC50 outside the tested range is not measured, so the distance between the groups in the model",
            if (is.finite(times)) paste0(" (", num(times), " times, ", steps, ")"), " rests on the shape assumed for the model.")
    }
    if (!one) {
        shift <- identical(x$component, "shift") && !none
        if (m$simple && length(m$first) <= 6L) {
            out <- data.frame(isolates = m$label, short(m$first))
            names(out)[2L] <- if (shift) paste0("MIC50_", way[2L], "_group") else "MIC50"
            if (shift) out[[paste0("MIC50_", way[1L], "_group")]] <- short(m$second)
            cat("MIC50 calculated by the model (mg/L)\n")
            print(out, row.names = FALSE, right = FALSE)
            if ("first level" %in% m$label) mdc_say("first level: the first level of every predictor.")
        } else {
            # values on one side of the tested range all read the same
            span <- function(v) paste(unique(short(range(v, na.rm = TRUE))), collapse = " to ")
            mdc_say("MIC50 calculated by the model, over the ", length(m$first), " combinations of the predictors: ",
                span(m$first), " mg/L", if (shift) paste0(" in the group with ", way[2L], " MICs, ", span(m$second), " mg/L in the other"), ".")
        }
    }
    # A cue on the fit travels with the numbers; its short name is the element status.
    if (!identical(x$status, "ok") && !none) mdc_say("Caution (", x$status, "): ", switch(x$status,
        thin_support = if (identical(x$component, "above_panel")) sprintf("only %s isolate(s) lie above the highest concentration of their plate, so the second group rests on them alone.",
            whole(x$n_in_support)) else sub("^The", "the", x$reason),
        not_converged = "the calculation did not reach its end; treat the numbers as provisional.",
        singular_information = "these MICs do not fix all the numbers of the model, so it has no standard errors.", x$reason))
    if (!none) mdc_say("The division alone does not prove that there are two groups; mic_tail_mixture_test() tests it.")
    mdc_say("Model: ", x$dist, ", spread (scale) ", paste(signif(x$scale, 4), collapse = ", "), ", log-likelihood ", sprintf("%.2f", x$loglik), ", ",
        whole(x$n), " isolates.")
    invisible(x)
}

# The one-component fit on the design of a mixture: its negative log likelihood is value.
# At a scale far too narrow most readings have no probability and the search does not move,
# so it starts from the survival fit of one curve as well as from start, and the better
# of the two is kept.
tail_mixture_single <- function(design, dist, start) {
    k <- ncol(design$x)
    strata_count <- max(design$level)
    log_left <- ifelse(design$left <= 0, -Inf, log(design$left))
    log_right <- log(design$right)
    single <- function(par) {
        eta <- drop(design$x %*% par[1:k])
        sigma <- tail_mixture_sigma(c(par, 0), k, strata_count, design$level)
        -sum(design$weight * tail_log_interval((log_left - eta) / sigma, (log_right - eta) / sigma, dist))
    }
    used <- design$weight > 0
    x1 <- design$x[used, , drop = FALSE]
    w1 <- design$weight[used]
    curve <- tryCatch(suppressWarnings(survival::survreg(survival::Surv(ifelse(design$left <= 0, NA, design$left)[used],
        ifelse(is.infinite(design$right), NA, design$right)[used], type = "interval2") ~ x1 - 1, weights = w1, dist = dist)),
        error = function(e) NULL)
    starts <- list(start)
    if (!is.null(curve) && !anyNA(stats::coef(curve)) && is.finite(curve$scale) && curve$scale > 0)
        starts <- c(list(unname(c(stats::coef(curve), log(curve$scale), rep(0, strata_count - 1L)))), starts)
    tried <- lapply(starts, function(from) tryCatch(
        stats::optim(from, single, method = "BFGS", control = list(maxit = 2000L, reltol = 1e-12)), error = function(e) NULL))
    tried <- tried[!vapply(tried, is.null, logical(1))]
    if (!length(tried)) stop("The one-component model could not be fitted.", call. = FALSE)
    tried[[which.min(vapply(tried, function(f) f$value, numeric(1)))]]
}

# Isolates drawn from the one-component fit and read on their own plates. panel holds the
# concentrations of each row; isolates of one row and one reading are counted together.
tail_mixture_draw <- function(design, dist, par, panel) {
    k <- ncol(design$x)
    # rows that differ in nothing the draw uses are one row
    same <- paste(match(panel, unique(panel)), design$level, design$eligible, apply(design$x, 1L, paste, collapse = " "))
    head <- which(!duplicated(same))
    w <- as.integer(round(tapply(design$weight, factor(same, same[head]), sum)))
    design <- list(x = design$x[head, , drop = FALSE], weight = w, eligible = design$eligible[head], level = design$level[head],
                   strata_labels = design$strata_labels)
    panel <- panel[head]
    row <- rep(seq_along(w), w)
    u <- stats::runif(length(row))
    z <- switch(dist, loglogistic = stats::qlogis(u), lognormal = stats::qnorm(u), weibull = log(-log1p(-u)))
    sigma <- tail_mixture_sigma(c(par, 0), k, max(design$level), design$level)
    latent <- drop(design$x %*% par[1:k])[row] + sigma[row] * z
    left <- numeric(length(row))
    right <- rep(Inf, length(row))
    for (p in unique(panel)) {
        at <- which(vapply(panel, identical, logical(1), p)[row])
        cell <- findInterval(latent[at], log(p), left.open = TRUE)
        left[at] <- c(0, p)[cell + 1L]
        right[at] <- c(p, Inf)[cell + 1L]
    }
    key <- paste(row, left)
    first <- which(!duplicated(key))
    out <- design
    out$x <- design$x[row[first], , drop = FALSE]
    out$left <- left[first]
    out$right <- right[first]
    out$weight <- as.numeric(table(factor(key, key[first])))
    out$eligible <- design$eligible[row[first]]
    out$level <- design$level[row[first]]
    out
}

# The likelihood ratio against the one-component fit on the same rows. For the
# component above the plate the share alone is added, at the boundary of its range, so
# the reference distribution is the even mixture of a point mass at zero and the
# chi-square on one degree of freedom. The shifted component adds the share and the
# distance, and the distance means nothing when the share is zero. No chi-square is
# exact there: on one degree of freedom the test found a second group in a sixth to a
# third of simulated samples without one, on two in 3 to 8 of 100. n_boot draws from the
# one-component fit, read on the plates of the isolates, give the reference directly.
mic_tail_mixture_test <- function(object, n_boot = 0L, seed = NULL, panel = NULL, ...) {
    if (!inherits(object, "micsurv_tail_mixture"))
        stop("Supply a mic_tail_mixture() fit.", call. = FALSE)
    if (!is_count(n_boot) || (n_boot > 0L && n_boot < 99L))
        stop("n_boot must be 0 or at least 99 draws.", call. = FALSE)
    design <- object$design
    k <- ncol(design$x)
    has_shift <- identical(object$component, "shift")
    from <- object$par[seq_len(k + max(design$level))]
    # the one-component fit starts from its own optimum too, when that is the better one
    constant <- tail_mixture_constant(design$x)
    if (has_shift && !is.null(constant)) from[seq_len(k)] <- from[seq_len(k)] + object$share * object$shift * constant
    fit <- tail_mixture_single(design, object$dist, from)
    statistic <- max(0, 2 * (object$loglik + fit$value))
    df <- if (has_shift) 2L else 1L
    p <- if (statistic == 0) 1 else (if (has_shift) 1 else 0.5) * stats::pchisq(statistic, df, lower.tail = FALSE)
    note <- if (has_shift) paste("Chi-square on two degrees of freedom, for the share and the shift; approximate.",
                                 "Set n_boot for a p value from simulation on these plates.")
            else "Boundary null; the p value halves the one-degree-of-freedom chi-square."
    if (!has_shift && identical(object$status, "thin_support"))
        note <- paste(note, "With so few readings above the plate it tends to be too small.")
    if (n_boot > 0L) {
        panel <- tail_mixture_panel(panel, design)
        if (!is.null(seed)) {
            if (!is_count(seed)) stop("seed must be a nonnegative integer.", call. = FALSE)
            had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            if (had) old <- get(".Random.seed", envir = .GlobalEnv)
            on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv)
                    else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
            set.seed(seed)
        }
        drawn <- vapply(seq_len(n_boot), function(i) {
            d <- tail_mixture_draw(design, object$dist, fit$par, panel)
            above <- sum(d$weight[d$eligible & is.infinite(d$right)])
            if (!has_shift && above == 0) return(0)                # no reading for a second group
            tryCatch({
                two <- tail_mixture_optimum(d, object$dist, has_shift, if (has_shift) sum(d$weight[d$eligible]) else above,
                                            tail_mixture_objective(d, object$dist, object$component)$value, hessian = FALSE)
                2 * (tail_mixture_single(d, object$dist, fit$par)$value - two$value)
            }, error = function(e) NA_real_)
        }, numeric(1))
        done <- sum(!is.na(drawn))
        if (done < .9 * n_boot) stop("Fewer than nine in ten of the simulated samples could be fitted.", call. = FALSE)
        # a sample that could not be fitted counts against the second group
        p <- (1 + sum(is.na(drawn) | drawn >= statistic - 1e-6)) / (n_boot + 1)
        df <- NA_integer_
        note <- sprintf("p value from %d samples simulated without a second group, on the plates of these isolates.", as.integer(n_boot))
    }
    structure(data.frame(statistic = statistic, df = df, p_value = p,
                         loglik_one_component = -fit$value, loglik_two_components = object$loglik,
                         note = note, component = object$component, stringsAsFactors = FALSE),
              class = c("mic_tail_mixture_test", "data.frame"))
}

print.mic_tail_mixture_test <- function(x, ...) {
    # several results in one table, or a part of one, print as a table
    if (nrow(x) != 1L || !all(c("df", "p_value", "note", "component") %in% names(x))) {
        print.data.frame(x, ...)
        return(invisible(x))
    }
    p <- mdc_p(x$p_value)
    shown <- x$p_value < .05
    mdc_say(if (identical(x$component, "shift"))
        (if (shown) paste0("Two groups of isolates describe the MICs better than one (", p, ").") else
            paste0("The MICs do not show a second group of isolates (", p, ")."))
        else if (shown) paste0("More isolates lie above the plates than one group of isolates gives (", p, "), which points to a second group with MICs above the plates.")
        else paste0("The MICs do not show a second group of isolates above the plates (", p, ")."))
    mdc_say(if (is.na(x$df)) sub("^p value", "p comes", x$note)
        else if (identical(x$component, "shift")) "p is approximate; n_boot = 999 calculates it by simulation on these plates."
        else paste0("p comes from a large-sample rule for the likelihoods of the two models.",
            if (grepl("too small", x$note, fixed = TRUE)) " With so few isolates above the plates it tends to be too small; n_boot = 999 calculates it by simulation."))
    invisible(x)
}

# The concentrations of each row for the simulation: given, or the ones at which the
# readings end when every reading decides all of them, that is when there is one plate.
tail_mixture_panel <- function(panel, design) {
    n <- length(design$left)
    ends <- sort(unique(c(design$left[design$left > 0], design$right[is.finite(design$right)])))
    if (is.null(panel)) {
        one <- all(vapply(ends, function(v) all(design$left >= v | design$right <= v), logical(1)))
        if (!one) stop("The isolates were read on different plates. Give panel, a list with the concentrations for each row.",
                       call. = FALSE)
        panel <- ends
    }
    if (is.numeric(panel)) panel <- rep(list(panel), n)
    if (!is.list(panel) || length(panel) != n || !all(vapply(panel, function(p) is.numeric(p) && length(p) &&
            all(is.finite(p)) && all(p > 0), logical(1))))
        stop("panel must be the concentrations of the plate, or a list with those of each row.", call. = FALSE)
    lapply(panel, function(p) sort(unique(as.numeric(p))))
}
