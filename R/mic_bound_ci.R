# Resampling uncertainty for the sample-compatible quantile bounds.
#
# mic_quantile_bounds() returns what the dilution intervals alone permit for a
# quantile of the sample in hand. Those endpoints are statistics, so they move
# with the sample, and a reader who is told only the sample bounds cannot tell
# whether a different sample of the same design would have given the same ones.
#
# The limits here resample whole clusters (or readings when no cluster column
# is given) and take the alpha/2 quantile of the resampled lower endpoints and
# the 1-alpha/2 quantile of the resampled upper endpoints, each as one of the
# resampled values, with the rank rounded outwards. They are confidence
# limits for the identification set, not for a point inside it: the set itself
# is what the measurements determine, and no amount of resampling narrows it.
# For a ratio of two groups' bounds the same rule applies to the ratio of the
# ordered endpoints, which is why a lower limit can be below one even when the
# sample lower bound exceeds it.
mic_quantile_bound_ci <- function(bounds, probs = c(.5, .9), count = NULL, cluster = NULL,
                                  group = NULL, reference = NULL, comparison = NULL,
                                  n_boot = 999L, seed = NULL, conf.level = .95) {
    cluster_name <- if (!is.null(cluster)) argument_name(substitute(cluster))
    mdc_probs(probs)
    check_conf_level(conf.level)
    if (!is.data.frame(bounds)) stop("Supply a data frame of MIC bounds.", call. = FALSE)
    if (!is_count(n_boot) || n_boot < 2L)
        stop("Supply n_boot of at least two draws.", call. = FALSE)
    n <- nrow(bounds)
    w <- frequency_counts(count, n)
    if (!is.null(cluster) && (!is.atomic(cluster) || !is.null(dim(cluster)) || length(cluster) != n ||
        anyNA(cluster)))
        stop("Supply one nonmissing cluster ID per row of bounds.", call. = FALSE)
    arms <- list(all = rep(TRUE, n))
    if (!is.null(group)) {
        if (!is.atomic(group) || !is.null(dim(group)) || length(group) != n)
            stop("Supply one group label per row of bounds.", call. = FALSE)
        if (is.null(reference) || is.null(comparison))
            stop("Supply reference and comparison labels with group.", call. = FALSE)
        if (identical(as.character(reference), as.character(comparison)))
            stop("reference and comparison must name two different groups.", call. = FALSE)
        label <- as.character(group)
        arms <- list(reference = label == as.character(reference),
                     comparison = label == as.character(comparison))
        if (!all(vapply(arms, function(at) any(at & w > 0), logical(1))))
            stop("Both groups need positive frequency.", call. = FALSE)
    }
    estimate <- function(at, weight) {
        keep <- which(at & weight > 0)
        if (!length(keep)) stop("An arm lost every reading in this draw.", call. = FALSE)
        mdc_quantiles(mdc_intervals(bounds, keep), weight[keep], probs, sum(weight[keep]))
    }
    observed <- lapply(arms, estimate, weight = w)
    one <- !is.null(cluster) && one_unit(cluster[w > 0])
    if (one) cluster <- NULL
    # Without clusters every isolate is a unit, also when a row stands for several.
    single <- if (is.null(cluster)) rep(seq_len(n), w)
    units <- if (is.null(cluster)) single else
        split(which(w > 0), factor(as.character(cluster[w > 0]), levels = unique(as.character(cluster[w > 0]))))
    G <- length(units)
    if (G < 2L) stop("Resampling needs at least two independent units.", call. = FALSE)
    if (!is.null(seed)) {
        if (!is_count(seed)) stop("seed must be a nonnegative integer.", call. = FALSE)
        had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had) old <- get(".Random.seed", envir = .GlobalEnv)
        on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv)
                else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
        set.seed(seed)
    }
    draws <- vector("list", n_boot)
    errors <- rep(NA_character_, n_boot)
    for (i in seq_len(n_boot)) {
        drawn <- tabulate(unlist(units[sample.int(G, G, replace = TRUE)], use.names = FALSE), n)
        value <- tryCatch(lapply(arms, estimate, weight = if (is.null(cluster)) drawn else drawn * w), error = function(e) conditionMessage(e))
        if (is.character(value)) errors[i] <- value else draws[[i]] <- value
    }
    failed <- which(!is.na(errors))
    if (length(failed)) warning(sprintf("%d of %d draws failed; see failures.", length(failed), n_boot),
                                call. = FALSE)
    ok <- which(is.na(errors))
    if (length(ok) < 2L) stop("Fewer than two draws succeeded.", call. = FALSE)
    alpha <- 1 - conf.level
    # A limit is one of the resampled values, so it is a tested concentration. The rank is
    # rounded outwards: a value between two concentrations is one that no plate reports.
    lower_limit <- function(values) sort(values)[max(1, floor((length(values) + 1) * alpha / 2 + 1e-9))]
    upper_limit <- function(values) sort(values)[min(length(values), ceiling((length(values) + 1) * (1 - alpha / 2) - 1e-9))]
    rows <- list()
    for (arm in names(arms)) {
        for (j in seq_along(probs)) {
            low <- vapply(draws[ok], function(d) d[[arm]]$lower[j], numeric(1))
            high <- vapply(draws[ok], function(d) d[[arm]]$upper[j], numeric(1))
            rows[[length(rows) + 1L]] <- data.frame(target = arm, prob = probs[j],
                lower = observed[[arm]]$lower[j], upper = observed[[arm]]$upper[j],
                ci_lower = lower_limit(low), ci_upper = upper_limit(high),
                n = observed[[arm]]$n[j], stringsAsFactors = FALSE)
        }
    }
    if (!is.null(group)) {
        for (j in seq_along(probs)) {
            # The identified ratio runs from comparison lower over reference upper
            # to comparison upper over reference lower, with 0 and Inf as open ends.
            ratio <- function(d) c(d$comparison$lower[j] / d$reference$upper[j],
                                   d$comparison$upper[j] / d$reference$lower[j])
            point <- ratio(observed)
            low <- vapply(draws[ok], function(d) ratio(d)[1L], numeric(1))
            high <- vapply(draws[ok], function(d) ratio(d)[2L], numeric(1))
            rows[[length(rows) + 1L]] <- data.frame(target = "ratio", prob = probs[j],
                lower = point[1L], upper = point[2L],
                ci_lower = lower_limit(low), ci_upper = upper_limit(high),
                n = sum(observed$reference$n[j], observed$comparison$n[j]), stringsAsFactors = FALSE)
        }
    }
    table <- do.call(rbind, rows)
    rownames(table) <- NULL
    # The values as a laboratory writes them; a ratio has no such form
    table$mic <- NA_character_
    for (arm in names(arms)) {
        k <- table$target == arm
        used <- mdc_intervals(bounds, which(arms[[arm]] & w > 0))
        table$mic[k] <- pw_mic(table$lower[k], table$upper[k], pw_seen(used$left, used$right, table$lower[k], table$upper[k]))
    }
    structure(list(table = table, conf.level = conf.level, requested = as.integer(n_boot),
                   successful = length(ok), n_units = G, clustered = !is.null(cluster),
                   failures = data.frame(replicate = failed, reason = errors[failed]),
                   note = paste("The limits show how far these values could move if other",
                       if (is.null(cluster)) "isolates" else "groups of isolates",
                       "of the same kind had been tested. They do not make the values more exact than",
                       "the tested concentrations allow."),
                   reference = if (!is.null(group)) as.character(reference),
                   comparison = if (!is.null(group)) as.character(comparison), cluster = cluster_name, one_unit = one),
              class = "mic_quantile_bound_ci")
}

# The column behind an argument such as d$farm, for the printed text
argument_name <- function(e) {
    if (is.name(e)) return(as.character(e))
    if (is.call(e) && length(e) > 2L && is.name(e[[1L]])) {
        f <- as.character(e[[1L]])
        if (f == "$") return(as.character(e[[3L]]))
        if (f == "[[" && is.character(e[[3L]])) return(e[[3L]])
        # d$farm[rows] is still the column, but in d[, "farm"] d is the table
        if (f == "[" && length(e) == 3L) return(argument_name(e[[2L]]))
    }
    NULL
}

# How many times the MIC of the second group is that of the first. Both ends are
# open, because each value lies above the lower end of its own interval.
ratio_text <- function(low, high) {
    vapply(seq_along(low), function(i) {
        a <- low[i]
        b <- high[i]
        if (a <= 0 && is.infinite(b)) return("not limited")
        paste(c(if (a > 0) paste("more than", pw_number(a, 3L)),
                if (is.finite(b)) paste("less than", pw_number(b, 3L))), collapse = " and ")
    }, character(1))
}

print.mic_quantile_bound_ci <- function(x, ...) {
    t <- x$table
    level <- paste0(format(100 * x$conf.level), "%")
    size <- function(target) pw_isolates(t$n[t$target == target][1L])
    if ("all" %in% t$target) {
        pw_say(pw_list(paste(pw_quantile(t$prob), "is", pw_unit(t$mic))), " in ", size("all"), ", from the MICs alone.")
    } else for (p in unique(t$prob)) {
        name <- pw_quantile(p)
        a <- t[t$target == "reference" & t$prob == p, ][1L, ]
        b <- t[t$target == "comparison" & t$prob == p, ][1L, ]
        r <- t[t$target == "ratio" & t$prob == p, ][1L, ]
        first <- paste0(name, " is ", pw_unit(a$mic), " in ", x$reference, " (", size("reference"), ") and ", pw_unit(b$mic),
                        " in ", x$comparison, " (", size("comparison"), ")")
        # What do the two values, and the limits of their ratio, say?
        now <- if (r$lower <= 0 && is.infinite(r$upper)) "; the MICs do not limit how many times they differ." else
            if (r$lower >= 1) paste0(": higher in ", x$comparison, if (r$lower > 1 || is.finite(r$upper))
                paste0(", ", ratio_text(r$lower, r$upper), " times"), ".") else
            if (r$upper <= 1) paste0(": lower in ", x$comparison, if (r$upper < 1 || r$lower > 0)
                paste0(", ", ratio_text(r$lower, r$upper), " times"), ".") else
            "; the MICs do not show which of the two is higher."
        draws <- if (r$lower >= 1 || r$upper <= 1) {
            if ((r$lower >= 1 && r$ci_lower >= 1) || (r$upper <= 1 && r$ci_upper <= 1))
                paste0(" The ", level, " limits agree with this.")
            else paste0(" The ", level, " limits also allow no difference or the opposite.")
        }
        pw_say(first, now, draws)
    }
    for (v in pw_mic_notes(t$mic)) pw_say(v)
    cat("\n")
    ratio <- t$target == "ratio"
    ends <- pw_mic(t$ci_lower, t$ci_upper)
    who <- if ("all" %in% t$target) t$target else
        c(reference = x$reference, comparison = x$comparison,
          ratio = paste(x$comparison, "/", x$reference))[t$target]
    tab <- data.frame(pw_quantile(t$prob), unname(who), ifelse(ratio, ratio_text(t$lower, t$upper), t$mic),
                      ifelse(ratio, ratio_text(t$ci_lower, t$ci_upper), ends), pw_number(t$n))
    names(tab) <- c("quantile", "group", "MIC (mg/L)", paste(level, "limits"), "isolates")
    if (any(ratio)) names(tab)[3L] <- "MIC (mg/L) or times"
    pw_table(tab[order(match(t$prob, unique(t$prob))), ], ...)
    if (any(grepl(" to ", ends[!ratio], fixed = TRUE)) && !any(grepl(" to ", t$mic, fixed = TRUE)))
        pw_say(pw_range_note, ".")
    pw_say("Limits from ", if (x$successful < x$requested) paste(x$successful, "usable of "), x$requested, " random draws of ",
           if (!x$clustered) "the isolates" else paste0("whole groups of isolates (", x$n_units, " ",
               if (is.null(x$cluster)) "clusters" else paste("values of", x$cluster), ")"), ". ", x$note)
    if (isTRUE(x$one_unit)) pw_say(one_unit_words(x$cluster))
    invisible(x)
}
