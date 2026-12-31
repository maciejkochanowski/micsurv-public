# A series of periods (years): compare every period with the one before, and say
# of each change whether the next period keeps it.
#
# Readings of one period can sit one dilution higher or lower than those of its
# neighbours and come back in the following period. Such a swing is a difference
# between two periods as much as a lasting change is, and the comparison of two
# periods cannot tell them apart; the period after can.
#
# Each period is compared with the one before by mic_cutoff_scan(). A change is
#   kept      when the next period still differs from the period before the
#             change, at the same concentration and in the same direction, and
#             has not moved back from the period of the change;
#   partly    when it still differs from the period before and has also moved
#             back from the period of the change: it lies between the two;
#   returned  when it no longer differs from the period before and has moved
#             back from the period of the change;
#   open      when the next period settles none of these;
#   last      when no later period has that concentration decided.
# The status comes from the first later period. Every later period is then asked
# the first question again; a change with two or more later periods is lasting
# when each of them still differs from the period before the change.
# The same is done for recorded categories, if given, with the boundaries between
# categories in the place of concentrations.

series_pair <- function(bounds, period, strata, a, b, n_perm, conf.level, seed, cluster = NULL, margin = NULL) {
    i <- period == a | period == b
    g <- factor(ifelse(period[i] == a, "before", "after"), levels = c("before", "after"))
    tryCatch(cutoff_scan(bounds[i, , drop = FALSE], g, strata = if (is.null(strata)) NULL else strata[i],
                         n_perm = n_perm, conf.level = conf.level, seed = seed,
                         cluster = if (is.null(cluster)) NULL else cluster[i], margin = margin, keep_unit = TRUE),
             error = function(e) conditionMessage(e))
}

series_at <- function(scan, cutoff) {
    if (is.character(scan)) return(NULL)
    k <- which(abs(scan$table$cutoff - cutoff) <= 1e-8 * cutoff)
    if (!length(k) || is.na(scan$table$p_single[k[1L]])) return(NULL)
    scan$table[k[1L], , drop = FALSE]
}

series_run <- function(bounds, period, strata, periods, n_perm, conf.level, seed, record,
                       cluster = NULL, margin = NULL) {
    alpha <- 1 - conf.level
    nT <- length(periods)
    next_seed <- function(k) if (is.null(seed)) NULL else as.integer(seed + k)
    rows <- vector("list", nT - 1L)
    for (t in 2:nT) {
        s <- series_pair(bounds, period, strata, periods[t - 1L], periods[t], n_perm, conf.level, next_seed(3L * t),
                         cluster, margin)
        r <- data.frame(record = record, period = periods[t], previous = periods[t - 1L],
                        n_previous = sum(period == periods[t - 1L]), n_period = sum(period == periods[t]),
                        cutoff = NA_real_, above_previous = NA_real_, above_period = NA_real_,
                        p_value = NA_real_, differ = NA, status = NA_character_,
                        judged_in = NA_character_, above_later = NA_real_, p_kept = NA_real_, p_returned = NA_real_,
                        later_periods = NA_integer_, later_kept = NA_integer_, lasting = NA,
                        note = NA_character_, stringsAsFactors = FALSE)
        if (!is.null(margin)) { r$beyond <- NA; r$p_beyond <- NA_real_ }
        if (is.character(s)) { r$note <- s; rows[[t - 1L]] <- r; next }
        at <- series_at(s, s$cutoff)
        r$cutoff <- s$cutoff; r$above_previous <- at$above_reference; r$above_period <- at$above_comparison
        r$p_value <- s$p_value; r$differ <- s$differ
        if (!is.null(margin)) {
            r$p_beyond <- s$beyond$p_value
            r$beyond <- s$beyond$differ && (s$beyond$direction == "higher") == (at$statistic > 0)
        }
        if (s$differ) {
            up <- sign(at$statistic)
            r$status <- "last"
            judged <- 0L; held <- 0L
            if (t < nT) for (u in (t + 1L):nT) {
                # every later period whose readings decide this concentration against both periods
                k <- series_at(series_pair(bounds, period, strata, periods[t - 1L], periods[u], n_perm, conf.level,
                                           next_seed(3L * t + 1L), cluster), s$cutoff)
                b <- series_at(series_pair(bounds, period, strata, periods[t], periods[u], n_perm, conf.level,
                                           next_seed(3L * t + 2L), cluster), s$cutoff)
                if (is.null(k) || is.null(b)) next
                still <- k$p_single < alpha && sign(k$statistic) == up
                judged <- judged + 1L; held <- held + still
                if (judged == 1L) {                              # the status comes from the first of them
                    back <- b$p_single < alpha && sign(b$statistic) == -up
                    r$judged_in <- as.character(periods[u]); r$above_later <- k$above_comparison
                    r$p_kept <- k$p_single; r$p_returned <- b$p_single
                    r$status <- if (still && back) "partly" else if (still) "kept" else if (back) "returned" else "open"
                }
            }
            r$later_periods <- judged; r$later_kept <- held
            r$lasting <- if (judged >= 2L) held == judged else NA
        }
        rows[[t - 1L]] <- r
    }
    do.call(rbind, rows)
}

mic_series_scan <- function(bounds, period, strata = NULL, category = NULL,
                            n_perm = 9999L, conf.level = .95, seed = NULL, cluster = NULL, margin = NULL) {
    check_conf_level(conf.level)
    if (!is_count(n_perm) || n_perm < 999L)
        stop("n_perm must be at least 999 permutations.", call. = FALSE)
    if (!is.null(seed) && !is_count(seed)) stop("seed must be a nonnegative integer.", call. = FALSE)
    if (!is.data.frame(bounds)) stop("Supply a data frame of MIC bounds.", call. = FALSE)
    n <- nrow(bounds)
    if (length(period) != n || anyNA(period))
        stop("period needs one nonmissing value per reading.", call. = FALSE)
    periods <- if (is.factor(period)) levels(droplevels(period)) else sort(unique(period))
    if (length(periods) < 3L)
        stop("Supply at least three periods: the period after a change says whether it is kept.", call. = FALSE)
    period <- match(as.character(period), as.character(periods))
    label <- as.character(periods)
    if (!is.null(strata) && (length(strata) != n || anyNA(strata) || any(!nzchar(as.character(strata)))))
        stop("strata needs one nonmissing value per reading.", call. = FALSE)
    if (!is.null(cluster) && (length(cluster) != n || anyNA(cluster) || any(!nzchar(as.character(cluster)))))
        stop("cluster needs one nonmissing value per reading.", call. = FALSE)
    # one laboratory throughout the series is no unit; in one pair of periods of several it stays one
    if (one_unit(strata)) strata <- NULL
    one <- one_unit(cluster)
    if (one) cluster <- NULL
    if (!is.null(margin) && (!is_count(margin) || margin < 1L))
        stop("margin must be a whole number of twofold dilutions, 1 or more.", call. = FALSE)
    idx <- seq_along(label)
    tab <- series_run(bounds, period, strata, idx, n_perm, conf.level, seed, "readings", cluster, margin)
    cat_tab <- NULL
    if (!is.null(category)) {
        if (length(category) != n) stop("category needs one value per reading.", call. = FALSE)
        if (is.factor(category)) lev <- levels(droplevels(category))
        else {
            lev <- sort(unique(as.character(category[!is.na(category) & nzchar(as.character(category))])))
            if (all(lev %in% c("S", "I", "R"))) lev <- intersect(c("S", "I", "R"), lev)
            else if (length(lev) > 2L)
                stop("Give category as a factor whose levels run from the most susceptible category to the most resistant.", call. = FALSE)
        }
        if (length(lev) < 2L) stop("category must hold at least two categories.", call. = FALSE)
        k <- match(as.character(category), lev)
        has <- !is.na(k)
        cb <- data.frame(left = ifelse(k[has] > 1L, k[has] - 1, 0), right = ifelse(k[has] < length(lev), k[has], Inf))
        cat_tab <- series_run(cb, period[has], if (is.null(strata)) NULL else strata[has], idx, n_perm, conf.level,
                              if (is.null(seed)) NULL else as.integer(seed + 100000L), "categories",
                              if (is.null(cluster)) NULL else cluster[has])
        cat_tab$boundary <- ifelse(is.na(cat_tab$cutoff), NA_character_,
                                   paste(lev[pmax(cat_tab$cutoff, 1)], lev[pmin(cat_tab$cutoff + 1, length(lev))], sep = " | "))
        tab$categories_differ <- cat_tab$differ
        tab$p_categories <- cat_tab$p_value
    }
    for (v in c("period", "previous")) {
        tab[[v]] <- label[tab[[v]]]
        if (!is.null(cat_tab)) cat_tab[[v]] <- label[cat_tab[[v]]]
    }
    tab$judged_in <- ifelse(is.na(tab$judged_in), NA_character_, label[suppressWarnings(as.integer(tab$judged_in))])
    if (!is.null(cat_tab))
        cat_tab$judged_in <- ifelse(is.na(cat_tab$judged_in), NA_character_, label[suppressWarnings(as.integer(cat_tab$judged_in))])
    count <- function(t) {
        d <- t[!is.na(t$differ) & t$differ, , drop = FALSE]
        c(compared = sum(!is.na(t$differ)), changes = nrow(d), kept = sum(d$status == "kept"), partly = sum(d$status == "partly"),
          returned = sum(d$status == "returned"), open = sum(d$status == "open"), last = sum(d$status == "last"),
          followed = sum(!is.na(d$lasting)), lasting = sum(d$lasting %in% TRUE),
          beyond = if (is.null(d$beyond)) NA else sum(d$beyond %in% TRUE),
          lasting_beyond = if (is.null(d$beyond)) NA else sum(d$lasting %in% TRUE & d$beyond %in% TRUE))
    }
    summary <- rbind(readings = count(tab))
    if (!is.null(cat_tab)) summary <- rbind(summary, categories = count(cat_tab))
    # what became of the changes; a kind that did not occur is not named
    say <- function(x, what) {
        fate <- c("%d kept by a later period" = x[["kept"]], "%d partly kept" = x[["partly"]], "%d returned" = x[["returned"]],
                  "%d not settled by the later periods" = x[["open"]], "%d without a later period yet" = x[["last"]])
        fate <- fate[fate > 0]
        paste0(sprintf("%s show a change in %d of %d comparisons of a period with the one before", what, x[["changes"]], x[["compared"]]),
               if (length(fate)) paste0(": ", paste(mapply(sprintf, names(fate), as.integer(fate)), collapse = ", ")), ".",
               if (x[["followed"]]) sprintf(" Of %d with two or more later periods, %d differ%s from the period before in every one of them.",
                                            x[["followed"]], x[["lasting"]], if (x[["lasting"]] == 1L) "s" else ""))
    }
    sentence <- say(summary["readings", ], "The MICs")
    # how many of the changes are larger than the margin; the changes that lasted are named only when some are
    if (!is.null(margin) && summary["readings", "changes"] > 0) {
        n <- summary["readings", "changes"]; k <- summary["readings", "beyond"]
        m <- summary["readings", "lasting"]; j <- summary["readings", "lasting_beyond"]
        said <- if (n == 1L) paste(if (k) "is shown" else "is not shown", "for this change")
            else sprintf("is shown for %s of the %d changes", if (k) k else "none", n)
        if (n > 1L && k && m) said <- paste0(said, if (m > 1L) sprintf(" and %s of the %d changes that lasted", if (j) j else "none", m)
            else if (j) " and for the one that lasted" else ", but not for the one that lasted")
        sentence <- c(sentence, sprintf("A shift of every MIC by more than %d twofold dilution%s %s.",
            as.integer(margin), if (margin == 1L) "" else "s", said))
    }
    if (!is.null(cat_tab)) {
        d <- tab[!is.na(tab$differ) & tab$differ, , drop = FALSE]
        kept <- d[d$status == "kept", , drop = FALSE]
        lasting <- d[d$lasting %in% TRUE, , drop = FALSE]
        sentence <- c(sentence, say(summary["categories", ], "The recorded categories"), sprintf(
            "Of the %d changes of the MICs that are kept, the categories show %d in the same comparison; of the %d that hold in every later period, %d.",
            nrow(kept), sum(kept$categories_differ %in% TRUE), nrow(lasting), sum(lasting$categories_differ %in% TRUE)))
    }
    if (one) sentence <- c(sentence, one_unit_words(scan_words$cluster[1L]))
    structure(list(table = tab, categories = cat_tab, summary = summary, periods = label,
                   strata = if (is.null(strata)) 0L else length(unique(as.character(strata))),
                   n_perm = as.integer(n_perm), conf.level = conf.level, sentence = sentence),
              class = "mic_series_scan")
}

print.mic_series_scan <- function(x, ...) {
    cat("Each period against the one before, ", length(x$periods), " periods",
        if (x$strata) sprintf(", within %d strata", x$strata) else "", "\n", sep = "")
    t <- x$table
    show <- data.frame(period = t$period, isolates = t$n_period,
        MIC_above = ifelse(is.na(t$cutoff), "", format(t$cutoff)),
        before = ifelse(is.na(t$above_previous), "", sprintf("%.1f%%", 100 * t$above_previous)),
        now = ifelse(is.na(t$above_period), "", sprintf("%.1f%%", 100 * t$above_period)),
        later = ifelse(is.na(t$above_later), "", sprintf("%.1f%% (%s)", 100 * t$above_later, t$judged_in)),
        p = ifelse(is.na(t$p_value), "", format(round(t$p_value, 4), nsmall = 4)),
        change = ifelse(is.na(t$differ), "not compared", ifelse(t$differ, t$status, "")),
        held_later = ifelse(is.na(t$later_periods) | t$later_periods == 0L, "", sprintf("%d of %d", t$later_kept, t$later_periods)),
        stringsAsFactors = FALSE)
    if (any(t$beyond %in% TRUE)) show$beyond_margin <- ifelse(t$beyond %in% TRUE, "yes", "")
    if (!is.null(x$categories)) show$categories <- ifelse(is.na(t$categories_differ), "not compared",
                                                          ifelse(t$categories_differ, "change", ""))
    print(show, row.names = FALSE, ...)
    writeLines(strwrap(paste("MIC_above in mg/L; before, now and later: percentage of isolates with a higher MIC.",
        "held_later: in how many of the later periods this percentage still differed from the period before the change, in the same direction."),
        width = getOption("width", 80L), exdent = 2L))
    for (s in x$sentence) writeLines(strwrap(s, width = getOption("width", 80L), exdent = 2L))
    invisible(x)
}
