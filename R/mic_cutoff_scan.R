# Compare two groups at every concentration of the plate and pay for the choice
# of concentration. A breakpoint is one of those concentrations, so whatever two
# categories show is one term of this comparison.
#
# A stratum (all isolates when none is given) takes part at a concentration that
# every one of its readings decides: the MIC is either at or below it or above
# it. An isolate read ">2" on a plate that ends at 2 mg/L does not decide
# 4 mg/L, so its stratum is left out at 4 mg/L. Laboratories with plates of
# different range are therefore each compared on their own plate.
#
# At each concentration the number of comparison-group isolates above it is set
# against its expectation when group labels are exchangeable (within strata, if
# given), and the differences are summed over strata and divided by their
# standard deviation: with one concentration and no strata this is the exact
# conditional test of a two by two table, with strata the Mantel-Haenszel
# statistic. The p-value of the scan is the share of label permutations whose
# largest statistic over all concentrations reaches the observed largest one.

scan_draw <- function(total, m, n_perm) {
    k <- length(total)
    out <- matrix(0L, n_perm, k)
    left <- rep.int(as.integer(m), n_perm)
    pool <- sum(total)
    for (j in seq_len(k - 1L)) {
        if (total[j] > 0L) {
            x <- stats::rhyper(n_perm, total[j], pool - total[j], left)
            out[, j] <- x
            left <- left - x
        }
        pool <- pool - total[j]
    }
    out[, k] <- left
    out
}

scan_tails <- function(x) {
    # x: draws by cells 0..J; returns draws by cut-offs 1..J (cells at or above each)
    k <- ncol(x)
    out <- matrix(0, nrow(x), k - 1L)
    acc <- x[, k]
    for (j in (k - 1L):1L) {
        out[, j] <- acc
        if (j > 1L) acc <- acc + x[, j]
    }
    out
}

# Strata as lists of idx (concentrations the stratum decides), total and cmp (all
# and comparison-group isolates by cell between them) and m (comparison-group
# isolates): the statistic at each of J concentrations.
scan_statistic <- function(tabs, J) {
    tail1 <- function(v) rev(cumsum(rev(v)))[-1L]
    A <- E <- V <- numeric(J)
    for (s in tabs) if (!is.null(s)) {
        idx <- s$idx
        tt <- as.numeric(tail1(s$total))                         # doubles: the products exceed integers
        m <- as.numeric(s$m)
        size <- sum(as.numeric(s$total))
        A[idx] <- A[idx] + tail1(s$cmp)
        E[idx] <- E[idx] + m * tt / size
        if (size > 1)
            V[idx] <- V[idx] + m * (size - m) * tt * (size - tt) / (size^2 * (size - 1))
    }
    keep <- V > 0
    list(E = E, V = V, keep = keep, z = ifelse(keep, (A - E) / sqrt(ifelse(keep, V, 1)), NA_real_))
}

# The same statistic, without its sign unless signed, after permuting the group
# labels within strata: permutations by the concentrations in keep.
scan_permuted <- function(tabs, stat, n_perm, signed = FALSE) {
    P <- matrix(0, n_perm, length(stat$z))
    for (s in tabs) if (!is.null(s))
        P[, s$idx] <- P[, s$idx] + scan_tails(scan_draw(s$total, s$m, n_perm))
    keep <- stat$keep
    out <- sweep(sweep(P[, keep, drop = FALSE], 2L, stat$E[keep], "-"), 2L, sqrt(stat$V[keep]), "/")
    if (signed) out else abs(out)
}

# Rounded labels of one twofold dilution (0.12 and 0.125, or twice 0.12 and 0.25)
# are one concentration: values closer than a tenth of a dilution take the same
# value, one of labels if it is given, else the one written most often.
same_concentration <- function(left, right, labels = NULL) {
    all <- c(left, right)
    ok <- is.finite(all) & all > 0
    v <- sort(unique(all[ok]))
    if (length(v) < 2L || all(near <- diff(log2(v)) >= .1)) return(list(left = left, right = right))
    g <- cumsum(c(TRUE, near))
    often <- tabulate(match(all[ok], v), length(v)) + if (is.null(labels)) 0 else length(all) * (v %in% labels)
    to <- vapply(split(seq_along(v), g), function(i) v[i[which.max(often[i])]], numeric(1))
    all[ok] <- to[g[match(all[ok], v)]]
    n <- length(left)
    if (any(all[seq_len(n)] >= all[n + seq_len(n)])) return(list(left = left, right = right))
    list(left = unname(all[seq_len(n)]), right = unname(all[n + seq_len(n)]))
}

# The scan of one pair of groups. left, right: MIC bounds; arm: 1 or 2; h:
# stratum of each reading; unit: cluster of each reading, or NULL when every
# reading is its own unit. Returns the concentrations compared, the statistic at
# each and its reference values: permutations of the group labels within strata,
# or, when a cluster holds several readings, those of scan_clusters(). NULL
# when no concentration splits the readings of a stratum that holds both groups.
# labels: concentrations of the plate, when the bounds were moved; left: the
# lower bounds as compared.
scan_core <- function(left, right, arm, h, unit, n_perm, signed = FALSE, labels = NULL) {
    n <- length(left)
    b <- same_concentration(left, right, labels)
    left <- b$left
    right <- b$right
    cand <- sort(unique(c(left[left > 0], right[is.finite(right)])))
    blocks <- split(seq_len(n), h)
    H <- length(blocks)
    # dec: concentrations by strata, TRUE where every reading of the stratum decides it
    dec <- matrix(vapply(blocks, function(i)
        vapply(cand, function(v) all(left[i] >= v | right[i] <= v), logical(1)),
        logical(length(cand))), nrow = length(cand))
    size_h <- lengths(blocks)
    n_in <- as.numeric(dec %*% size_h)
    above_n <- vapply(seq_along(cand), function(k) sum(left[dec[k, h]] >= cand[k]), numeric(1))
    use <- n_in > 0 & above_n > 0 & above_n < n_in
    undecided <- cand[n_in == 0]
    cuts <- cand[use]
    if (!length(cuts)) return(list(cuts = cuts, undecided = undecided, left = left))
    J <- length(cuts)
    dec <- dec[use, , drop = FALSE]
    n_in <- n_in[use]

    tab <- vector("list", H)
    cell_of <- integer(n)
    for (s in seq_len(H)) {
        idx <- which(dec[, s])
        if (!length(idx)) next
        i <- blocks[[s]]
        cell <- rowSums(outer(left[i], cuts[idx], ">="))         # 0..length(idx): cut-offs the MIC is above
        cell_of[i] <- cell
        tab[[s]] <- list(idx = idx, total = tabulate(cell + 1L, length(idx) + 1L),
                         cmp = tabulate(cell[arm[i] == 2L] + 1L, length(idx) + 1L), m = sum(arm[i] == 2L))
    }
    stat <- scan_statistic(tab, J)
    out <- list(cuts = cuts, undecided = undecided, dec = dec, n_in = n_in, h = h, left = left)
    if (is.null(unit)) {
        out$z <- out$strength <- stat$z
        out$keep <- stat$keep
        if (any(stat$keep)) out$reference <- scan_permuted(tab, stat, n_perm, signed)
        out$clusters <- 0L
        return(out)
    }
    # strata with one group alone say nothing about the difference
    both <- vapply(tab, function(s) !is.null(s) && s$m > 0 && s$m < sum(s$total), logical(1))
    tab[!both] <- list(NULL)
    stat <- scan_statistic(tab, J)
    width <- vapply(tab, function(s) if (is.null(s)) 0L else length(s$total), integer(1))
    offset <- cumsum(c(0L, 2L * width))
    u <- sort(unique(unit), method = "radix")             # the draws do not depend on the order of the rows
    counts <- matrix(0, length(u), max(offset[H + 1L], 1L))
    in_tab <- which(both[h])
    if (length(in_tab)) {
        column <- offset[h[in_tab]] + (arm[in_tab] - 1L) * width[h[in_tab]] + cell_of[in_tab] + 1L
        at <- cbind(match(unit[in_tab], u), column)
        add <- table((at[, 2L] - 1L) * length(u) + at[, 1L])
        counts[as.integer(names(add))] <- as.numeric(add)
    }
    columns <- function(s, g) offset[s] + (g - 1L) * width[s] + seq_len(width[s])
    cells <- list(cuts = cuts, tabs = tab, stat = stat)
    sc <- scan_clusters(counts, columns, cells, scan_moments(cells), n_perm, signed)
    out$z <- sc$z
    out$keep <- sc$keep
    out$strength <- stat$z
    out$reference <- sc$reference
    out$clusters <- as.integer(sc$contributing)
    out$permuted <- sc$permuted
    out
}

# The concentration reported: among those at which the difference is shown, or
# else among those with the largest statistic, the one where the isolates differ
# most. The statistic of the cluster test is bounded by the root of the number of
# clusters, so several concentrations often share its largest value.
scan_at <- function(index, z, strength, shown) {
    if (!any(shown)) shown <- z >= max(z) - 1e-9
    index[shown][which.max(strength[shown])]
}

# p-value of the largest statistic of a scan in one direction (up: +1, down: -1)
scan_one_side <- function(core, direction, n_perm) {
    if (!length(core$cuts) || !any(core$keep)) return(list(p = 1, at = NA_integer_))
    z <- direction * core$z[core$keep]
    top <- do.call(pmax, as.data.frame(direction * core$reference))
    each <- vapply(z, function(v) (1 + sum(top >= v - 1e-9)) / (n_perm + 1), numeric(1))
    list(p = min(each), at = scan_at(which(core$keep), z, direction * core$strength[core$keep], each < .05))
}

# Is the difference larger than one that every reading moved by margin dilutions
# would give? The lower group is moved up by the margin and the scan asks, one
# sided, whether the other group still lies higher. Both directions are asked and
# the smaller p-value is doubled.
scan_beyond <- function(left, right, arm, h, unit, margin, n_perm, conf.level) {
    factor <- 2^margin
    labels <- unique(c(left, right))
    side <- lapply(c(1, -1), function(direction) {
        moved <- arm == (if (direction > 0) 1L else 2L)
        l <- ifelse(moved, left * factor, left)
        r <- ifelse(moved, right * factor, right)
        core <- scan_core(l, r, arm, h, unit, n_perm, signed = TRUE, labels = labels)
        one <- scan_one_side(core, direction, n_perm)
        out <- list(p = one$p)
        if (!is.na(one$at)) {
            k <- one$at
            inside <- core$dec[k, h]
            s <- scan_shares(core$left[inside] >= core$cuts[k], arm[inside], h[inside])
            out$within <- scan_misleads(s$plain, s$within)
            share <- if (out$within) s$within else s$plain
            out$cutoff <- core$cuts[k]
            out$above_higher <- share[if (direction > 0) 2L else 1L]
            out$above_lower <- share[if (direction > 0) 1L else 2L]
        }
        out
    })
    best <- if (side[[1L]]$p <= side[[2L]]$p) 1L else 2L
    s <- side[[best]]
    value <- function(v) if (is.null(v)) NA_real_ else v
    p <- min(1, 2 * s$p)
    lower <- value(s$cutoff) / factor
    if (!is.na(lower)) {                                         # as the plate writes it
        near <- which(is.finite(labels) & labels > 0 & abs(log2(labels / lower)) < .1)
        if (length(near)) lower <- labels[near[which.min(abs(log2(labels[near] / lower)))]]
    }
    list(margin = margin, p_value = p, differ = p < 1 - conf.level,
         direction = c("higher", "lower")[best], cutoff = value(s$cutoff),
         cutoff_lower = lower,
         above_higher = value(s$above_higher), above_lower = value(s$above_lower), within = isTRUE(s$within))
}

# Can it be ruled out that the test moved every reading of the second group by
# margin dilutions or more, up or down? One group is moved by the margin and the
# scan asks, one sided, whether the other group stays behind it. Both directions
# must be ruled out, so the larger p-value counts. For readings of one strain and
# for readings of one antibiotic, where a moved test moves all of them.
scan_shift_excluded <- function(left, right, arm, h, unit, margin, n_perm, conf.level) {
    factor <- 2^margin
    p <- vapply(1:2, function(moved) {
        l <- ifelse(arm == moved, left * factor, left)
        r <- ifelse(arm == moved, right * factor, right)
        core <- scan_core(l, r, arm, h, unit, n_perm, signed = TRUE, labels = unique(c(left, right)))
        scan_one_side(core, if (moved == 1L) -1 else 1, n_perm)$p
    }, numeric(1))
    list(p = max(p), excluded = max(p) < 1 - conf.level)
}

# On which side of a concentration v the isolates lie, also when no reading ends at it.
# inside: isolates of the strata in which every reading decides v.
scan_sides <- function(left, right, h, v) {
    near <- 2^.1
    above <- left >= v / near
    decided <- above | right <= v * near
    list(inside = unname(vapply(split(decided, h), all, logical(1))[as.character(h)]), above = above)
}

# Shares of isolates above a concentration in the two groups. plain: all isolates of a
# group together. within: compared inside the strata that hold both groups, each stratum
# with the weight m(n - m)/n in both groups (Mantel-Haenszel), so that the difference has
# the direction of the statistic of the scan whatever the make-up of the strata.
scan_shares <- function(above, arm, h) {
    share <- function(at) if (any(at)) mean(above[at]) else NA_real_
    plain <- c(share(arm == 1L), share(arm == 2L))
    parts <- split(seq_along(above), h)
    if (length(parts) == 1L) return(list(plain = plain, within = plain))
    each <- vapply(parts, function(i) {
        a <- as.numeric(c(sum(arm[i] == 1L), sum(arm[i] == 2L)))
        c(a[1L] * a[2L] / sum(a), if (all(a > 0)) c(mean(above[i][arm[i] == 1L]), mean(above[i][arm[i] == 2L])) else c(0, 0))
    }, numeric(3))
    w <- each[1L, ]
    list(plain = plain, within = if (sum(w) > 0) c(sum(w * each[2L, ]), sum(w * each[3L, ])) / sum(w) else c(NA_real_, NA_real_))
}

# Do the plain shares misstate the difference within the strata? They do when they point
# the other way or give less than half or more than twice of it.
scan_misleads <- function(plain, within) {
    a <- plain[2L] - plain[1L]
    b <- within[2L] - within[1L]
    if (anyNA(c(a, b)) || abs(b) < 1e-12) return(FALSE)
    a / b < .5 || a / b > 2
}

# One concentration v on its own: the shares, the statistic of the scan at v alone and its
# p-value. status: "compared"; "one side", all isolates on one side of v; "separate", no
# stratum holds both groups with isolates on both sides; "one group", only one group was
# read on plates that decide v; "undecided", no stratum has plates that all decide v.
scan_single <- function(left, right, arm, h, unit, n_perm, v) {
    side <- scan_sides(left, right, h, v)
    i <- which(side$inside)
    out <- list(status = "undecided", plain = c(NA_real_, NA_real_), within = c(NA_real_, NA_real_), p = NA_real_,
                isolates = length(i), strata = length(unique(h[i])))
    if (!length(i)) return(out)
    above <- side$above[i]
    s <- scan_shares(above, arm[i], h[i])
    out$plain <- s$plain
    out$within <- s$within
    if (length(unique(arm[i])) < 2L) out$status <- "one group"
    else if (all(above) || !any(above)) out$status <- "one side"
    else {
        core <- scan_core(ifelse(above, v, 0), ifelse(above, Inf, v), arm[i], match(h[i], sort(unique(h[i]))), unit[i], n_perm)
        if (!length(core$cuts) || !any(core$keep)) out$status <- "separate"
        else {
            out$status <- "compared"
            out$p <- (1 + sum(abs(core$reference[, 1L]) >= abs(core$z[core$keep][1L]) - 1e-9)) / (n_perm + 1)
        }
    }
    out
}

# The words for a stratum and for a cluster: mic_compare() has laboratories for both.
scan_words <- list(stratum = c("stratum", "strata"), cluster = c("cluster", "clusters"))
laboratory_words <- list(stratum = c("laboratory", "laboratories"), cluster = c("laboratory", "laboratories"))

# The breakpoints of a scan in words, one sentence each
scan_breakpoint_sentences <- function(x, words = scan_words) {
    bp <- x$breakpoints
    if (is.null(bp)) return(NULL)
    pct <- function(v) sprintf("%.1f%%", 100 * v)
    vapply(seq_len(nrow(bp)), function(i) {
        r <- bp[i, ]
        at <- format(r$breakpoint)
        some <- if (r$isolates > 0 && r$isolates < sum(x$n)) sprintf(" (%d of the %d isolates%s)", as.integer(r$isolates), sum(x$n),
            if (x$strata) sprintf(", in %d of the %d %s", as.integer(r$strata), x$strata, words$stratum[2L]) else "") else ""
        plain <- c(r$above_reference, r$above_comparison)
        within <- c(r$within_reference, r$within_comparison)
        switch(r$status,
            undecided = sprintf("The breakpoint of %s mg/L cannot be compared: the plates do not tell for every isolate whether its MIC is above it.", at),
            "one group" = sprintf("Only for %s do the plates tell which MICs are above the breakpoint of %s mg/L, so the groups cannot be compared there.",
                                  x$groups[if (is.na(plain[1L])) 2L else 1L], at),
            separate = sprintf("At the breakpoint of %s mg/L no %s holds both groups with isolates on both sides, so the groups cannot be compared there.",
                               at, words$stratum[1L]),
            "one side" = sprintf("At the breakpoint of %s mg/L alone, %s and %s of the isolates have a higher MIC: all lie on one side of it, so there is nothing to test%s.",
                                 at, pct(plain[2L]), pct(plain[1L]), some),
            {
                odd <- scan_misleads(plain, within)
                show <- if (odd) within else plain
                sprintf("At the breakpoint of %s mg/L alone, %s and %s of the isolates%s have a higher MIC%s: %s (p = %s).", at,
                        pct(show[2L]), pct(show[1L]), if (odd) sprintf(", within %s,", words$stratum[2L]) else "", some,
                        if (r$p_value < 1 - x$conf.level) "a difference is shown" else "no difference is shown",
                        format(round(r$p_value, 4), nsmall = 4))
            })
    }, character(1))
}

# The scan in words
scan_sentence <- function(x, words = scan_words) {
    pct <- function(v) format(round(100 * v, 1), nsmall = 1, trim = TRUE)
    pv <- function(v) if (v < .001) "below 0.001" else format(round(v, 3), nsmall = 3)
    p_is <- function(v) paste0("p ", if (v < .001) "" else "= ", pv(v))
    lev <- x$groups
    t <- x$table
    at <- which(t$cutoff == x$cutoff)[1L]
    n <- sum(x$n)
    k <- sum(is.finite(t$statistic))
    clustered <- !is.na(x$clusters)
    how <- sprintf("%d concentration%s, %s", k, if (k == 1L) "" else "s",
                   if (!clustered) sprintf("%d permutations%s", x$n_perm,
                       if (x$strata) sprintf(" within %d %s", x$strata, words$stratum[2L]) else "")
                   else if (x$permuted) sprintf("%d permutations, variance between %d %s", x$n_perm, x$clusters, words$cluster[if (x$clusters == 1L) 1L else 2L])
                   else sprintf("%d random signs of %d %s", x$n_perm, x$clusters, words$cluster[if (x$clusters == 1L) 1L else 2L]))
    alpha <- 1 - x$conf.level
    plain <- c(t$above_reference[at], t$above_comparison[at])
    within <- c(t$within_reference[at], t$within_comparison[at])
    odd <- scan_misleads(plain, within)
    show <- if (odd) within else plain
    sentence <- if (x$differ) sprintf(
        "The MICs differ between %s and %s: %s%% and %s%% of the isolates%s have an MIC above %s mg/L (%s over %s).",
        lev[2L], lev[1L], pct(show[2L]), pct(show[1L]), if (odd) sprintf(", within %s,", words$stratum[2L]) else "",
        format(t$cutoff[at]), p_is(x$p_value), how)
    else sprintf(
        "No difference in MICs is shown between %s and %s: the percentage of isolates with a higher MIC differs at none of the tested concentrations (%s over %s).",
        lev[2L], lev[1L], p_is(x$p_value), how)
    if (x$differ && odd) sentence <- paste(sentence, sprintf(
        "Without regard to the %s it would be %s%% and %s%%, because the two groups come from different %s in different proportions.",
        words$stratum[1L], pct(plain[2L]), pct(plain[1L]), words$stratum[2L]))
    if (x$differ && t$isolates[at] < n) sentence <- paste(sentence, sprintf(
        "This comparison rests on %d of the %d %s (%d of the %d isolates), whose plates tell which MICs are above this concentration.",
        t$strata[at], x$strata, words$stratum[2L], as.integer(t$isolates[at]), n))
    if (clustered && 2^(1 - x$clusters) >= alpha) sentence <- paste(sentence, sprintf(
        "%d %s cannot give a p-value below %s, so no difference can be shown at this level.",
        x$clusters, words$cluster[if (x$clusters == 1L) 1L else 2L], format(signif(min(1, 2^(1 - x$clusters)), 2))))
    beyond <- x$beyond
    if (!is.null(beyond)) {
        margin <- beyond$margin
        by <- if (margin == 1L) "one twofold dilution" else sprintf("%d twofold dilutions", as.integer(margin))
        higher <- if (beyond$direction == "higher") lev[2:1] else lev[1:2]
        if (beyond$differ) sentence <- paste(sentence, sprintf(
            "The difference is larger than a shift of every MIC by %s: %s%% of %s have an MIC above %s mg/L, more than the %s%% of %s above %s mg/L%s (%s).",
            by, pct(beyond$above_higher), higher[1L], format(beyond$cutoff), pct(beyond$above_lower), higher[2L],
            format(beyond$cutoff_lower), if (beyond$within) sprintf(" within %s", words$stratum[2L]) else "", p_is(beyond$p_value)))
        else if (x$differ) sentence <- paste(sentence, sprintf(
            "The difference is not shown to be larger than a shift of every MIC by %s%s (%s).", by,
            if (margin == 1L) ", which is within the usual reproducibility of MIC testing" else "", p_is(beyond$p_value)))
    }
    if (isTRUE(x$one_unit)) paste(sentence, one_unit_words(words$cluster[1L])) else sentence
}

mic_cutoff_scan <- function(bounds, group, breakpoint = NULL, strata = NULL,
                            n_perm = 9999L, conf.level = .95, seed = NULL, cluster = NULL,
                            margin = NULL)
    cutoff_scan(bounds, group, breakpoint, strata, n_perm, conf.level, seed, cluster, margin)

# keep_unit: this comparison belongs to an analysis of several laboratories, so the laboratory stays
# the unit also where only one of them is left
cutoff_scan <- function(bounds, group, breakpoint = NULL, strata = NULL, n_perm = 9999L, conf.level = .95,
                        seed = NULL, cluster = NULL, margin = NULL, keep_unit = FALSE) {
    check_conf_level(conf.level)
    if (!is_count(n_perm) || n_perm < 999L)
        stop("n_perm must be at least 999 permutations.", call. = FALSE)
    if (!is.data.frame(bounds)) stop("Supply a data frame of MIC bounds.", call. = FALSE)
    n <- nrow(bounds)
    if (n < 2L) stop("Supply at least two readings.", call. = FALSE)
    b <- mdc_intervals(bounds, seq_len(n))
    if (length(group) != n || anyNA(group))
        stop("group needs one nonmissing value per reading.", call. = FALSE)
    lev <- if (is.factor(group)) levels(droplevels(group)) else sort(unique(as.character(group)))
    if (length(lev) != 2L) stop("group must hold exactly two groups.", call. = FALSE)
    arm <- match(as.character(group), lev)
    if (!is.null(strata)) {
        if (length(strata) != n || anyNA(strata) || any(!nzchar(as.character(strata))))
            stop("strata needs one nonmissing value per reading.", call. = FALSE)
        h <- match(as.character(strata), sort(unique(as.character(strata)), method = "radix"))
        if (one_unit(strata)) strata <- NULL
    } else h <- rep.int(1L, n)
    if (!is.null(breakpoint) && (!is_numeric_vector(breakpoint) || !length(breakpoint) ||
            any(!is.finite(breakpoint) | breakpoint <= 0) || anyDuplicated(breakpoint)))
        stop("breakpoint must hold distinct positive concentrations.", call. = FALSE)

    unit <- NULL
    if (!is.null(cluster)) {
        if (length(cluster) != n || anyNA(cluster) || any(!nzchar(as.character(cluster))))
            stop("cluster needs one nonmissing value per reading.", call. = FALSE)
        if (anyDuplicated(as.character(cluster))) unit <- as.character(cluster)
    }
    one <- !keep_unit && one_unit(unit)
    if (one) unit <- NULL
    if (!is.null(margin) && (!is_count(margin) || margin < 1L))
        stop("margin must be a whole number of twofold dilutions, 1 or more.", call. = FALSE)

    if (!is.null(seed)) {
        if (!is_count(seed)) stop("seed must be a nonnegative integer.", call. = FALSE)
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
        on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
                else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
        set.seed(seed)
    }
    H <- length(unique(h))
    core <- scan_core(b$left, b$right, arm, h, unit, n_perm)
    cuts <- core$cuts
    undecided <- core$undecided
    if (!length(cuts))
        stop(if (H > 1L) "No concentration is decided by every reading of a stratum and splits its isolates."
             else "No concentration is decided by every reading and splits the isolates.", call. = FALSE)
    J <- length(cuts)
    dec <- core$dec
    n_in <- core$n_in
    keep <- core$keep
    z <- core$z
    if (!any(keep))
        stop("No stratum holds both groups with isolates on both sides of a concentration.", call. = FALSE)
    Z <- core$reference
    top <- do.call(pmax, as.data.frame(Z))
    eps <- 1e-9
    obs <- abs(z[keep])
    p_single <- p_adjusted <- rep(NA_real_, J)
    p_single[keep] <- (1 + colSums(sweep(Z, 2L, obs - eps, ">="))) / (n_perm + 1)
    p_adjusted[keep] <- vapply(obs, function(v) (1 + sum(top >= v - eps)) / (n_perm + 1), numeric(1))
    p_value <- (1 + sum(top >= max(obs) - eps)) / (n_perm + 1)
    beyond <- if (!is.null(margin)) scan_beyond(b$left, b$right, arm, h, unit, margin, n_perm, conf.level)

    shares <- lapply(seq_len(J), function(k) {
        i <- dec[k, h]
        scan_shares(core$left[i] >= cuts[k], arm[i], h[i])
    })
    share <- function(kind, g) vapply(shares, function(s) s[[kind]][g], numeric(1))
    table <- data.frame(cutoff = cuts, above_reference = share("plain", 1L), above_comparison = share("plain", 2L),
                        stringsAsFactors = FALSE)
    table$difference <- table$above_comparison - table$above_reference
    table$statistic <- z
    table$p_single <- p_single
    table$p_adjusted <- p_adjusted
    table$isolates <- n_in
    table$strata <- if (is.null(strata)) 0L else as.integer(rowSums(dec))
    table$within_reference <- share("within", 1L)
    table$within_comparison <- share("within", 2L)
    alpha <- 1 - conf.level
    at <- scan_at(which(keep), obs, abs(core$strength[keep]), p_adjusted[keep] < alpha)

    bp <- NULL
    if (!is.null(breakpoint)) {
        bp <- do.call(rbind, lapply(breakpoint, function(v) {
            # A concentration of the scan that divides the isolates as v does keeps its p-value.
            side <- scan_sides(core$left, b$right, h, v)
            same <- if (any(side$inside)) which(vapply(seq_len(J), function(j) keep[j] && identical(unname(dec[j, h]), side$inside) &&
                all((core$left >= cuts[j])[side$inside] == side$above[side$inside]), logical(1)))
            one <- if (length(same)) list(status = "compared", plain = shares[[same[1L]]]$plain, within = shares[[same[1L]]]$within,
                                          p = p_single[same[1L]], isolates = n_in[same[1L]], strata = sum(dec[same[1L], ]))
                else scan_single(core$left, b$right, arm, h, unit, n_perm, v)
            data.frame(breakpoint = v, above_reference = one$plain[1L], above_comparison = one$plain[2L],
                       difference = one$plain[2L] - one$plain[1L], p_value = one$p,
                       differ = if (one$status == "one side") FALSE else one$p < alpha,
                       in_scan = length(same) > 0L, isolates = one$isolates, status = one$status,
                       strata = if (is.null(strata)) 0L else as.integer(one$strata),
                       within_reference = one$within[1L], within_comparison = one$within[2L], stringsAsFactors = FALSE)
        }))
    }
    out <- structure(list(table = table, p_value = p_value, differ = p_value < alpha, cutoff = cuts[at],
                          breakpoints = bp, groups = lev, n = c(sum(arm == 1L), sum(arm == 2L)),
                          strata = if (is.null(strata)) 0L else H, clusters = if (is.null(unit)) NA_integer_ else core$clusters,
                          permuted = is.null(unit) || core$permuted, beyond = beyond,
                          undecided = undecided, n_perm = as.integer(n_perm), conf.level = conf.level, one_unit = one),
                     class = "mic_cutoff_scan")
    out$sentence <- scan_sentence(out)
    out
}

print.mic_cutoff_scan <- function(x, ...) {
    say(paste0(x$groups[2L], " (", x$n[2L], ") versus ", x$groups[1L], " (", x$n[1L],
        "): percentage of isolates with an MIC above each tested concentration"))
    t <- x$table
    show <- data.frame(MIC_above = format(t$cutoff),
        reference = ifelse(is.na(t$above_reference), "", sprintf("%.1f%%", 100 * t$above_reference)),
        comparison = ifelse(is.na(t$above_comparison), "", sprintf("%.1f%%", 100 * t$above_comparison)),
        p_this_one = ifelse(is.na(t$p_single), "", format(round(t$p_single, 4), nsmall = 4)),
        p_all_tried = ifelse(is.na(t$p_adjusted), "", format(round(t$p_adjusted, 4), nsmall = 4)))
    odd <- vapply(seq_len(nrow(t)), function(k) scan_misleads(c(t$above_reference[k], t$above_comparison[k]),
                                                              c(t$within_reference[k], t$within_comparison[k])), logical(1))
    if (any(odd)) {
        show$reference_within <- sprintf("%.1f%%", 100 * t$within_reference)
        show$comparison_within <- sprintf("%.1f%%", 100 * t$within_comparison)
    }
    if (any(t$isolates < sum(x$n))) {
        show$isolates <- as.integer(t$isolates)
        if (x$strata) show$strata <- t$strata
    }
    print(show, row.names = FALSE, ...)
    say("MIC_above in mg/L. p_this_one tests one concentration alone; p_all_tried allows for all that were tried.")
    if (length(x$undecided))
        say(paste0("Not compared, because the plates do not tell which MICs are higher", if (x$strata) " in any stratum" else "", ": ",
            paste(format(x$undecided), collapse = ", "), " mg/L."))
    writeLines(strwrap(x$sentence, width = getOption("width", 80L), exdent = 2L))
    for (s in scan_breakpoint_sentences(x))
        writeLines(strwrap(s, width = getOption("width", 80L), exdent = 2L))
    invisible(x)
}
