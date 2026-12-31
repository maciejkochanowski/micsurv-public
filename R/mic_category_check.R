# Where a difference between two groups sits relative to the interpretive
# categories. The ordering index on the readings splits exactly into the part a
# category comparison carries and the part that stays inside the categories:
#   index_readings - 1/2 = (index_categories - 1/2) + sum_j within_j
# For a single cut the first term is half the difference in the proportion above
# the cut, so it is the familiar resistant-proportion comparison, formed from the
# same pairs and stratum weights as mic_order_index().

# Plate cell (0..length(grid)) to category (0..length(cuts)). A cell's lower
# endpoint decides: a reading in (grid[k], grid[k+1]] lies above every cut at or
# below grid[k].
category_of_cell <- function(grid, cuts) {
    vapply(c(0, grid), function(l) sum(cuts <= l*(1+1e-9)), numeric(1))
}

merge_by_category <- function(x, map, ncat) {
    vapply(0:ncat, function(j) sum(x[map==j]), numeric(1))
}

# Ordered pairs from cell counts. Ties count half in the index because two
# readings in one cell have no order.
cell_pairs <- function(a, b) {
    below <- c(0, cumsum(a)[-length(a)])
    win <- sum(b*below)
    tie <- sum(a*b)
    c(win=win, tie=tie, loss=sum(a)*sum(b)-win-tie)
}

# What a rank comparison of two groups of cell counts rests on: the index minus a
# half, its variance when the groups do not differ (ties allowed) and its variance
# at the two distributions as observed. With two categories these are the terms of
# the usual sample-size formula for two proportions.
rank_parts <- function(a, b) {
    na <- sum(a)
    nb <- sum(b)
    pa <- a/na
    pb <- b/nb
    above <- 1-cumsum(pb)+pb/2
    below <- c(0, cumsum(pa)[-length(pa)])+pa/2
    index <- sum(pa*above)
    m <- (a+b)/(na+nb)
    c(effect=index-.5, null=(1-sum(m^3))*(na+nb)/(12*na*nb),
      observed=sum(pa*(above-index)^2)/na+sum(pb*(below-index)^2)/nb)
}

# One stratum, one scheme. Returns the index on the readings, the index the
# categories carry, the signed within-category parts on the full scheme's
# categories, and the rank information of readings, categories and an exact
# measurement for the planning statement.
category_stratum <- function(a, b, grid, cuts, used, ncat) {
    na <- sum(a)
    nb <- sum(b)
    if (!na || !nb) return(NULL)
    map <- category_of_cell(grid, cuts[used])
    full <- category_of_cell(grid, cuts)
    all <- cell_pairs(a, b)
    ac <- merge_by_category(a, map, max(map))
    bc <- merge_by_category(b, map, max(map))
    cat_pairs <- cell_pairs(ac, bc)
    within <- numeric(ncat+1L)
    for (j in 0:max(map)) {
        i <- which(map==j)
        p <- cell_pairs(a[i], b[i])
        # The lowest full-scheme category inside this retained category. Merging
        # at an untested cut keeps the parts on the scheme's own labels.
        within[min(full[i])+1L] <- within[min(full[i])+1L] + (p[["win"]]-p[["loss"]])/(2*na*nb)
    }
    m <- a+b
    n <- na+nb
    pair_mass <- na*nb/n
    data.frame(n=n, n_reference=na, n_comparison=nb, categories=max(map)+1L,
        index_readings=(all[["win"]]+all[["tie"]]/2)/(na*nb),
        index_categories=(cat_pairs[["win"]]+cat_pairs[["tie"]]/2)/(na*nb),
        information_readings=pair_mass*(1-sum((m/n)^3)),
        information_categories=pair_mass*(1-sum((merge_by_category(m, map, max(map))/n)^3)),
        information_exact=pair_mass, within=I(list(within)),
        rank_readings=I(list(rank_parts(a, b))), rank_categories=I(list(rank_parts(ac, bc))))
}

# One scheme over all strata. Strata are weighted by their share of readings, as
# in mic_order_index(). A stratum whose panel tests none of the cuts, or that
# holds only one group, is left out and counted.
category_scheme <- function(counts, grids, cuts, ncat, standardize) {
    rows <- list()
    dropped <- 0L
    for (h in seq_along(counts)) {
        g <- grids[[h]]
        used <- vapply(cuts, function(c) any(abs(g-c) <= 1e-9*c), logical(1))
        s <- if (any(used)) category_stratum(counts[[h]][[1L]], counts[[h]][[2L]], g, cuts, used, ncat) else NULL
        if (is.null(s)) dropped <- dropped+1L else rows[[length(rows)+1L]] <- s
    }
    if (!length(rows)) return(NULL)
    s <- do.call(rbind, rows)
    w <- if (standardize=="equal") rep(1/nrow(s), nrow(s)) else s$n/sum(s$n)
    within <- colSums(do.call(rbind, s$within)*w)
    readings <- sum(w*s$index_readings)
    categories <- sum(w*s$index_categories)
    # The split is an identity in every stratum, so it must survive weighting.
    if (abs((readings-.5)-((categories-.5)+sum(within))) > 1e-10)
        stop("The category split failed to reproduce the index.", call.=FALSE)
    kept <- sum(s$information_categories)/sum(s$information_readings)
    # The stratified rank comparison: the effect adds with the weights, the
    # variances with their squares.
    rank <- function(parts) {
        m <- do.call(rbind, parts)
        c(effect=sum(w*m[, "effect"]), null=sum(w^2*m[, "null"]), observed=sum(w^2*m[, "observed"]))
    }
    list(rank_readings=rank(s$rank_readings), rank_categories=rank(s$rank_categories),
        n_reference=sum(s$n_reference), n_comparison=sum(s$n_comparison),n=sum(s$n), strata=nrow(s), strata_dropped=dropped,
        index_readings=readings, index_categories=categories, within=within,
        information_kept=kept, isolates_equivalent=sum(s$n)*kept,
        readings_vs_exact=sum(s$information_readings)/sum(s$information_exact))
}

mic_category_check <- function(report, breakpoints, labels=NULL, cluster=NULL,
                               n_boot=2000L, conf.level=.95, seed=NULL, n_perm=9999L) {
    check_conf_level(conf.level)
    if (!is_count(n_boot) || (n_boot>0L && n_boot<100L))
        stop("n_boot must be 0 or at least 100 draws.", call.=FALSE)
    if (!is_count(n_perm) || n_perm<999L)
        stop("n_perm must be at least 999 permutations.", call.=FALSE)
    schemes <- if (is.list(breakpoints)) breakpoints else list(breakpoints)
    if (!length(schemes) || !all(vapply(schemes, function(v)
            is.numeric(v) && length(v) && all(is.finite(v)) && all(v>0) && !is.unsorted(v, strictly=TRUE), logical(1))))
        stop("Each scheme needs increasing positive breakpoint concentrations.", call.=FALSE)
    auto <- vapply(schemes, function(v) paste(v, collapse="/"), character(1))
    nm <- names(schemes)
    if (is.null(nm)) nm <- auto else nm[!nzchar(nm)] <- auto[!nzchar(nm)]
    names(schemes) <- make.unique(nm)
    if (!is.null(labels) && (!is.list(labels) || length(labels)!=length(schemes) ||
            !all(lengths(labels)==lengths(schemes)+1L)))
        stop("Give one label per category of each scheme.", call.=FALSE)

    q <- review_inputs(report)
    d <- q$data
    n <- q$n
    x <- q$distribution
    if (!is.null(x)) {
        if (!identical(x$adjustment,"strata") || !identical(x$weighting,"isolate"))
            stop("Use exact adjustment strata and independent isolate weights.", call.=FALSE)
        arm <- x$group_index
        adjust <- q$z$strata
        standardize <- x$standardize
    } else {
        arm <- match(d[[q$group]], q$raw_levels)
        adjust <- setdiff(q$z$predictors, q$group)
        standardize <- "pooled"
    }
    if (!length(arm) || length(arm)!=nrow(d) || anyNA(arm) || !setequal(arm,1:2))
        stop("Use only the two observed groups in profile order.", call.=FALSE)
    if (any(n<=0) || !identical(attr(d$bounds,"scale"),"raw"))
        stop("Require positive frequencies and raw MIC bounds.", call.=FALSE)
    b <- mdc_intervals(d$bounds, seq_len(nrow(d)))
    panel <- as.character(d[[q$z$panel]])
    if (length(panel)!=nrow(d) || any(!panel %in% names(q$z$panels)))
        stop("Every reading needs a documented panel.", call.=FALSE)
    id <- if (is.null(cluster)) {
        if (!is.null(q$z$cluster)) as.character(d[[q$z$cluster]]) else NULL
    } else if (length(cluster)==1L && is.character(cluster) && cluster %in% names(d)) {
        as.character(d[[cluster]])
    } else {
        if (length(cluster)!=nrow(d)) stop("cluster must name a column or match the analysis rows.", call.=FALSE)
        as.character(cluster)
    }
    if (!is.null(id) && (anyNA(id) || !all(nzchar(id))))
        stop("Each reading needs a nonmissing cluster ID.", call.=FALSE)
    # One laboratory is no unit: its isolates are, as without the column. A report that keeps its
    # one laboratory as the unit has a reason to, such as isolates that were tested twice.
    one <- if (is.null(id)) q$z$one_unit
    if (is.null(q$z$cluster) && one_unit(id)) {
        one <- if (length(cluster)==1L) cluster else unnamed_unit
        id <- NULL
    }

    blocks <- panel_blocks(as.list(d[adjust]), nrow(d))
    grids <- lapply(blocks, function(i) {
        shared <- sort(Reduce(intersect, unname(q$z$panels[unique(panel[i])])))
        if (!length(shared)) stop("No shared concentration in a retained stratum.", call.=FALSE)
        shared
    })
    cells <- lapply(seq_along(blocks), function(h) {
        i <- blocks[[h]]
        g <- grids[[h]]
        k <- findInterval(b$left[i], g)
        if (any(k != findInterval(b$right[i], g, left.open=TRUE)))
            stop("A reading crosses a shared well. Report interval bounds instead.", call.=FALSE)
        k
    })
    # Counts per cluster, stratum, group and plate cell. The bootstrap draws whole
    # clusters, so every statistic is recomputed from one set of counts.
    units <- if (is.null(id)) rep("1", nrow(d)) else id
    u <- unique(units)
    width <- vapply(grids, length, integer(1))+1L
    offset <- cumsum(c(0L, 2L*width))
    M <- matrix(0, length(u), offset[length(offset)])
    row <- match(units, u)
    column <- integer(nrow(d))
    for (h in seq_along(blocks)) {
        i <- blocks[[h]]
        column[i] <- offset[h]+(arm[i]-1L)*width[h]+cells[[h]]+1L
    }
    index <- cbind(row, column)
    for (r in seq_len(nrow(d))) M[index[r,,drop=FALSE]] <- M[index[r,,drop=FALSE]]+n[r]
    unpack <- function(v) lapply(seq_along(blocks), function(h)
        list(v[offset[h]+seq_len(width[h])], v[offset[h]+width[h]+seq_len(width[h])]))

    observed <- colSums(M)
    base <- unpack(observed)
    fit <- lapply(schemes, function(cuts) category_scheme(base, grids, cuts, length(cuts), standardize))
    if (any(vapply(fit, is.null, logical(1))))
        stop("The MICs are compared on the concentrations that all plates share",
             if (length(adjust)) paste(" within each", paste(adjust, collapse=" and ")), " (",
             mdc_list(sort(unique(unlist(grids)))), " mg/L). None of them is a breakpoint of scheme: ",
             paste(names(schemes)[vapply(fit, is.null, logical(1))], collapse=", "),
             if (!length(adjust)) ". With strata in mic_distribution_report(), for example the laboratory, the plates need to agree only within each of them",
             ".", call.=FALSE)
    concentrations <- sort(unique(unlist(grids, use.names=FALSE)))
    single <- lapply(concentrations, function(c) category_scheme(base, grids, c, 1L, standardize))

    if (!is.null(seed)) {
        if (!is_count(seed)) stop("seed must be a nonnegative integer.", call.=FALSE)
        had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
        if (had) old <- get(".Random.seed", envir=.GlobalEnv)
        on.exit(if (had) assign(".Random.seed", old, envir=.GlobalEnv)
                else rm(".Random.seed", envir=.GlobalEnv), add=TRUE)
        set.seed(seed)
    }
    draws <- NULL
    if (n_boot>0L) {
        # without clusters every isolate is drawn on its own, so the counts themselves are
        if (is.null(id)) draws <- t(stats::rmultinom(n_boot, sum(observed), observed))
        else {
            G <- length(u)
            W <- matrix(stats::rmultinom(n_boot, G, rep(1/G, G)), n_boot, G, byrow=TRUE)
            draws <- W %*% M
        }
    }
    quantiles <- function(v) {
        v <- v[is.finite(v)]
        if (!length(v)) c(NA_real_, NA_real_) else
            unname(stats::quantile(v, c((1-conf.level)/2, 1-(1-conf.level)/2)))
    }
    # One pass over the draws for every statistic: refitting a scheme is cheap,
    # but unpacking the counts again for each one is not.
    statistics <- function(cnt) {
        z <- lapply(schemes, function(cuts) category_scheme(cnt, grids, cuts, length(cuts), standardize))
        y <- lapply(concentrations, function(c) category_scheme(cnt, grids, c, 1L, standardize))
        value <- function(f, g) if (is.null(f)) NA_real_ else g(f)
        c(vapply(z, value, numeric(1), function(f) f$index_readings),
          vapply(z, value, numeric(1), function(f) f$index_categories),
          vapply(z, value, numeric(1), function(f) (f$index_categories-.5)/(f$index_readings-.5)),
          vapply(z, value, numeric(1), function(f) f$information_kept),
          vapply(y, value, numeric(1), function(f) (f$index_categories-.5)/(f$index_readings-.5)))
    }
    boot <- if (is.null(draws)) NULL else apply(draws, 1L, function(v) statistics(unpack(v)))
    K <- length(schemes)
    part <- function(block, j) {
        if (is.null(boot)) return(c(NA_real_, NA_real_))
        quantiles(boot[(block-1L)*K+j, ])
    }
    share_part <- function(j) {
        if (is.null(boot)) return(c(NA_real_, NA_real_))
        quantiles(boot[4L*K+j, ])
    }

    # Do the readings, and does each set of categories, show a difference? One
    # criterion, that of mic_cutoff_scan(): the largest difference over the
    # concentrations of the plate, or over the breakpoints of the scheme, against
    # permuted group labels; with clusters of several isolates, the test of
    # scan_clusters().
    cells <- scan_cells(base, grids)
    moments <- scan_moments(cells)
    uses <- c(list(seq_along(cells$cuts)), lapply(schemes, function(cuts)
        which(vapply(cells$cuts, function(g) any(abs(cuts-g)<=1e-9*g), logical(1)))))
    if (!is.null(seed)) set.seed(seed)
    clusters <- if (!is.null(id) && length(u)<sum(n)) list(counts=M, grids=grids,
        columns=function(h, g) offset[h]+(g-1L)*width[h]+seq_len(width[h]))
    scan <- if (!is.null(clusters)) scan_clusters(M, clusters$columns, cells, moments, n_perm)
        else list(z=cells$stat$z, keep=cells$stat$keep, inflation=rep(1, length(cells$cuts)),
            reference=if (any(cells$stat$keep)) scan_permuted(cells$tabs, cells$stat, n_perm))
    judged <- vapply(uses, function(i) {
        i <- i[scan$keep[i]]
        if (!length(i)) return(c(p=1, critical=Inf))
        top <- do.call(pmax, as.data.frame(scan$reference[, match(i, which(scan$keep)), drop=FALSE]))+1e-9
        # the value a statistic has to exceed for a p-value below the level
        rank <- ceiling(round((1-conf.level)*(n_perm+1), 8)-1)
        c(p=(1+sum(top >= max(abs(scan$z[i]))))/(n_perm+1),
          critical=if (rank<1) Inf else sort(top, decreasing=TRUE)[rank])
    }, numeric(2), USE.NAMES=FALSE)
    p_scan <- judged[1L, ]

    index_differs <- function(k) {
        r <- part(1L, k)
        if (is.na(r[1L])) NA else (r[1L]>.5 || r[2L]<.5)
    }
    scheme_row <- function(k) {
        cuts <- schemes[[k]]
        f <- fit[[k]]
        r <- part(1L, k)
        a <- part(2L, k)
        # Without limits the difference is not ruled zero, so the share stands;
        # with limits that straddle a half it would divide by a difference the
        # data do not establish.
        ordered <- index_differs(k)
        s <- if (isFALSE(ordered)) c(NA_real_, NA_real_) else part(3L, k)
        untested <- cuts[!vapply(cuts, function(c)
            any(vapply(grids, function(g) any(abs(g-c)<=1e-9*c), logical(1))), logical(1))]
        data.frame(scheme=names(schemes)[k], breakpoints=paste(cuts, collapse=" "),
            untested=paste(untested, collapse=" "), n=f$n, strata=f$strata,
            strata_dropped=f$strata_dropped,
            index_readings=f$index_readings, readings_low=r[1L], readings_high=r[2L],
            readings_differ=p_scan[1L]<1-conf.level, p_readings=p_scan[1L],
            index_categories=f$index_categories, categories_low=a[1L], categories_high=a[2L],
            categories_differ=p_scan[k+1L]<1-conf.level, p_categories=p_scan[k+1L],
            share_shown=if (isFALSE(ordered)) NA_real_ else (f$index_categories-.5)/(f$index_readings-.5),
            share_low=s[1L], share_high=s[2L])
    }
    table <- do.call(rbind, lapply(seq_along(schemes), scheme_row))

    within <- do.call(rbind, lapply(seq_along(schemes), function(k) {
        cuts <- schemes[[k]]
        lab <- if (!is.null(labels)) labels[[k]] else
            c(paste0("<=", cuts[1L]),
              if (length(cuts)>1L) paste0("(", cuts[-length(cuts)], ", ", cuts[-1L], "]"),
              paste0("> ", cuts[length(cuts)]))
        v <- fit[[k]]$within
        d0 <- table$index_readings[k]-.5
        data.frame(scheme=names(schemes)[k], category=lab, part=v,
            share=if (isFALSE(index_differs(k))) NA_real_ else v/d0)
    }))

    profile <- do.call(rbind, lapply(seq_along(concentrations), function(j) {
        z <- single[[j]]
        if (is.null(z)) return(NULL)
        s <- share_part(j)
        data.frame(concentration=concentrations[j], n=z$n, strata=z$strata,
            index_categories=z$index_categories,
            share_shown=(z$index_categories-.5)/(z$index_readings-.5),
            share_low=s[1L], share_high=s[2L])
    }))
    rownames(profile) <- NULL

    planning <- do.call(rbind, lapply(seq_along(schemes), function(k) {
        f <- fit[[k]]
        # The observed number of readings times the resampled share, so the
        # limits carry the share's uncertainty and not the draw's size.
        e <- f$n*part(4L, k)
        r <- part(1L, k)
        a <- part(2L, k)
        data.frame(scheme=names(schemes)[k], n=f$n, n_reference=f$n_reference, n_comparison=f$n_comparison,
            information_kept=f$information_kept,
            isolates_equivalent=f$isolates_equivalent, isolates_low=e[1L], isolates_high=e[2L],
            multiplier=1/f$information_kept, readings_vs_exact=f$readings_vs_exact,
            effect_readings=f$rank_readings[["effect"]], null_readings=f$rank_readings[["null"]],
            observed_readings=f$rank_readings[["observed"]],
            effect_categories=f$rank_categories[["effect"]], null_categories=f$rank_categories[["null"]],
            observed_categories=f$rank_categories[["observed"]],
            # Variance of the index over the resampled clusters against its variance
            # for independent isolates: what clustering adds to a category comparison.
            # limits of the two indices minus a half, for the limits of the isolates needed
            effect_readings_low=r[1L]-.5, effect_readings_high=r[2L]-.5,
            effect_categories_low=a[1L]-.5, effect_categories_high=a[2L]-.5,
            design_effect_readings=if (is.null(boot) || is.null(id)) 1 else {
                v <- boot[k, ]
                stats::var(v[is.finite(v)])/f$rank_readings[["observed"]]
            },
            design_effect=if (is.null(boot) || is.null(id)) 1 else {
                v <- boot[K+k, ]
                stats::var(v[is.finite(v)])/f$rank_categories[["observed"]]
            })
    }))

    structure(list(table=table, within=within, profile=profile, planning=planning,
        scan=list(cells=cells, moments=moments, statistic=scan$z, use=uses,
                  inflation=scan$inflation, critical=judged[2L, ], clusters=clusters, n_perm=n_perm),
        best=profile$concentration[which.max(profile$share_shown)],
        groups=q$levels, standardize=standardize, conf.level=conf.level,
        n_boot=if (is.null(draws)) 0L else n_boot,
        clusters=if (is.null(id)) NA_integer_ else length(u), one_unit=one,
        # every concentration that some plate tests, to say what is not compared
        tested=sort(unique(unlist(q$z$panels[unique(panel)], use.names=FALSE))),
        cluster_column=if (is.null(cluster)) q$z$cluster else if (length(cluster)==1L) cluster,
        strata_columns=adjust,
        clusters_contributing=if (is.null(clusters)) NA_integer_ else as.integer(scan$contributing)),
        class="mic_category_check")
}

# What one set of categories shows, given what the MICs show. The direction is that of
# the largest difference of each scan.
category_share <- function(x, z) sprintf("%.1f%% of the isolates in %s against %.1f%% in %s above %s mg/L%s", 100*z$above_comparison,
    x$groups[2L], 100*z$above_reference, x$groups[1L], mdc_list(z$concentration), scan_contrary(x$scan, z, x$groups[2L], x$strata_columns))

category_answer <- function(x, k) {
    d <- x$table[k, ]
    s <- x$scan
    share <- function(z) category_share(x, z)
    mics <- scan_difference(s)
    cats <- scan_difference(s, k+1L)
    name <- scheme_words(d$scheme, d$breakpoints)
    if (is.null(cats)) return(list(text=paste0("Nothing can be said about ", name, "."), share=FALSE))
    found <- sprintf("(%s: %s)", mdc_p(d$p_categories), share(cats))
    side <- if (is.null(mics)) 0 else scan_side(s, mics)
    same <- !is.null(mics) && side*scan_side(s, cats)>=0
    text <- if (!d$readings_differ && !d$categories_differ)
        sprintf("There is nothing for %s to keep %s.", name, found)
    else if (!d$readings_differ)
        sprintf("Over the breakpoints alone %s show a difference %s.", name, found)
    else if (!d$categories_differ) sprintf("%s do not show the difference %s.", name, found)
    else if (!same) sprintf("%s show a difference in the other direction %s.", name, found)
    else sprintf("%s also differ and show the difference %s.", name, found)
    # a share stands for a part of the difference only when both run in one direction, and
    # when the whole plate, on which the share rests, runs that way too
    part <- d$share_shown
    ok <- d$readings_differ && same && (d$index_readings-.5)*side>0 && is.finite(part) && part>=0 && part<=1
    if (ok) text <- paste0(text, sprintf(" They keep %.1f%% of the difference between the MICs%s.", 100*part,
        if (is.finite(d$share_low) && is.finite(d$share_high)) sprintf(" (%s%% limits %s to %s)", format(100*x$conf.level),
            if (d$share_low<0) "below 0%" else sprintf("%.1f%%", 100*d$share_low),
            if (d$share_high>1) "above 100%" else sprintf("%.1f%%", 100*d$share_high)) else ""))
    list(text=paste0(toupper(substr(text, 1L, 1L)), substring(text, 2L)), share=ok)
}

print.mic_category_check <- function(x, ...) {
    d <- x$table
    mics <- scan_difference(x$scan)
    mdc_say(x$groups[2L], " versus ", x$groups[1L], ": do the categories show the difference between the MICs?")
    top <- if (is.null(mics)) "" else paste0(": ", category_share(x, mics))
    left <- mdc_left_out(x$tested, x$scan$cells$cuts, x$strata_columns)
    if (d$readings_differ[1L]) mdc_say("The MICs differ (", mdc_p(d$p_readings[1L]), top, ").")
    else mdc_say(if (is.null(left)) "The MICs show" else "At the concentrations that can be compared the MICs show", " no difference (", mdc_p(d$p_readings[1L]), if (nzchar(top)) paste0("; the largest", top), ").")
    answers <- lapply(seq_len(nrow(d)), function(k) category_answer(x, k))
    for (a in answers) mdc_say(a$text)
    if (!is.null(left)) mdc_say(left, if (!length(x$strata_columns))
        " With strata in mic_distribution_report(), for example the laboratory, the plates need to agree only within each of them.")
    kept <- which(vapply(answers, function(a) a$share, logical(1)))
    if (length(kept)) mdc_say("The percentage kept compares every isolate of one group with every isolate of the other: ",
        "how much more often the higher MIC is in one group, and how much of that is left when only the category is known.")

    s <- x$scan
    rows <- do.call(rbind, lapply(seq_len(nrow(d)), function(k) {
        use <- s$use[[k+1L]]
        if (!length(use)) return(NULL)
        z <- do.call(rbind, lapply(use, function(i) scan_above(s, i)))
        data.frame(scheme=d$scheme[k], above_mg_L=z$concentration, a=paste0(mdc_value(100*z$above_reference), "%"),
            b=paste0(mdc_value(100*z$above_comparison), "%"), change_pp=mdc_value(100*(z$above_comparison-z$above_reference), TRUE),
            isolates=z$isolates)
    }))
    if (!is.null(rows)) {
        heads <- mdc_heads(x$groups[1L], x$groups[2L])
        names(rows)[3:4] <- heads
        cat("Percentage of isolates above each breakpoint\n")
        print(rows, row.names=FALSE, ...)
        mdc_heads_note(x$groups[1L], x$groups[2L])
        mdc_say("change_pp: ", heads[2L], " minus ", heads[1L], " in percentage points; isolates: those on plates that test the breakpoint.")
    }
    # the parts add up to the difference; as percentages they can be read only when none is negative
    w <- x$within[x$within$scheme %in% d$scheme[kept], ]
    if (nrow(w) && all(is.finite(w$share)) && all(w$share>=0 & w$share<=1)) {
        cat("Part of the difference between the MICs that stays inside a category\n")
        print(data.frame(scheme=w$scheme, category_mg_L=w$category, part=paste0(mdc_value(100*w$share), "%")), row.names=FALSE, ...)
    }
    # the best breakpoint can lie where the MICs run the other way; then it shows another difference
    at <- which(abs(x$scan$cells$cuts-x$best)<=1e-9*x$best)
    if (d$readings_differ[1L] && length(at) && any(x$profile$share_shown>0, na.rm=TRUE) &&
        scan_side(x$scan, scan_above(x$scan, at[1L]))*scan_side(x$scan, mics)>0)
        mdc_say("Of all single breakpoints the one at ", mdc_list(x$best), " mg/L would show most of the difference. ",
            "It was found on these MICs, so it is not a proposal for a breakpoint.")
    for (k in which(nzchar(d$untested))) mdc_say("No plate tests ", mdc_list(strsplit(d$untested[k], " ", fixed=TRUE)[[1L]]),
        " mg/L, so this breakpoint of ", d$scheme[k], " is not used.")
    unit <- if (length(x$strata_columns)) paste("combinations of", mdc_list(x$strata_columns)) else "groups of isolates"
    if (length(x$strata_columns)==1L) unit <- paste("values of", x$strata_columns)
    for (k in which(d$strata_dropped>0L)) mdc_say(d$scheme[k], ": ", d$strata_dropped[k], " of ", d$strata[k]+d$strata_dropped[k], " ", unit,
        if (d$strata_dropped[k]==1L) " is left out, because its plates test no breakpoint or it holds one group only." else
            " are left out, because their plates test no breakpoint or they hold one group only.")
    mdc_say("p comes from ", x$scan$n_perm, " random draws without a difference between the groups, for the largest difference over all concentrations (MICs) or over ",
        "the breakpoints (categories), as in mic_cutoff_scan().")
    if (is.na(x$clusters)) mdc_say(if (is.null(x$one_unit)) "Every isolate counts as independent." else one_unit_words(x$one_unit),
        if (x$n_boot && length(kept)) paste0(" The limits come from ", x$n_boot, " draws of the isolates."))
    else mdc_say(if (x$clusters==1L) "The independent unit is the one" else paste("The independent units are the", x$clusters),
        if (is.null(x$cluster_column)) " cluster" else " value", if (x$clusters>1L) "s", if (!is.null(x$cluster_column)) paste(" of the column", x$cluster_column),
        ", not the isolates.", if (x$n_boot && length(kept)) paste0(" The limits come from ", x$n_boot, " draws of them."))
    # with k clusters no p-value below the chance that all lean the same way by accident
    k <- x$clusters_contributing
    if (length(k) && !is.na(k) && 2^(1-k) >= 1-x$conf.level)
        writeLines(strwrap(sprintf(paste("%d cluster%s to the comparison: no p-value below %.3g is possible, so no",
            "difference can be shown at the %s%% level. At least %d clusters that hold both groups are needed."),
            k, if (k==1L) " adds" else "s add", min(1, 2^(1-k)), format(100*(1-x$conf.level)),
            floor(1-log2(1-x$conf.level))+1L), 78, exdent=2L))
    invisible(x)
}
