# One report of a comparison of two groups of isolates: the seven questions of mic_compare() and the evidence
# behind each answer, written by write_mic_report() as one HTML file. The app of the package calls the same two
# functions, so that both give the same report.

report_count <- function(n) formatC(n, format = "d", big.mark = ",")
report_pct <- function(v) sprintf("%.1f%%", 100 * v)
report_p <- function(p) if (is.na(p)) "p not computed" else if (p < .001) "p < 0.001" else sprintf("p = %.3f", p)
report_p_cell <- function(p) ifelse(p < .001, "<0.001", sprintf("%.3f", p))
report_mg <- function(v) format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
report_trim <- function(x, n) ifelse(nchar(x) > n, paste0(substr(x, 1L, n - 1L), "\u2026"), x)
report_range <- function(v) {
    v <- v[is.finite(v)]
    if (!length(v)) return(NA_character_)
    a <- sprintf("%.0f", 100 * min(v)); b <- sprintf("%.0f", 100 * max(v))
    if (a == b) paste0(a, "%") else paste0(a, " to ", b, "%")
}

# Does the plate of an isolate tell whether its MIC lies above x? TRUE above, FALSE at or below, NA unknown.
report_above <- function(b, x) ifelse(b$left >= x, TRUE, ifelse(b$right <= x, FALSE, NA))

# Counts of isolates at every recorded result, both groups, in the order of the concentrations.
report_distribution <- function(b, g, groups) {
    # results with the same label (such as 4 mg/L read from plates with and without 2 mg/L) are counted together
    label <- report_label(b$left, b$right)
    u <- b[!duplicated(label), c("left", "right")]
    u$label <- label[!duplicated(label)]
    u <- u[order(u$right, u$left <= 0, u$left, decreasing = c(FALSE, TRUE, FALSE), method = "radix"), , drop = FALSE]
    data.frame(label = u$label, left = u$left, right = u$right,
               n_reference = as.integer(vapply(u$label, function(z) sum(label == z & g == groups[1L]), 1L)),
               n_comparison = as.integer(vapply(u$label, function(z) sum(label == z & g == groups[2L]), 1L)),
               row.names = NULL, stringsAsFactors = FALSE)
}

# The percentage above x in every laboratory that holds both groups with isolates whose plates tell it.
report_laboratories <- function(b, g, lab, groups, x) {
    above <- report_above(b, x)
    out <- lapply(sort(unique(lab)), function(l) {
        i <- lab == l
        # a laboratory counts only where its plates tell the answer for every isolate, as in the scan
        if (anyNA(above[i])) return(NULL)
        r <- i & g == groups[1L]; c <- i & g == groups[2L]
        if (!any(r) || !any(c)) return(NULL)
        data.frame(laboratory = l, n_reference = sum(r), n_comparison = sum(c), reference = mean(above[r]),
                   comparison = mean(above[c]), stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, out)
    if (is.null(out)) return(NULL)
    out$change <- out$comparison - out$reference
    out
}

# Percentage above x in every period, with a Wilson interval, and the percentage resistant.
report_years <- function(b, period, x, breakpoint, levels) {
    above <- report_above(b, x)
    z <- stats::qnorm(.975)
    do.call(rbind, lapply(levels, function(p) {
        i <- period == p & !is.na(above)
        n <- sum(i); k <- sum(above[i])
        w <- if (n) (k / n + z^2 / (2 * n) + c(-1, 1) * z * sqrt(k / n * (1 - k / n) / n + z^2 / (4 * n^2))) / (1 + z^2 / n) else c(NA, NA)
        res <- NA_real_
        if (!is.null(breakpoint)) {
            r <- report_above(b[period == p, , drop = FALSE], breakpoint)
            if (any(!is.na(r))) res <- mean(r, na.rm = TRUE)
        }
        data.frame(period = p, isolates = n, above = if (n) k / n else NA_real_, low = w[1L], high = w[2L], resistant = res,
                   stringsAsFactors = FALSE)
    }))
}

report_plates <- function(b, g, groups) {
    plate <- paste0(report_mg(b$panel_min), " to ", report_mg(b$panel_max))
    has <- !is.null(b$panel_min) && !all(is.na(b$panel_min))
    if (!has) return(NULL)
    inside <- b$left > 0 & is.finite(b$right)
    do.call(rbind, lapply(groups, function(h) {
        i <- g == h
        data.frame(group = h, isolates = sum(i), below = sum(i & b$left <= 0), inside = sum(i & inside),
                   above = sum(i & !is.finite(b$right)), ranges = length(unique(plate[i])), stringsAsFactors = FALSE)
    }))
}

# One row per isolate: the scan and the model count rows.
report_rows <- function(x) {
    data <- if (inherits(x, "mic_import")) x$data else x
    if (inherits(x, "mic_import") && !is.null(x$count_column) && x$count_column %in% names(data)) {
        k <- data[[x$count_column]]
        data <- data[rep(seq_len(nrow(data)), ifelse(is.na(k), 0L, k)), , drop = FALSE]
        rownames(data) <- NULL
    }
    data
}

# The rows that cannot be compared, with the reason: nothing leaves the data without being counted in the report.
report_left_out <- function(data, x, group, laboratory, antibiotic, drug) {
    blank <- function(v) is.na(v) | !nzchar(trimws(as.character(v)))
    reason <- rep(NA_character_, nrow(data))
    if (!is.null(laboratory)) reason[blank(data[[laboratory]])] <- "no laboratory named"
    unread <- is.na(data$bounds$left) | is.na(data$bounds$right)
    reason[unread] <- "missing or unreadable MIC"
    if (inherits(x, "mic_import") && nrow(x$problems) && ".mic_row" %in% names(data)) {
        why <- x$problems$explanation[match(data$.mic_row, x$problems$row)]
        reason[unread & !is.na(why)] <- why[unread & !is.na(why)]
    }
    reason[blank(data[[group]])] <- paste("no value in the column", group)
    if (!is.null(antibiotic)) reason[blank(data[[antibiotic]])] <- paste("no value in the column", antibiotic)
    reason
}

report_mic_text <- function(v) gsub(">=", "\u2265", gsub("<=", "\u2264", v, fixed = TRUE), fixed = TRUE)

# What a reader looks for first: MIC50, MIC90, and the percentages above the breakpoint and above the cutoff.
report_summary <- function(b, g, groups, n, scan, row_cut, cutoff, breakpoint, unit) {
    q <- lapply(groups, function(h) report_mic_text(mic_quantile_bounds(b[g == h, , drop = FALSE], c(.5, .9))$mic))
    inside <- b$left > 0 & is.finite(b$right)
    row <- function(what, a, c, p = "") data.frame(what = what, reference = a, comparison = c, p = p, stringsAsFactors = FALSE)
    at <- function(what, r, p) row(what, report_pct(r$above_reference), report_pct(r$above_comparison), sub("^p (= )?", "", report_p(p)))
    bp <- if (!is.null(scan$breakpoints) && nrow(scan$breakpoints)) scan$breakpoints[1L, , drop = FALSE]
    rbind(row("Isolates", report_count(n[1L]), report_count(n[2L])),
          row(sprintf("MIC50 (%s)", unit), q[[1L]][1L], q[[2L]][1L]),
          row(sprintf("MIC90 (%s)", unit), q[[1L]][2L], q[[2L]][2L]),
          row("MIC inside the tested range", report_pct(mean(inside[g == groups[1L]])), report_pct(mean(inside[g == groups[2L]]))),
          if (!is.null(bp)) { if (identical(bp$status, "compared")) at(sprintf("Resistant (MIC above %s %s)", report_mg(breakpoint), unit), bp, bp$p_value)
              else row(sprintf("Resistant (MIC above %s %s)", report_mg(breakpoint), unit), "\u2013", "\u2013", "not told by the plates") },
          if (scan$differ && !isTRUE(cutoff == breakpoint)) at(sprintf("MIC above %s %s, the largest difference", report_mg(cutoff), unit), row_cut, scan$p_value))
}

# The finding in plain words, without test statistics.
report_conclusion <- function(scan, row_cut, cutoff, breakpoint, groups, unit, summary, series_row) {
    a <- groups[1L]; c <- groups[2L]
    shares <- function(r) {
        plain <- c(r$above_reference, r$above_comparison); within <- c(r$within_reference, r$within_comparison)
        odd <- scan_misleads(plain, within)
        list(v = report_pct(if (odd) within else plain), where = if (odd) ", within laboratories," else "")
    }
    bp <- if (!is.null(scan$breakpoints) && nrow(scan$breakpoints)) scan$breakpoints[1L, , drop = FALSE]
    main <- if (scan$differ) {
        s <- shares(row_cut)
        more <- scan$table$statistic[which(scan$table$cutoff == scan$cutoff)[1L]] > 0
        sprintf("%s isolates%s had an MIC above %s %s in %s than in %s: %s against %s.", if (more) "More" else "Fewer", s$where,
                report_mg(cutoff), unit, c, a, s$v[2L], s$v[1L])
    } else sprintf("No difference in the MICs was shown between %s and %s at any tested concentration.", c, a)
    res <- if (!is.null(bp) && identical(bp$status, "compared") && !(scan$differ && isTRUE(cutoff == breakpoint))) {
        s <- shares(bp)
        sprintf("The percentage resistant%s %s: %s against %s.", s$where, if (isTRUE(bp$differ)) "changed" else "shows no change", s$v[2L], s$v[1L])
    }
    q <- summary[2:3, ]
    say <- function(name, i) if (q$reference[i] == q$comparison[i]) sprintf("%s was %s %s in both", name, q$reference[i], unit)
        else sprintf("%s was %s %s in %s and %s %s in %s", name, q$reference[i], unit, a, q$comparison[i], unit, c)
    last <- if (scan$differ && !is.null(series_row)) switch(as.character(series_row$status), kept = "The change lasted into the later periods.",
        partly = "The change lasted in part.", returned = "In the later periods it went back.")
    paste(c(main, res, paste0(say("MIC50", 1L), "; ", say("MIC90", 2L), "."), last), collapse = " ")
}

# The sentence of the scan; a shift of one dilution is stated once, in the sixth answer, unless the change exceeds it.
report_scan_sentence <- function(scan) {
    if (!is.null(scan$beyond) && !isTRUE(scan$beyond$differ)) scan$beyond <- NULL
    scan_sentence(scan, laboratory_words)
}

mic_report <- function(x, group, reference = NULL, comparison = NULL, drug = NULL, antibiotic = NULL,
                       laboratory = NULL, control = NULL, breakpoint = NULL, organism = NULL, margin = 1L,
                       n_perm = 9999L, conf.level = .95, seed = 1L, title = NULL, author = NULL, date = Sys.Date()) {
    given <- list(organism = organism, title = title, author = author)
    data <- report_rows(x)
    if (!is.data.frame(data) || !is.data.frame(data$bounds))
        stop("x must be the result of import_mic_table(), or a data frame with a column bounds of MIC intervals.", call. = FALSE)
    if (!is.character(group) || length(group) != 1L || !group %in% names(data)) stop("group must name a column.", call. = FALSE)
    if (!is.null(laboratory) && (!is.character(laboratory) || length(laboratory) != 1L || !laboratory %in% names(data)))
        stop("laboratory must name a column.", call. = FALSE)
    if (!is.null(breakpoint) && (!is.numeric(breakpoint) || length(breakpoint) != 1L || !is.finite(breakpoint) || breakpoint <= 0))
        stop("breakpoint must be one positive concentration.", call. = FALSE)
    if (!is.null(antibiotic) && (!antibiotic %in% names(data) || is.null(drug)))
        stop("antibiotic must name a column, and drug the antibiotic to report.", call. = FALSE)
    if (is.null(antibiotic)) {
        known <- names(data)[tolower(names(data)) %in% c("antibiotic", "antimicrobial", "antimicrobial_agent", "agent", "drug")]
        if (length(known)) {
            held <- unique(stats::na.omit(as.character(data[[known[1L]]])))
            if (length(held) == 1L) { if (is.null(drug)) drug <- held } else if (length(held) > 1L) {
                if (is.null(drug)) stop(sprintf("The column %s holds %d antibiotics; name the one to report in drug.", known[1L], length(held)),
                                        call. = FALSE)
                antibiotic <- known[1L]
            }
        }
    }
    if (!is.null(antibiotic) && !any(as.character(data[[antibiotic]]) %in% drug)) stop("No MIC of the antibiotic ", drug, " in the data.", call. = FALSE)
    reason <- report_left_out(data, x, group, laboratory, antibiotic, drug)
    counted <- if (is.null(antibiotic)) rep(TRUE, nrow(data)) else as.character(data[[antibiotic]]) %in% drug | is.na(data[[antibiotic]]) | !nzchar(trimws(as.character(data[[antibiotic]])))
    group_all <- as.character(data[[group]])
    # rows without a group or a laboratory cannot be compared; unreadable MICs are left to mic_compare()
    data <- data[!(grepl("^no (value|laboratory)", reason) & !is.na(reason)), , drop = FALSE]
    all_rows <- data
    main <- if (!is.null(antibiotic)) data[as.character(data[[antibiotic]]) %in% drug, , drop = FALSE] else data
    main <- main[!is.na(main$bounds$left) & !is.na(main$bounds$right) & !is.na(main[[group]]), , drop = FALSE]
    if (!nrow(main)) stop("No readable MIC to report.", call. = FALSE)
    if (is.null(organism)) {
        o <- names(main)[tolower(names(main)) %in% c("organism", "species", "microorganism", "bacterium")]
        if (length(o)) { v <- unique(stats::na.omit(as.character(main[[o[1L]]]))); if (length(v) == 1L) organism <- v }
    }
    g_all <- main[[group]]
    levels_all <- if (is.factor(g_all)) levels(droplevels(g_all)) else {
        u <- unique(as.character(g_all)); num <- suppressWarnings(as.numeric(u))
        if (!anyNA(num)) u[order(num)] else sort(u)
    }
    if (length(levels_all) < 2L) stop("group must hold at least two groups.", call. = FALSE)
    if (is.null(reference) != is.null(comparison) && length(levels_all) > 2L)
        stop("Give both reference and comparison, or neither.", call. = FALSE)
    if (is.null(reference) && is.null(comparison)) {
        reference <- levels_all[length(levels_all) - 1L]; comparison <- levels_all[length(levels_all)]
    } else if (is.null(reference)) reference <- setdiff(levels_all, as.character(comparison))[1L]
    else if (is.null(comparison)) comparison <- setdiff(levels_all, as.character(reference))[1L]
    groups <- as.character(c(reference, comparison))
    counted <- counted & (group_all %in% groups | grepl("^no value", reason))
    left_out <- list(n = sum(counted & !is.na(reason)), of = sum(counted), reasons = sort(table(reason[counted]), decreasing = TRUE))
    if (!all(groups %in% levels_all) || groups[1L] == groups[2L])
        stop("reference and comparison must be two different groups of the column ", group, ".", call. = FALSE)

    pair <- main[as.character(main[[group]]) %in% groups, , drop = FALSE]
    pair[[group]] <- factor(as.character(pair[[group]]), groups)
    pair_all <- all_rows[as.character(all_rows[[group]]) %in% groups, , drop = FALSE]
    pair_all[[group]] <- factor(as.character(pair_all[[group]]), groups)
    ctl <- NULL; control_left <- 0L
    if (!is.null(control)) {
        ctl <- report_rows(control)
        if (!group %in% names(ctl)) stop("control needs the column ", group, ".", call. = FALSE)
        control_left <- sum(is.na(ctl[[group]]))
        ctl <- ctl[as.character(ctl[[group]]) %in% groups, , drop = FALSE]
        ctl[[group]] <- factor(as.character(ctl[[group]]), groups)
    }
    compared <- mic_compare(pair_all, group, drug = if (!is.null(antibiotic)) drug, antibiotic = antibiotic, laboratory = laboratory,
                            control = ctl, breakpoint = breakpoint, margin = margin, n_perm = n_perm, conf.level = conf.level, seed = seed)
    scan <- compared$scan
    alpha <- 1 - conf.level
    b <- pair$bounds; g <- as.character(pair[[group]]); lab <- if (!is.null(laboratory)) as.character(pair[[laboratory]])
    n <- c(sum(g == groups[1L]), sum(g == groups[2L]))
    cutoff <- if (scan$differ) scan$cutoff else scan$table$cutoff[which.min(replace(scan$table$p_adjusted, is.na(scan$table$p_adjusted), Inf))]
    if (!length(cutoff)) cutoff <- NA_real_
    row_cut <- if (is.finite(cutoff)) scan$table[scan$table$cutoff == cutoff, , drop = FALSE] else NULL
    unit <- attr(b, "unit"); if (is.null(unit)) unit <- "mg/L"

    # the ratio of the MICs, with the laboratory held equal
    model <- NULL; model_error <- NULL
    fit_data <- pair
    rhs <- paste0("`", group, "`")
    if (!is.null(laboratory)) { fit_data[[laboratory]] <- factor(fit_data[[laboratory]]); if (nlevels(fit_data[[laboratory]]) > 1L) rhs <- paste0(rhs, " + `", laboratory, "`") }
    model <- tryCatch({
        f <- stats::as.formula(paste("bounds ~", rhs))
        cl <- !is.null(laboratory) && nlevels(fit_data[[laboratory]]) > 1L
        fit <- if (cl) fit_micsurv(f, fit_data, cluster = laboratory) else fit_micsurv(f, fit_data)
        nd <- data.frame(factor(groups, groups)); names(nd) <- group
        if (!is.null(laboratory)) nd[[laboratory]] <- factor(rep(levels(fit_data[[laboratory]])[1L], 2L), levels(fit_data[[laboratory]]))
        mic_identification_report(fit, nd, group = group, uncertainty = if (cl) "cluster_cr2" else "model")
    }, error = function(e) { model_error <<- conditionMessage(e); NULL })

    # two groups of isolates, and the plates that the two groups share
    mixture <- tryCatch(suppressWarnings(mic_tail_mixture(stats::as.formula(paste0("bounds ~ `", group, "`")), pair, component = "shift")),
                        error = function(e) NULL)
    mixture <- if (!is.null(mixture) && identical(mixture$status, "ok")) list(share = mixture$share)
    shared <- if (inherits(x, "mic_import")) tryCatch({
        y <- x
        y$data <- x$data[x$data$.mic_row %in% pair$.mic_row, , drop = FALSE]
        comparability_sentences(mic_panel_comparability(y, group = group, reference = groups[1L], comparison = groups[2L]))[1L]
    }, error = function(e) NULL)

    dist <- report_distribution(b, g, groups)
    labs <- if (!is.null(laboratory) && is.finite(cutoff)) report_laboratories(b, g, lab, groups, cutoff)
    plates <- report_plates(b, g, groups)

    # every period, when the group holds more than two
    years <- NULL; series <- NULL; series_row <- NULL; series_error <- NULL
    if (length(levels_all) > 2L && is.finite(cutoff)) {
        years <- report_years(main$bounds, as.character(main[[group]]), cutoff, breakpoint, levels_all)
        series <- tryCatch(mic_series_scan(main$bounds, factor(as.character(main[[group]]), levels_all),
                                           strata = if (!is.null(laboratory)) as.character(main[[laboratory]]),
                                           cluster = if (!is.null(laboratory)) as.character(main[[laboratory]]),
                                           margin = margin, n_perm = n_perm, conf.level = conf.level, seed = seed),
                           error = function(e) { series_error <<- conditionMessage(e); NULL })
        if (!is.null(series)) {
            t <- series$table
            k <- which(as.character(t$period) == groups[2L] & as.character(t$previous) == groups[1L])
            if (length(k)) series_row <- t[k[1L], , drop = FALSE]
        }
    }

    answers <- report_answers(scan = scan, compared = compared, model = model, model_error = model_error, b = b, g = g, groups = groups,
                              n = n, cutoff = cutoff, row_cut = row_cut, labs = labs, laboratory = laboratory, breakpoint = breakpoint,
                              alpha = alpha, unit = unit, years = years, series_row = series_row, levels_all = levels_all,
                              margin = margin, control = ctl, mixture = mixture)
    summary <- report_summary(b, g, groups, n, scan, row_cut, cutoff, breakpoint, unit)
    conclusion <- report_conclusion(scan, row_cut, cutoff, breakpoint, groups, unit, summary, series_row)
    if (is.null(title)) title <- paste(c(if (!is.null(drug)) paste0("MICs of ", drug), if (!is.null(organism)) organism), collapse = " in ")
    if (!nzchar(title)) title <- "MIC report"
    settings <- list(group = group, reference = groups[1L], comparison = groups[2L], drug = drug, antibiotic = antibiotic,
                     laboratory = laboratory, breakpoint = breakpoint, organism = organism, margin = margin, n_perm = n_perm,
                     conf.level = conf.level, seed = seed, unit = unit, control = !is.null(ctl), given = given)
    structure(list(title = title, author = author, date = as.character(date), settings = settings, groups = groups, n = n,
                   levels = levels_all, conclusion = conclusion, summary = summary, left_out = left_out, control_left = control_left, answers = answers, compare = compared, model = model, model_error = model_error,
                   distribution = dist, laboratories = labs, plates = plates, plates_shared = shared, mixture = mixture, years = years, series = series,
                   series_row = series_row, series_error = series_error, cutoff = cutoff,
                   isolates = nrow(pair), fingerprint = report_fingerprint(pair, group, laboratory), laboratory_count = if (!is.null(lab)) length(unique(lab)) else NA_integer_,
                   version = as.character(utils::packageVersion("micsurv")), r_version = R.version$version.string),
              class = "mic_report")
}

report_answers <- function(scan, compared, model, model_error, b, g, groups, n, cutoff, row_cut, labs, laboratory, breakpoint,
                           alpha, unit, years, series_row, levels_all, margin, control, mixture = NULL) {
    one <- function(question, answer, flag = FALSE, detail = NULL) list(question = question, answer = answer, flag = flag, detail = detail)
    mg <- function(v) paste(report_mg(v), unit)
    inside <- b$left > 0 & is.finite(b$right)
    word_group <- if (all(grepl("^[0-9]{4}$", groups))) "years" else "groups"
    within <- !is.null(laboratory) && !scan$one_unit

    # 1
    limits <- unique(report_label(b$left, b$right)[!inside])
    limits <- limits[order(grepl("^>", limits), suppressWarnings(as.numeric(gsub("[^0-9.]", "", limits))))]
    q1 <- one("Did the plate measure the MIC?", paste0(
        sprintf("For %s and %s of the isolates", report_pct(mean(inside[g == groups[1L]])), report_pct(mean(inside[g == groups[2L]]))),
        if (length(limits)) sprintf("; the others are %s %s.", report_or(limits), unit) else "."),
        detail = "Isolates with an MIC inside the tested range of their plate, in the two groups; for the others only a limit is known.")

    # 2
    q2 <- if (within && !is.null(row_cut) && nrow(row_cut)) {
        bp <- scan$breakpoints
        at_bp <- if (!is.null(bp) && nrow(bp)) {
            s <- bp$strata[1L]
            if (s == scan$strata) sprintf(", all of them at %s", mg(bp$breakpoint[1L])) else sprintf(", %d at %s", as.integer(s), mg(bp$breakpoint[1L]))
        } else ""
        one(sprintf("Can the %s be compared?", word_group),
            sprintf("%d of %d laboratories can be compared at %s%s.", as.integer(row_cut$strata), as.integer(scan$strata), mg(cutoff), at_bp),
            detail = "Laboratories whose plates tell, in both groups, which isolates have an MIC above the concentration.")
    } else if (!is.null(row_cut) && nrow(row_cut)) {
        one(sprintf("Can the %s be compared?", word_group),
            if (row_cut$isolates == sum(n)) sprintf("Yes: at %s the plates of all %s isolates tell which MICs are higher.", mg(cutoff), report_count(sum(n)))
            else sprintf("At %s the plates of %s of the %s isolates tell which MICs are higher.", mg(cutoff), report_count(row_cut$isolates), report_count(sum(n))))
    } else one(sprintf("Can the %s be compared?", word_group), "No tested concentration tells, in both groups, which MICs are higher.", flag = TRUE)

    # 3
    q3 <- if (is.null(model)) one("By how many dilutions?", paste("No ratio: the model could not be fitted.", model_error))
    else {
        t <- model$table
        if (isTRUE(t$ratio_withheld)) {
            why <- if (within && !is.null(model$within) && !is.null(model$within$levels_on_plate))
                sprintf("both MIC50 were measured in only %d of %d laboratories.", as.integer(model$within$levels_on_plate), as.integer(model$within$levels))
            else sub("^([^.]*[.]).*$", "\\1", t$reason)
            one("By how many dilutions?", paste0("Not reported: ", sub("^(.)", "\\L\\1", why, perl = TRUE)))
        } else if (is.finite(t$ratio)) {
            d <- log2(t$ratio)
            one("By how many dilutions?", sprintf("The MICs of %s are %s times those of %s (95%% CI %s to %s), %s%.2f of a twofold dilution.",
                groups[2L], formatC(t$ratio, format = "fg", digits = 3), groups[1L], formatC(t$conf.low, format = "fg", digits = 3),
                formatC(t$conf.high, format = "fg", digits = 3), if (d >= 0) "+" else "\u2212", abs(d)), flag = t$conf.low > 1 || t$conf.high < 1,
                detail = t$sentence)
        } else one("By how many dilutions?", t$sentence)
    }

    # 4
    bp_row <- if (!is.null(scan$breakpoints) && nrow(scan$breakpoints)) scan$breakpoints[1L, , drop = FALSE]
    sir <- if (is.null(bp_row)) "" else if (isTRUE(bp_row$differ)) "; the percentage resistant shows it too." else "; the percentage resistant does not show it."
    q4 <- if (scan$differ) one("At which concentration?",
        sprintf("MIC >%s in %s and then %s (%s)%s", mg(cutoff), report_pct(row_cut$above_reference), report_pct(row_cut$above_comparison),
                report_p(scan$p_value), if (nzchar(sir)) sir else "."), flag = TRUE)
    else one("At which concentration?", sprintf("At no tested concentration was a difference shown (%s).", report_p(scan$p_value)))

    # 5
    sig <- scan$table$cutoff[!is.na(scan$table$p_adjusted) & scan$table$p_adjusted < alpha]
    dir <- if (scan$differ) { at <- which(scan$table$cutoff == scan$cutoff); if (scan$table$statistic[at] > 0) "rose" else "fell" } else NA
    q5 <- if (is.null(breakpoint)) one("All isolates or one group?", "Give a breakpoint or ECOFF to tell a change of all MICs from a change in the group with high MICs.")
    else {
        below <- any(sig < breakpoint); at_above <- any(sig >= breakpoint) || isTRUE(bp_row$differ)
        res <- if (is.null(bp_row)) "" else if (isTRUE(bp_row$differ)) "The percentage resistant changed too." else "The percentage resistant shows no change."
        if (below && !at_above) one("All isolates or one group?", paste(sprintf("Among isolates that are not resistant the MICs %s.", dir), res), flag = TRUE)
        else if (!below && at_above) one("All isolates or one group?", sprintf("Isolates with MICs above %s became %s common; below it no change was shown.",
                                                                                mg(breakpoint), if (identical(dir, "fell")) "less" else "more"), flag = TRUE)
        else if (below && at_above) one("All isolates or one group?", sprintf("MICs %s below and above %s, as if all MICs had moved.", dir, mg(breakpoint)), flag = TRUE)
        else one("All isolates or one group?", "No change shown on either side of the breakpoint.")
    }

    if (!is.null(mixture)) q5$detail <- sprintf("A model of two groups of isolates places %s of them in the group with higher MICs.", report_pct(mixture$share))

    # 6
    beyond <- scan$beyond
    beyond_words <- if (is.null(beyond)) "" else if (isTRUE(beyond$differ)) sprintf("Shown to exceed %s", if (margin == 1L) "one dilution" else paste(margin, "dilutions"))
        else sprintf("Not shown to exceed %s", if (margin == 1L) "one dilution, the usual reproducibility of MIC testing" else paste(margin, "dilutions"))
    ctl <- compared$control
    test_words <- if (is.null(control)) { if (scan$differ) "; results of a control strain would tell a change of the test from a change of the isolates." else "." }
        else if (is.null(ctl) || ctl$n_reference == 0L || ctl$n_comparison == 0L) "; the control strain was not tested in both groups."
        else if (isTRUE(ctl$differ)) sprintf("; the control strain changed too (%s).", report_p(ctl$p_value))
        else if (isTRUE(ctl$shift_excluded)) "; the control strain rules out a shift of the test."
        else "; the control strain does not rule out a shift of the test."
    if (!nzchar(beyond_words)) test_words <- sub("^; ", "", test_words)
    lab_words <- if (!is.null(labs) && nrow(labs) && scan$differ) {
        up <- sum(labs$change > 0); down <- sum(labs$change < 0)
        sprintf("%s in %d of %d laboratories%s. ", if (identical(dir, "fell")) "Fell" else "Rose",
                if (identical(dir, "fell")) down else up, nrow(labs),
                if ((if (identical(dir, "fell")) up else down) > 0) sprintf(", %s in %d", if (identical(dir, "fell")) "rose" else "fell", if (identical(dir, "fell")) up else down) else "")
    } else if (is.null(laboratory)) "No laboratory given: isolates are the units. " else ""
    q6 <- one("The test or one laboratory?", trimws(paste0(lab_words, if (scan$differ) paste0(beyond_words, test_words) else
        paste0("No difference to explain", if (!is.null(ctl) && isTRUE(ctl$differ)) sprintf(", but the control strain changed (%s).", report_p(ctl$p_value)) else "."))),
        flag = !is.null(ctl) && isTRUE(ctl$differ))
    q6$laboratories <- trimws(lab_words)

    # 7
    q7 <- if (length(levels_all) <= 2L) one("Did it last?", sprintf("Only two %s in the data; later ones would show whether the change lasted.", word_group))
    else if (!scan$differ) one("Did it last?", "No change to follow.")
    else if (match(groups[2L], levels_all) == length(levels_all)) one("Did it last?", sprintf("Not yet known: no period after %s in the data.", groups[2L]))
    else {
        pos <- match(groups, levels_all)
        after <- years[seq(pos[2L], nrow(years)), , drop = FALSE]
        before <- years[seq_len(pos[1L]), , drop = FALSE]
        status <- if (!is.null(series_row)) series_row$status else NA
        lead <- switch(as.character(status), kept = "Yes", partly = "In part", returned = "No, it went back", open = "Not settled", "Compare")
        span <- function(y) if (nrow(y) == 1L) y$period else paste(y$period[1L], "to", y$period[nrow(y)])
        one("Did it last?", sprintf("%s: %s in %s, %s in %s.", lead, report_range(after$above), span(after), report_range(before$above), span(before)),
            flag = identical(status, "kept") || identical(status, "partly"),
            detail = if (is.null(series_row)) "The two periods are not consecutive, so the series scan does not judge this change; the percentages are descriptive.")
    }
    list(q1, q2, q3, q4, q5, q6, q7)
}

report_fingerprint <- function(d, group, laboratory) {
    txt <- paste(as.character(d[[group]]), if (!is.null(laboratory)) as.character(d[[laboratory]]) else "",
                 format(d$bounds$left, digits = 15), format(d$bounds$right, digits = 15), sep = "\t")
    f <- tempfile(); on.exit(unlink(f))
    writeLines(enc2utf8(sort(txt, method = "radix")), f, useBytes = TRUE)
    unname(tools::md5sum(f))
}

report_or <- function(v) if (length(v) <= 1L) v else paste(paste(v[-length(v)], collapse = ", "), "or", v[length(v)])

report_left_out_sentence <- function(l) sprintf("%s of %s MIC results are not in the comparison: %s.", report_count(l$n), report_count(l$of),
    paste(sprintf("%s (%s)", names(l$reasons), report_count(as.integer(l$reasons))), collapse = "; "))

print.mic_report <- function(x, ...) {
    cat(x$title, "\n", x$groups[2L], " (", x$n[2L], " isolates) versus ", x$groups[1L], " (", x$n[1L], " isolates)",
        if (!is.na(x$laboratory_count)) sprintf(", %d laboratories", x$laboratory_count) else "", "\n\n", sep = "")
    writeLines(strwrap(x$conclusion, width = getOption("width", 80L)))
    if (x$left_out$n) writeLines(strwrap(report_left_out_sentence(x$left_out), width = getOption("width", 80L)))
    cat("\n")
    for (i in seq_along(x$answers)) {
        a <- x$answers[[i]]
        cat(i, ". ", a$question, "\n", sep = "")
        writeLines(strwrap(a$answer, width = getOption("width", 80L) - 3L, indent = 3L, exdent = 3L))
    }
    cat("\nwrite_mic_report() writes the full report as one HTML file.\n")
    invisible(x)
}
