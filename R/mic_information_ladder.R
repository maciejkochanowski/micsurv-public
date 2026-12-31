# What each way of recording an MIC is worth for one comparison. The fitted survival
# model supplies the result in the units of the assay: the ratio of MICs and its
# interval. mic_category_check() supplies, for the same two groups, the share of
# information each record keeps of an exact MIC (Whitehead's 1 - sum(p^3) for
# grouped data under proportional odds, which is the log-logistic survival model)
# and the terms of two comparisons. The first is mic_cutoff_scan(): the largest
# difference over all concentrations of the plate for the readings, over the
# breakpoints for the categories. The second is the rank comparison, the score test
# of the survival model. Every rung is the same comparison on a coarser record,
# stated in two ways a study can use: the chance that this many isolates show the
# difference that was found, and the number of isolates needed to show it. With one
# breakpoint the number is the sample-size formula for two proportions, by either.

# The difference that the scan compares: the concentration at which the readings of the
# two groups differ most, and the share of isolates above it in each group, on the plates
# that test it, as in mic_cutoff_scan(). k = 1 compares the MICs, k + 1 the categories of
# scheme k, for which only the breakpoints count.
scan_difference <- function(s, k = 1L) {
    use <- s$use[[k]]
    use <- use[is.finite(s$statistic[use])]
    if (!length(use)) return(NULL)
    at <- scan_at(use, abs(s$statistic[use]), abs(s$cells$stat$z[use]), abs(s$statistic[use]) >= s$critical[k] - 1e-9)
    scan_above(s, at)
}

# The share of isolates above one concentration of the scan in each group
scan_above <- function(s, at) {
    count <- rowSums(vapply(s$cells$tabs, function(h) {
        if (is.null(h) || !at %in% h$idx) return(numeric(4))
        above <- seq_along(h$total) > match(at, h$idx)
        c(sum(h$total[above]) - sum(h$cmp[above]), sum(h$total) - h$m, sum(h$cmp[above]), h$m)
    }, numeric(4)))
    data.frame(concentration = s$cells$cuts[at], above_reference = count[1L] / count[2L],
               above_comparison = count[3L] / count[4L], isolates = count[2L] + count[4L])
}

# 1 when the comparison of the scan at z shows more isolates above it in the second group,
# -1 when fewer: the direction within the strata, where the groups are compared.
scan_side <- function(s, z) sign(s$statistic[match(z$concentration, s$cells$cuts)])

# The percentages of all isolates together can run against the comparison within the
# strata; then the text says so.
scan_contrary <- function(s, z, comparison, by) {
    side <- scan_side(s, z)
    if (!length(by) || !is.finite(side) || side * (z$above_comparison - z$above_reference) >= 0) return("")
    sprintf(" (all isolates together; compared within each %s the percentage is %s in %s)", mdc_each(by),
            if (side > 0) "higher" else "lower", comparison)
}

# A scheme of categories in words: its breakpoints, with the name when the user gave one
scheme_words <- function(scheme, breakpoints, name = "the categories") {
    b <- strsplit(breakpoints, " ", fixed = TRUE)[[1L]]
    cuts <- paste0(if (length(b) > 1L) "breakpoints " else "breakpoint ", mdc_list(b), " mg/L")
    if (startsWith(scheme, paste(b, collapse = "/"))) paste(name, "with the", cuts)
    else sprintf("%s %s (%s)", name, scheme, cuts)
}

# 1 when the MICs of the comparison group are higher where the groups differ most, -1 when lower
scan_direction <- function(s) {
    d <- scan_difference(s)
    towards <- if (is.null(d)) 0 else sign(s$statistic[match(d$concentration, s$cells$cuts)])
    if (towards == 0) NULL else towards
}

mic_information_ladder <- function(model, profiles, category, contrast = c(1L, 2L), group = NULL,
                                   uncertainty = "auto", conf.level = .95, power = .8,
                                   min_group = 5, criterion = c("scan", "rank")) {
    criterion <- match.arg(criterion)
    check_mic_model(model)
    check_conf_level(conf.level)
    uncertainty <- report_uncertainty(model, uncertainty)
    if (!inherits(category, "mic_category_check") || is.null(category$planning) || !nrow(category$planning) ||
        is.null(category$scan))
        stop("Supply category as the result of mic_category_check() for the same two groups.", call. = FALSE)
    if (!is_numeric_vector(power) || length(power) != 1L || !is.finite(power) || power <= .5 || power >= 1)
        stop("power must be one number above 0.5 and below 1.", call. = FALSE)
    if (!is_numeric_vector(min_group) || length(min_group) != 1L || !is.finite(min_group) || min_group < 1)
        stop("min_group must be one number of at least 1.", call. = FALSE)
    cc <- cluster_contrast(model, profiles, contrast = contrast, group = group,
                           uncertainty = uncertainty, conf.level = conf.level)
    fitted <- cc$table
    row <- fitted[fitted$method == uncertainty, , drop = FALSE]
    if (nrow(row) != 1L) row <- fitted[1L, , drop = FALSE]
    if (!identical(row$status, "ok") || !is.finite(row$conf.low) || !is.finite(row$conf.high) || row$conf.low <= 0)
        stop("The ratio of the two profiles has no interval; the ladder needs one.", call. = FALSE)
    df <- if ("df" %in% names(row) && is.finite(row$df)) row$df else Inf
    plan <- category$planning
    vs_exact <- plan$readings_vs_exact[1L]
    if (!is.finite(vs_exact) || vs_exact <= 0 || vs_exact > 1)
        stop("The category check holds no share of the readings against an exact MIC.", call. = FALSE)
    # the readings of the scheme that every plate tests, or of the one most plates test
    full <- which.max(plan$n)
    n <- plan$n[full]
    z_level <- stats::qnorm(1 - (1 - conf.level) / 2)
    z_power <- stats::qnorm(power)
    # One rank comparison: isolates, in the proportions of this study, for the stated
    # power, and the power of this study. scale multiplies both variances. The
    # limits of the index give the limits of the number: none when the interval of
    # the index holds a half. No number puts fewer than min_group isolates in the
    # smaller group, where the normal approximation behind it stops.
    # towards is the direction of the difference in the MICs: an index of the categories
    # that points the other way does not show it.
    rank_rung <- function(d, v0, v1, scale, limits, smaller, towards = sign(d)) {
        if (!is.finite(scale) || scale <= 0) scale <- 1
        floor_n <- min_group / smaller
        size <- function(e) if (is.finite(e) && e != 0)
            max(n * scale * ((z_level * sqrt(v0) + z_power * sqrt(v1)) / abs(e))^2, floor_n) else Inf
        if (!is.finite(d) || d == 0 || !is.finite(v1))
            return(c(needed = Inf, low = NA_real_, high = NA_real_, chance = 1 - conf.level))
        if (!is.finite(towards) || towards == 0) towards <- sign(d)
        size_towards <- function(e) if (e <= 0) Inf else size(e)
        l <- limits * towards                       # so that larger is a larger difference
        span <- if (all(is.finite(l))) c(size_towards(max(l)), size_towards(min(l))) else c(NA_real_, NA_real_)
        c(needed = size_towards(d * towards), low = span[1L], high = span[2L],
          chance = stats::pnorm((d * towards / sqrt(scale) - z_level * sqrt(v0)) / sqrt(v1)))
    }
    # The scan, on every concentration or on the breakpoints of a scheme. The categories
    # are asked for the difference that the MICs show, so a breakpoint where the groups
    # differ the other way does not show it.
    scan_rung <- function(k, n_level, smaller) {
        s <- category$scan
        towards <- if (k > 1L) scan_direction(s)
        r <- scan_plan(s$cells, s$moments, s$statistic, s$use[[k]], s$inflation, s$critical[k], conf.level, power,
                       min_group / (smaller * n_level), s$clusters, towards)
        c(needed = max(r[["times"]] * n_level, min_group / smaller),
          low = max(r[["low"]] * n_level, min_group / smaller), high = max(r[["high"]] * n_level, min_group / smaller),
          chance = r[["chance"]])
    }
    whole <- function(v) if (is.finite(v)) ceiling(v) else v
    rung <- function(level, scheme, of_exact, of_reading, r, worth = NA_real_, low = NA_real_,
                     high = NA_real_, times = NA_real_, n_level = n)
        data.frame(level = level, scheme = scheme, n = n_level, kept_of_exact = of_exact,
                   kept_of_reading = of_reading, isolates_equivalent = worth, isolates_low = low,
                   isolates_high = high, multiplier = times,
                   # chance that a study of this size shows the difference that was found
                   power = r[["chance"]],
                   # isolates, in the same proportions, that show it with the stated power
                   isolates_needed = whole(r[["needed"]]), needed_low = whole(r[["low"]]),
                   needed_high = whole(r[["high"]]), stringsAsFactors = FALSE)
    smaller <- function(i) min(plan$n_reference[i], plan$n_comparison[i]) / plan$n[i]
    readings <- function(scale) if (criterion == "scan") {
        # how far a finer plate would help the scan is not fixed by these readings
        if (scale < 1) c(needed = NA_real_, low = NA_real_, high = NA_real_, chance = NA_real_)
        else scan_rung(1L, n, smaller(full))
    } else rank_rung(plan$effect_readings[full], plan$null_readings[full],
        plan$observed_readings[full], scale * plan$design_effect_readings[full],
        c(plan$effect_readings_low[full], plan$effect_readings_high[full]), smaller(full))
    rows <- list(rung("exact MIC", NA_character_, 1, 1 / vs_exact, readings(vs_exact)),
                 rung("plate reading", NA_character_, vs_exact, 1, readings(1)))
    for (i in seq_len(nrow(plan))) {
        kept <- plan$information_kept[i]
        # a scheme that some plates do not test is compared on the isolates of the plates that do
        share <- kept * plan$n[i] / n
        r <- if (criterion == "scan") scan_rung(i + 1L, plan$n[i], smaller(i)) else
            rank_rung(plan$effect_categories[i], plan$null_categories[i], plan$observed_categories[i],
                       plan$design_effect[i], c(plan$effect_categories_low[i], plan$effect_categories_high[i]),
                       smaller(i), sign(plan$effect_readings[i]))
        rows[[length(rows) + 1L]] <- rung("categories", plan$scheme[i], share * vs_exact, share, r,
            plan$isolates_equivalent[i], plan$isolates_low[i], plan$isolates_high[i],
            if (is.finite(share) && share > 0) 1 / share else Inf, plan$n[i])
    }
    table <- do.call(rbind, rows)
    rownames(table) <- NULL
    num <- function(v) sub("\\.$", "", formatC(v, digits = 3, format = "g", flag = "#"))
    cat_rows <- table[table$level == "categories", , drop = FALSE]
    count <- function(i) {
        z <- ladder_number(table$isolates_needed[i], table$needed_low[i], table$needed_high[i])
        if (is.finite(table$isolates_needed[i])) paste(z, "isolates") else "no number of isolates"
    }
    # the sentence states the difference that the numbers belong to
    differ <- if (criterion == "scan") scan_difference(category$scan)
    note <- plate_ratio_note(cc$plate_bounds)
    contrary <- if (is.null(differ)) "" else scan_contrary(category$scan, differ, category$groups[2L], category$strata_columns)
    found <- if (is.null(differ)) paste0("a ratio of MICs of ", num(row$ratio), if (is.null(note)) " calculated by the model" else
        " (calculated by the model; the MICs alone do not fix it)") else
        sprintf("%.1f%% against %.1f%% of isolates above %s mg/L%s", 100 * differ$above_comparison,
                100 * differ$above_reference, format(differ$concentration), contrary)
    scheme <- match(cat_rows$scheme[1L], category$table$scheme)
    sentence <- sprintf(paste("The difference found here, %s, can be shown with %s from the MICs",
        "and with %s from %s (%s%% power, two-sided %s%% level; %s%% limits in parentheses)."),
        found, count(2L), count(3L), paste0(scheme_words(cat_rows$scheme[1L], category$table$breakpoints[scheme]),
            if (!is.finite(table$isolates_needed[3L])) ladder_no_number(table$needed_low[3L])),
        format(100 * power), format(100 * (1 - conf.level)), format(100 * conf.level))
    if (all(is.na(table$needed_low[2:3]))) sentence <- sub("; [^;]*% limits in parentheses", "", sentence)
    structure(list(table = table, sentence = sentence, difference = differ, ratio = row$ratio, conf.low = row$conf.low,
                   conf.high = row$conf.high, method = row$method, df = df, n = n, power = power,
                   conf.level = conf.level, criterion = criterion, groups = category$groups,
                   ratio_note = note, difference_note = contrary, one_unit = if (row$n_clusters %in% 1L) cc$unit,
                   left_out = mdc_left_out(category$tested, category$scan$cells$cuts, category$strata_columns), breakpoints = category$table$breakpoints[match(cat_rows$scheme, category$table$scheme)],
                   note = paste("Isolates needed and the chance to show the difference come from",
                       if (criterion == "scan") paste("the largest difference in the percentage of isolates above a",
                           "concentration, over the whole plate for the MICs and over the breakpoints for the",
                           "categories, as in mic_cutoff_scan().")
                       else "the rank comparison of the two groups as observed, on MICs and on categories.",
                       "With one breakpoint this is the comparison of two percentages. The information kept is",
                       "that of mic_category_check().")),
              class = "mic_information_ladder")
}

# The limits when no number of isolates is enough at the percentages found: from the lower limit on it could be
ladder_no_number <- function(low) if (is.finite(low)) sprintf(" (%s to no number)", format(low, big.mark = ",", scientific = FALSE, trim = TRUE)) else ""

# A number of isolates with its limits beside it
ladder_number <- function(needed, low, high) {
    big <- function(v) format(v, big.mark = ",", scientific = FALSE, trim = TRUE)
    if (!is.finite(needed)) return(paste0("none suffices", ladder_no_number(low)))
    paste0(big(needed), if (is.finite(low) && is.finite(high)) sprintf(" (%s to %s)", big(low), big(high)) else
        if (is.finite(low)) sprintf(" (at least %s)", big(low)))
}

print.mic_information_ladder <- function(x, ...) {
    num <- function(v) format(signif(v, 4), scientific = FALSE, trim = TRUE, big.mark = ",")
    t <- x$table
    number <- vapply(seq_len(nrow(t)), function(i) if (is.na(t$isolates_needed[i])) "" else
        ladder_number(t$isolates_needed[i], t$needed_low[i], t$needed_high[i]), character(1))
    schemes <- vapply(seq_len(nrow(t) - 2L), function(i) scheme_words(t$scheme[i + 2L], x$breakpoints[i]), character(1))
    records <- c("MIC on these plates", ifelse(startsWith(schemes, "the categories with the "),
        substring(schemes, nchar("the categories with the ") + 1L), paste("categories", t$scheme[-(1:2)])))
    if (!is.null(x$difference))
        mdc_say(sprintf("%s versus %s: %.1f%% against %.1f%% of isolates above %s mg/L%s.", x$groups[2L], x$groups[1L],
                        100 * x$difference$above_comparison, 100 * x$difference$above_reference,
                        format(x$difference$concentration), x$difference_note))
    enough <- is.finite(t$isolates_needed[2:3])
    records_used <- c("the MICs", schemes[1L])
    # one sentence with both numbers, or one for each record when a number is missing
    said <- if (all(enough)) sprintf("a study needs %s isolates in both groups together when it uses %s and %s when it uses %s",
                                     number[2L], records_used[1L], number[3L], records_used[2L]) else
        paste(sprintf(ifelse(enough, "a study needs %s isolates in both groups together when it uses %s",
                             "at the percentages found here no number of isolates is enough%s when a study uses %s"),
                      ifelse(enough, number[2:3], vapply(t$needed_low[2:3], ladder_no_number, character(1))), records_used), collapse = "; ")
    limits <- any(is.finite(t$needed_low[2:3]))
    mdc_say(sprintf("To show %s with %s%% power, %s%s. This study has %s isolates.",
                    if (is.null(x$difference)) sprintf("the difference between %s and %s", x$groups[2L], x$groups[1L]) else "this difference",
                    format(100 * x$power), said, if (limits) sprintf(" (%s%% limits in parentheses)", format(100 * x$conf.level)) else "",
                    format(x$n, big.mark = ",")))
    if (!is.null(x$left_out)) mdc_say(x$left_out)
    mdc_say(sprintf("Ratio of the MICs calculated by the model, %s to %s: %s (%s%% limits %s to %s). %s", x$groups[2L], x$groups[1L],
                    num(x$ratio), format(100 * x$conf.level), num(x$conf.low), num(x$conf.high), if (is.null(x$ratio_note)) "" else x$ratio_note))
    if (!is.null(x$one_unit)) mdc_say(one_unit_words(x$one_unit))
    show <- data.frame(record = c("exact MIC", records), kept = sprintf("%.0f%%", 100 * t$kept_of_exact),
        chance = ifelse(is.na(t$power), "", sprintf("%.0f%%", 100 * t$power)), isolates_needed = number)
    # without a number for an exact MIC its row would stand empty
    if (is.na(t$isolates_needed[1L])) show <- show[-1L, , drop = FALSE]
    print(show, row.names = FALSE, right = FALSE)
    mdc_say("kept: how much of the information of an exact MIC is left; chance: the chance that a study of this size ",
        "shows the difference; isolates_needed: both groups together", if (any(is.finite(t$needed_low)))
            sprintf(", with %s%% limits", format(100 * x$conf.level)), ".")
    mdc_say(x$note)
    mdc_say("For the report: ", x$sentence)
    invisible(x)
}
