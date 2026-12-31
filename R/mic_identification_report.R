# One call for the three answers a comparison of MIC readings needs.
#
# Writing up an analysis, the same three outputs are read together every time:
# the contrast with a cluster-robust interval, the fit diagnostics that decide
# whether that interval may be quoted, and the split of the difference into the
# part a susceptibility category comparison carries and the part inside the
# categories. Assembling them by hand is where a report goes wrong, because the
# branch of the reporting rule is a reading of three objects at once and
# nothing checks that the reading was made.
#
# This function composes outputs the package already produces. It computes no
# new statistic: every quantity it returns can be traced to the function that
# produced it, and the evidence table names that function for each one. What it
# adds is the decision, taken from stated tests rather than from the analyst's
# judgement:
#
#   1. report the ratio and the quantiles. The model describes the readings.
#   2. report the ratio, not the quantiles. The model misplaces readings, but
#      the misfit sits in a component the ratio does not depend on: fitting
#      that component moves the ratio by less than the interval it already has.
#   3. withhold the ratio. The contrast is not identified, or the second
#      component itself is not identified, or fitting it moves the ratio out of
#      its own interval. What the readings alone support is reported instead.
#
# The parts may have been fitted at different times and under different
# versions, which is why they are passed in as objects rather than refitted
# here. Only the contrast is recomputed, and only when a model is given instead
# of a contrast.

# The two-component ratio for the same contrast, on the mixture's own design.
# The mixture shares the AFT design matrix, so the contrast vector of the
# one-component fit applies to its coefficients unchanged.
identification_mixture_ratio <- function(mixture, dx) {
    beta <- mixture$coefficients
    if (is.null(dx) || length(beta) != length(dx)) return(NA_real_)
    unname(exp(drop(as.numeric(dx) %*% beta)))
}

# What the mixture says about the second component. A refusal because no
# eligible reading lies above its top well is not a failure: it says the one
# component holds the readings it was given, which is evidence for branch 1.
# A thinly supported component is not a failure either. The package returns the
# fit and lets the count travel with it, and the count is a statement about the
# tail, not about the contrast: a handful of readings above the top well say
# that quantiles from this model are not to be quoted, and say nothing about a
# ratio the component leaves where it was.
identification_component <- function(mixture) {
    if (is.null(mixture)) return(list(state = "not_assessed",
        note = "Whether part of the isolates form a second group with higher MICs was not checked (mic_tail_mixture()), so no fitted MIC90 is given."))
    if (inherits(mixture, "condition")) {
        if (inherits(mixture, "micsurv_tail_unidentified"))
            return(list(state = "absent", note = paste(
                "A second component is not identified on these readings:",
                conditionMessage(mixture))))
        return(list(state = "failed", note = paste("The second component could not be fitted:",
            conditionMessage(mixture))))
    }
    if (!inherits(mixture, "micsurv_tail_mixture"))
        stop("mixture must be a mic_tail_mixture() fit or the condition it raised.", call. = FALSE)
    if (identical(mixture$status, "ok"))
        return(list(state = "identified", note = sprintf(
            "A second component of share %.4f rests on %s reading(s) of its own.",
            mixture$share, format(mixture$n_in_support))))
    if (identical(mixture$status, "thin_support"))
        return(list(state = "thin", note = paste(mixture$status, mixture$reason, sep = ": ")))
    list(state = "unusable", note = paste(mixture$status, mixture$reason, sep = ": "))
}

# What the dilution readings fix without a model. The identification set for a
# ratio of two groups' quantiles is open when the reference quantile reaches a
# panel floor or the comparison quantile its top well: the fitted ratio then
# rests on extrapolation beyond the measurements, and the honest statement is
# the limit, not the point. The report is about the ratio of medians, so the
# row of the 0.5 quantile decides, wherever it stands in the table.
identification_ratio_row <- function(data_only) {
    if (is.null(data_only) || !all(c("target", "prob") %in% names(data_only))) return(integer())
    which(data_only$target == "ratio" & abs(data_only$prob - .5) < 1e-8)
}
identification_open_bound <- function(data_only) {
    at <- identification_ratio_row(data_only)
    if (!length(at)) return(NULL)
    r <- data_only[at[1L], ]
    list(open = !is.finite(r$upper) || r$lower <= 0, lower = r$lower, upper = r$upper,
         prob = r$prob)
}

# The reading intervals of a fitted model, back in mg/L.
identification_model_bounds <- function(model) {
    y <- model$model[[1L]]
    if (!inherits(y, "Surv") || !identical(attr(y, "type"), "interval")) return(NULL)
    y <- unclass(y)
    status <- y[, "status"]
    left <- ifelse(status == 2, 0, y[, "time1"])
    right <- ifelse(status == 0, Inf, ifelse(status == 3, y[, "time2"], y[, "time1"]))
    structure(data.frame(left = left, right = right), scale = "raw", unit = "mg/L")
}

# Does a predictor name groups? A factor, text or logical does; so does a number that takes
# two values or that the formula turns into a factor, as in factor(laboratory).
predictor_has_levels <- function(name, model) {
    v <- model$raw_predictors[[name]]
    named <- function(u) is.factor(u) || is.character(u) || is.logical(u)
    if (named(v) || length(unique(v[!is.na(v)])) <= 2L) return(TRUE)
    frame <- model$model[-1L]
    uses <- vapply(names(frame), function(u) name %in% tryCatch(all.vars(str2lang(u)), error = function(e) u), logical(1))
    any(uses) && all(vapply(frame[uses], named, logical(1)))
}

# What the readings of a fitted model fix without it, for the two groups of the
# contrast, when no bounds were handed over. Taken together, the readings of the
# two groups give the range of the ratio of their medians. When the model holds
# categorical predictors equal (laboratories with plates of their own, say), the
# fitted ratio is a ratio within their levels, so the medians are also read
# within each level that holds both groups: `within` gives the levels in which
# both medians lie on the plate and the share of the isolates they hold.
identification_auto_bounds <- function(model, profiles, contrast) {
    raw <- model$raw_predictors
    b <- identification_model_bounds(model)
    if (is.null(raw) || is.null(b) || nrow(raw) != nrow(b)) return(NULL)
    pair <- profiles[contrast, , drop = FALSE]
    vars <- intersect(names(pair), names(raw))
    differs <- vapply(pair[vars], function(v) length(unique(as.character(v))) > 1L, logical(1))
    moving <- vars[differs]
    if (!length(moving)) return(NULL)
    key <- function(d) do.call(paste, c(lapply(d[moving], as.character), sep = "\r"))
    arm <- match(key(raw), key(pair))
    w <- if (is.null(model$frequency)) rep(1, nrow(b)) else model$frequency
    use <- !is.na(arm) & w > 0
    # A number with more than two values that enters as a number is a trend: the ratio comes from
    # all isolates, and those at the two values alone, often a handful, do not decide about it.
    trend <- moving[!vapply(moving, predictor_has_levels, logical(1), model = model)]
    if (length(trend)) return(list(table = NULL, within = NULL, adjusted = TRUE, trend = trend))
    if (!all(c(1L, 2L) %in% arm[use])) return(NULL)
    one <- same_concentration(b$left, b$right)                   # 0.12 and 0.125 are one dilution
    b$left <- one$left
    b$right <- one$right
    med <- function(rows) mdc_quantiles(mdc_intervals(b, rows), w[rows], .5, sum(w[rows]))
    two <- function(rows) list(reference = med(rows[arm[rows] == 1L]), comparison = med(rows[arm[rows] == 2L]))
    all2 <- two(which(use))
    table <- data.frame(target = c("reference", "comparison", "ratio"), prob = .5,
        lower = c(all2$reference$lower, all2$comparison$lower, all2$comparison$lower / all2$reference$upper),
        upper = c(all2$reference$upper, all2$comparison$upper, all2$comparison$upper / all2$reference$lower),
        n = c(all2$reference$n, all2$comparison$n, all2$reference$n + all2$comparison$n),
        stringsAsFactors = FALSE)
    held <- setdiff(names(raw), moving)
    held <- held[vapply(held, predictor_has_levels, logical(1), model = model)]
    within <- NULL
    if (length(held)) {
        level <- do.call(paste, c(lapply(raw[held], as.character), sep = "\r"))
        parts <- split(which(use), level[use])
        parts <- parts[vapply(parts, function(rows) all(c(1L, 2L) %in% arm[rows]), logical(1))]
        if (length(parts)) {
            on <- vapply(parts, function(rows) {
                z <- two(rows)
                z$reference$lower > 0 && is.finite(z$reference$upper) &&
                    z$comparison$lower > 0 && is.finite(z$comparison$upper)
            }, logical(1))
            size <- vapply(parts, function(rows) sum(w[rows]), numeric(1))
            within <- list(held = held, levels = length(parts), levels_on_plate = sum(on),
                           share = sum(size[on]) / sum(size))
        }
    }
    list(table = table, within = within, adjusted = length(setdiff(names(raw), moving)) > 0L)
}

# MIC50 or MIC90 for a probability, as laboratories write it
identification_percentile <- function(prob) paste0("MIC", format(100 * prob))

# "each laboratory", or "each combination of host and state" when several columns are held equal
each_held <- function(held) if (length(held) == 1L) paste("each", held) else
    paste("each combination of", paste(held, collapse = " and "))

# One sentence for the prints that show a fitted ratio, when the readings do not fix it.
plate_ratio_note <- function(found, min_share = .5) {
    if (is.null(found) || is.null(found$table)) return(NULL)
    r <- found$table[identification_ratio_row(found$table)[1L], ]
    tail <- "so this figure rests on the shape assumed for the model. mic_identification_report() says what can be reported."
    if (!is.finite(r$upper) || r$lower <= 0)
        return(paste("The plates do not reach the MIC50 of both groups,", tail))
    if (!is.null(found$within) && found$within$share < min_share)
        return(sprintf("With %s taken separately, both MIC50 lie on the plate in %d of %d (%s%% of the isolates), %s",
            each_held(found$within$held), found$within$levels_on_plate, found$within$levels,
            format(round(100 * found$within$share, 1), nsmall = 1), tail))
    NULL
}

# Cells where the fitted model misplaces readings. A cell counts when its
# standardized residual exceeds the cut, or when readings are observed where
# the model expects fewer than expected_floor of them. The second catches the
# top of the plate, where the expected count is a fraction and the residual is
# large but the cell is the one a quantile would be read from.
identification_misfit <- function(fit, residual_cut, expected_floor, groups) {
    if (is.null(fit)) return(NULL)
    if (!inherits(fit, "mic_fit_table")) stop("fit must be a mic_fit_table() result.", call. = FALSE)
    d <- fit$table
    if (!is.null(groups)) {
        if (!all(groups %in% d$group))
            stop("fit_groups must name groups of the fit table: ",
                 paste(unique(d$group), collapse = ", "), ".", call. = FALSE)
        d <- d[d$group %in% groups, , drop = FALSE]
    }
    flagged <- (is.finite(d$std_residual) & abs(d$std_residual) > residual_cut) |
        (d$observed > 0 & d$expected < expected_floor)
    d <- d[which(flagged), , drop = FALSE]
    if (!nrow(d)) return(d)
    d[order(-abs(ifelse(is.finite(d$std_residual), d$std_residual, Inf)), -d$observed), , drop = FALSE]
}

# What the categories keep of the difference, as a sentence. A share is a share only
# between 0 and 1; outside it the categories order the groups the other way, or more,
# and that is said only when the categories show a difference at all (differ).
identification_shown <- function(scheme, share, differ) {
    if (!is.finite(share)) return(NULL)
    if (share < 0 || share > 1) {
        if (is.null(differ) || is.na(differ)) return(sprintf(
            "The categories of %s do not agree with the MICs, and whether they show a difference was not tested.", scheme))
        if (!differ) return(sprintf("In the categories of %s no difference is shown.", scheme))
    }
    if (share < 0) return(sprintf("In the categories of %s the difference runs the other way.", scheme))
    if (share > 1) return(sprintf("The categories of %s show a larger difference than the MICs do.", scheme))
    sprintf("The categories of %s show %s%% of the difference between the two groups.", scheme,
            format(round(100 * share, 1), trim = TRUE))
}

mic_identification_report <- function(model, profiles = NULL, contrast = c(1L, 2L), group = NULL,
                                      uncertainty = "auto", conf.level = .95,
                                      mixture = NULL, mixture_ratio = NULL, fit = NULL,
                                      category = NULL, bounds = NULL, fit_groups = NULL,
                                      residual_cut = 3, expected_floor = 1, min_share = .5) {
    if (!is_numeric_vector(residual_cut) || length(residual_cut) != 1L || !is.finite(residual_cut) ||
        residual_cut <= 0 || !is_numeric_vector(expected_floor) || length(expected_floor) != 1L ||
        !is.finite(expected_floor) || expected_floor < 0)
        stop("residual_cut must be positive and expected_floor nonnegative.", call. = FALSE)
    if (!is.character(uncertainty) || length(uncertainty) != 1L || is.na(uncertainty))
        stop("Name one uncertainty method for the reported interval.", call. = FALSE)
    uncertainty <- report_uncertainty(model, uncertainty)
    if (!is.null(fit_groups) && (!is.atomic(fit_groups) || !length(fit_groups) || anyNA(fit_groups)))
        stop("fit_groups must name one or more groups of the fit table.", call. = FALSE)
    if (!is_numeric_vector(min_share) || length(min_share) != 1L || !is.finite(min_share) ||
        min_share <= 0 || min_share > 1)
        stop("min_share must be a share above 0 and at most 1.", call. = FALSE)

    # What the readings fix without a model. Read before the decision, because
    # an open identification set withholds the ratio on its own.
    data_only <- NULL
    if (!is.null(bounds)) {
        if (inherits(bounds, "mic_quantile_bound_ci")) data_only <- bounds$table
        else if (is.data.frame(bounds)) data_only <- bounds
        else stop("bounds must come from mic_quantile_bounds() or mic_quantile_bound_ci().",
                  call. = FALSE)
    }

    # The contrast is either computed here or handed over already computed.
    dx <- NULL
    if (inherits(model, "micsurv")) {
        if (is.null(profiles)) stop("Supply profiles with a fitted model.", call. = FALSE)
        cc <- cluster_contrast(model, profiles, contrast, group, uncertainty = uncertainty,
                               conf.level = conf.level)
        design <- prediction_design(model, profiles[contrast, , drop = FALSE])
        dx <- design$x[2L, , drop = FALSE] - design$x[1L, , drop = FALSE]
        found <- cc$plate_bounds
    } else if (is.list(model) && is.data.frame(model$table) &&
               all(c("ratio", "conf.low", "conf.high", "method", "status") %in% names(model$table))) {
        cc <- model
        found <- cc$plate_bounds
    } else {
        stop("Supply a fit_micsurv() model or a cluster_contrast() result.", call. = FALSE)
    }
    # Without the range of the ratio of medians among the bounds, it is read from the
    # readings the model was fitted to; bounds of the whole sample cannot replace it.
    given <- data_only
    if (!length(identification_ratio_row(data_only)) && !is.null(found$table)) data_only <- found$table
    else if (length(identification_ratio_row(data_only)) && !is.null(found$table) && !found$adjusted) {
        # a ratio row of the same two groups, named the other way round, would turn the limit over
        range_of <- function(t) unlist(t[identification_ratio_row(t)[1L], c("lower", "upper")], use.names = FALSE)
        ours <- range_of(found$table)
        theirs <- range_of(data_only)
        same <- function(u, v) isTRUE(all.equal(u, v, tolerance = .1))
        if (same(theirs, rev(1 / ours)) && !same(theirs, ours))
            stop("bounds name the two groups the other way round: give the reference and the comparison group of the contrast.",
                 call. = FALSE)
    }
    rows <- which(cc$table$method == uncertainty)
    if (!length(rows))
        stop("The contrast holds no row for uncertainty method ", uncertainty, ".", call. = FALSE)
    row <- cc$table[rows[1L], , drop = FALSE]

    component <- identification_component(mixture)
    two <- if (!is.null(mixture_ratio)) {
        if (!is_numeric_vector(mixture_ratio) || length(mixture_ratio) != 1L)
            stop("mixture_ratio must be one number.", call. = FALSE)
        as.numeric(mixture_ratio)
    } else if (component$state %in% c("identified", "thin")) {
        identification_mixture_ratio(mixture, dx)
    } else NA_real_

    # An identified component has to be compared with the one-component fit,
    # because that comparison is what the reporting rule turns on. Refusing
    # here is better than passing the comparison over in silence: the mixture
    # may have been fitted on another parameterization, and then its ratio for
    # this contrast has to be named.
    if (identical(component$state, "identified") && !is.finite(two))
        stop(paste("The second component is identified but its ratio for this contrast could not",
                   "be computed. Supply mixture_ratio, or a mixture fitted on this design."),
             call. = FALSE)

    # Does the ratio depend on the component? It does not when fitting the
    # component leaves the ratio inside the interval the one-component fit
    # already reports, which is the comparison the reporting rule asks for.
    ratio_stable <- NA
    if (is.finite(two) && is.finite(row$conf.low) && is.finite(row$conf.high))
        ratio_stable <- two >= row$conf.low && two <= row$conf.high
    misfit <- identification_misfit(fit, residual_cut, expected_floor, fit_groups)
    open <- identification_open_bound(data_only)
    # Open from the readings of the two groups taken together, or because the levels held
    # equal in which both medians lie on the plate hold too few of the isolates.
    range_open <- isTRUE(open$open)
    within <- found$within
    within_open <- !is.null(open) && !is.null(within) && within$share < min_share
    if (within_open) open$open <- TRUE
    identified <- identical(row$status, "ok") && is.finite(row$conf.low) && is.finite(row$conf.high)

    # The tail is described when nothing says otherwise: no cell of the fit
    # table departs from the model, and no second component was needed.
    tail_signals <- c(if (!is.null(misfit)) nrow(misfit) > 0L,
                      if (!component$state %in% c("absent", "not_assessed")) TRUE)
    tail_described <- if (!length(tail_signals)) NA else !any(tail_signals)

    branch <- if (!identified || isTRUE(open$open) || identical(ratio_stable, FALSE)) 3L
        else if (identical(tail_described, FALSE)) 2L
        else if (identical(tail_described, TRUE)) 1L
        else 2L
    # which limits the readings set to the ratio when they do not fix it from both sides
    above <- range_open && is.finite(open$lower) && open$lower > 0
    below <- range_open && is.finite(open$upper)
    neither <- branch == 3L && (isTRUE(open$open) || (is.null(open) && !identified)) && !above && !below
    decision <- if (neither) paste("Report no ratio; compare the percentage of isolates with an MIC above a tested",
                                   "concentration, as mic_cutoff_scan() does.")
        else c("Report the ratio of medians and the fitted percentiles.",
               "Report the ratio of medians, without fitted percentiles.",
               "Report the limit that the MICs fix.")[branch]
    reason <- if (branch == 3L) {
        if (!identified) paste0("The comparison cannot be estimated from these MICs: ",
                                if (nzchar(row$reason)) plain_reason(row$reason, cc$unit) else row$status, ".")
        else if (!range_open && within_open)
            sprintf(paste("With %s taken separately, both MIC50 lie on the plate in only %d of %d, which hold %s%% of the isolates.",
                          "A single fitted figure would rest on the shape assumed in the others."),
                    each_held(within$held), within$levels_on_plate, within$levels,
                    format(round(100 * within$share, 1), nsmall = 1))
        else if (isTRUE(open$open))
            paste(if (neither) sprintf("The MICs set no limit to the ratio of the %s, neither above nor below.",
                                       identification_percentile(open$prob))
                  else sprintf(paste("The MICs fix the ratio of the %s from one side only: it is %s %s,",
                                     "with no %s limit, because one of the two lies beyond the plates."), identification_percentile(open$prob),
                               if (above) "above" else "below", format(signif(if (above) open$lower else open$upper, 4)),
                               if (above) "upper" else "lower"),
                  "A single fitted figure would rest on the shape assumed there.")
        else "Allowing for a second subpopulation moves the ratio outside its own interval."
    } else if (branch == 2L) {
        if (!is.null(misfit) && nrow(misfit))
            sprintf(paste("The model does not reproduce the number of isolates at %d MIC value(s); the largest",
                          "gap is at %s, with %s observed against %s expected."), nrow(misfit), misfit$reading[1L],
                    format(misfit$observed[1L]), format(signif(misfit$expected[1L], 3)))
        else component$note
    } else if (identical(component$state, "not_assessed"))
        "The model reproduces the number of isolates at every MIC."
    else paste("The model reproduces the number of isolates at every MIC.", component$note)

    # One sentence that can go into a report as it stands.
    # The two groups are named by the predictors that differ between them; the predictors held
    # equal are named once, after the interval, when the labels leave their levels out.
    pick <- function(short, full, default)
        if (short %in% names(row) && !is.na(row[[short]]) && nzchar(row[[short]])) row[[short]]
        else if (full %in% names(row)) row[[full]] else default
    ref_lab <- pick("reference_short", "reference_label", "the reference group")
    cmp_lab <- pick("comparison_short", "comparison_label", "the comparison group")
    shortened <- "reference_label" %in% names(row) && !identical(ref_lab, row$reference_label)
    held <- if (shortened && "held_fixed" %in% names(row) && !is.na(row$held_fixed) && nzchar(row$held_fixed))
        strsplit(row$held_fixed, ", ", fixed = TRUE)[[1L]] else character()
    held_text <- if (!length(held)) "" else sprintf(", with %s held equal",
        if (length(held) > 1L) paste(paste(held[-length(held)], collapse = ", "), "and", held[length(held)])
        else held)
    level <- 100 * (if ("conf.level" %in% names(row)) row$conf.level else conf.level)
    num <- function(v) sub("\\.$", "", formatC(v, digits = 3, format = "g", flag = "#"))
    sentence <- if (branch < 3L)
        sprintf("The median MIC in %s was %s times that in %s (%s%% CI %s to %s)%s.", cmp_lab,
                num(row$ratio), ref_lab, format(level), num(row$conf.low), num(row$conf.high), held_text)
    else if (above || below) {
        limit <- signif(if (above) open$lower else open$upper, 3)
        # a limit on the far side of 1 does not say which group has the higher median
        undecided <- if (above) limit < 1 else limit > 1
        sprintf("Among the isolates tested, the median MIC in %s was %s that in %s%s; the plates do not reach far enough to give a single figure.", cmp_lab,
                if (limit == 1) (if (above) "higher than" else "lower than")
                else sprintf("%s than %s times", if (above) "more" else "less", format(limit, trim = TRUE)), ref_lab,
                if (undecided) ", which leaves open in which of the two it was higher" else "")
    }
    else sprintf("These MICs do not show how many times the median MIC of %s differs from that of %s.",
                 cmp_lab, ref_lab)

    # The model of two groups alone and the readings speak of the same ratio. When the
    # fitted figure lies outside the range the readings allow, the reader has to know.
    outside <- branch < 3L && !is.null(found$table) && !found$adjusted && !is.null(open) &&
        is.finite(row$ratio) && (row$ratio < open$lower || row$ratio > open$upper)
    if (outside) sentence <- paste(sentence, sprintf(
        "The MICs themselves place this ratio %s, which the fitted figure does not match.",
        placed_by_mics(signif(open$lower, 3), signif(open$upper, 3))))
    if (branch < 3L && is.null(open)) sentence <- paste(sentence, if (length(found$trend)) sprintf(
        "This ratio follows from the trend over %s fitted to all isolates.", paste(found$trend, collapse = " and "))
        else "Whether the plates reach both medians was not checked.")

    headline <- data.frame(
        reference_label = if ("reference_label" %in% names(row)) row$reference_label else NA_character_,
        comparison_label = if ("comparison_label" %in% names(row)) row$comparison_label else NA_character_,
        reference_short = ref_lab, comparison_short = cmp_lab, held_fixed = paste(held, collapse = ", "),
        branch = branch, decision = decision, reason = reason, sentence = sentence,
        ratio = if (branch == 3L) NA_real_ else row$ratio,
        conf.low = if (branch == 3L) NA_real_ else row$conf.low,
        conf.high = if (branch == 3L) NA_real_ else row$conf.high,
        df = if ("df" %in% names(row)) row$df else NA_real_,
        method = row$method, conf.level = if ("conf.level" %in% names(row)) row$conf.level else conf.level,
        ratio_withheld = branch == 3L, ratio_as_fitted = row$ratio,
        # What was withheld, so that a report can say what it is not quoting.
        conf.low_as_fitted = row$conf.low, conf.high_as_fitted = row$conf.high,
        n_clusters = if ("n_clusters" %in% names(row)) row$n_clusters else NA_integer_,
        contrast_status = row$status, component = component$state,
        ratio_two_components = two, ratio_stable = ratio_stable,
        misfit_cells = if (is.null(misfit)) NA_integer_ else nrow(misfit),
        bound_checked = !is.null(open),
        bound_open = if (is.null(open)) NA else open$open,
        bound_low = if (is.null(open)) NA_real_ else open$lower,
        bound_high = if (is.null(open)) NA_real_ else open$upper,
        ratio_outside_bounds = outside,
        share_on_plate = if (is.null(within)) NA_real_ else within$share,
        levels_on_plate = if (is.null(within)) NA_integer_ else as.integer(within$levels_on_plate),
        levels = if (is.null(within)) NA_integer_ else as.integer(within$levels),
        stringsAsFactors = FALSE)

    split <- NULL
    if (!is.null(category)) {
        if (!inherits(category, "mic_category_check"))
            stop("category must be a mic_category_check() result.", call. = FALSE)
        split <- category$table
        headline$index_readings <- split$index_readings[1L]
        headline$index_categories <- split$index_categories[1L]
        headline$share_shown <- split$share_shown[1L]
        headline$share_shown_low <- split$share_low[1L]
        headline$share_shown_high <- split$share_high[1L]
        headline$scheme <- split$scheme[1L]
        shown <- identification_shown(split$scheme[1L], split$share_shown[1L], split$categories_differ[1L])
        if (!is.null(shown)) headline$sentence <- paste(headline$sentence, shown)
    }

    evidence <- function(quantity, value, source, note) data.frame(quantity = quantity,
        value = value, source = source, note = note, stringsAsFactors = FALSE)
    parts <- list(
        evidence("median ratio", format(signif(row$ratio, 6)), "cluster_contrast()",
                 sprintf("%s interval %s to %s%s", row$method, format(signif(row$conf.low, 6)),
                         format(signif(row$conf.high, 6)),
                         if ("df" %in% names(row) && is.finite(row$df))
                             sprintf(", %s df", format(signif(row$df, 4))) else "")),
        evidence("contrast status", row$status, "cluster_contrast()",
                 if (nzchar(row$reason)) row$reason else "The contrast is identified."),
        evidence("second component", component$state, "mic_tail_mixture()", component$note))
    if (is.finite(two)) parts[[length(parts) + 1L]] <- evidence("ratio with two components",
        format(signif(two, 6)), "mic_tail_mixture()",
        if (isTRUE(ratio_stable)) "Inside the interval of the one-component fit."
        else if (identical(ratio_stable, FALSE)) "Outside the interval of the one-component fit."
        else "No interval was available for the comparison.")
    if (!is.null(misfit)) parts[[length(parts) + 1L]] <- evidence("cells not reproduced",
        format(nrow(misfit)), "mic_fit_table()",
        if (nrow(misfit)) sprintf("Worst: %s, %s observed against %s expected, standardized residual %s.",
            misfit$reading[1L], format(misfit$observed[1L]), format(signif(misfit$expected[1L], 3)),
            format(signif(misfit$std_residual[1L], 3)))
        else sprintf("No cell departs by more than %s standardized residuals.", format(residual_cut)))
    if (!is.null(split)) parts[[length(parts) + 1L]] <- evidence("share the categories show",
        if (!is.finite(split$share_shown[1L]) || (split$share_shown[1L] >= 0 && split$share_shown[1L] <= 1))
            format(signif(split$share_shown[1L], 4))
        else if (is.null(split$categories_differ) || is.na(split$categories_differ[1L])) "difference not tested"
        else if (!split$categories_differ[1L]) "no difference shown"
        else if (split$share_shown[1L] < 0) "opposite direction" else "larger than in the MICs",
        "mic_category_check()",
        sprintf("Scheme %s: index %s on the MICs, %s on the categories.", split$scheme[1L],
                format(signif(split$index_readings[1L], 4)), format(signif(split$index_categories[1L], 4))))
    if (!is.null(data_only)) {
        ratio_row <- identification_ratio_row(data_only)
        at <- c(ratio_row, 1L)[1L]
        low <- data_only$lower[at]
        high <- data_only$upper[at]
        place <- placed_by_mics(low, high, if (length(ratio_row)) "below" else "at or below")
        about <- paste0(if (length(ratio_row)) "ratio of the ", identification_percentile(data_only$prob[at]))
        parts[[length(parts) + 1L]] <- evidence("bound from the MICs alone",
            if (is.null(place)) "no limit"
            else if (low > 0 && is.finite(high)) sprintf("%s to %s", format(signif(low, 6)), format(signif(high, 6)))
            else place, "mic_quantile_bounds()",
            if (is.null(place)) sprintf("The MICs set no limit to the %s.", about) else sprintf("The MICs place the %s %s.", about, place))
    } else parts[[length(parts) + 1L]] <- evidence("bound from the MICs alone", "not checked", "",
        if (length(found$trend)) sprintf("The ratio follows from the trend over %s, fitted to all isolates.",
                                         paste(found$trend, collapse = " and "))
        else "No fitted model and no bounds were given, so the MICs were not read without the model.")
    if (!is.null(within)) parts[[length(parts) + 1L]] <- evidence(
        sprintf("MIC50 on the plate within %s", paste(within$held, collapse = " and ")),
        sprintf("%s%% of isolates", format(round(100 * within$share, 1), nsmall = 1)), "mic_quantile_bounds()",
        sprintf("With %s taken separately, both MIC50 lie on the plate in %d of %d; the ratio counts as fixed from %s%% of the isolates.",
                each_held(within$held), within$levels_on_plate, within$levels, format(100 * min_share)))

    structure(list(table = headline, sentence = headline$sentence,
                   verdict = data.frame(branch = branch, decision = decision,
            reason = reason, contrast_identified = identified, component = component$state,
            ratio_stable = ratio_stable, tail_described = tail_described,
            bound_checked = !is.null(open),
            bound_open = if (is.null(open)) NA else open$open, stringsAsFactors = FALSE),
        evidence = do.call(rbind, parts), contrast = cc$table[rows[1L], , drop = FALSE],
        misfit = misfit, category = split, bounds = if (is.null(given)) data_only else given, within = within,
        unit = cc$unit, settings = list(uncertainty = uncertainty, residual_cut = residual_cut,
                        expected_floor = expected_floor, fit_groups = fit_groups, min_share = min_share)),
        class = "mic_identification_report")
}

# Where the MICs alone put a value. A limit of 0 or infinity is no limit.
placed_by_mics <- function(low, high, below = "below") {
    num <- function(v) sprintf("%.4g", v)
    if (low > 0 && is.finite(high)) paste("between", num(low), "and", num(high))
    else if (low > 0) paste("above", num(low))
    else if (is.finite(high)) paste(below, num(high))
}

print.mic_identification_report <- function(x, ...) {
    d <- x$table
    cat(sprintf("%s versus %s\n", d$comparison_short, d$reference_short))
    if (nzchar(d$held_fixed)) cat("Held equal: ", d$held_fixed, "\n", sep = "")
    say(paste("For the report:", d$sentence))
    say(sprintf("What to report: %s.", sub("^Report ", "", sub("\\.$", "", d$decision))))
    say(paste("Why:", d$reason))
    if (!d$ratio_withheld)
        cat(sprintf("Ratio of medians %.4g (%.4g to %.4g, %s%s)\n", d$ratio, d$conf.low, d$conf.high,
                    d$method, if (is.finite(d$df)) sprintf(", %.3g df", d$df) else ""))
    else cat(sprintf("Ratio from the fitted model, for the record only: %.4g.\n", d$ratio_as_fitted))
    if (d$n_clusters %in% 1L && identical(d$method, "model")) say(one_unit_words(x$unit))
    if (d$bound_checked || !is.null(x$bounds)) {
        b <- if (d$bound_checked) data.frame(lower = d$bound_low, upper = d$bound_high) else x$bounds
        what <- if (d$bound_checked) "the ratio of the two MIC50" else paste("the", identification_percentile(b$prob[1L]))
        place <- placed_by_mics(b$lower[1L], b$upper[1L], if (d$bound_checked) "below" else "at or below")
        say(paste0("The MICs alone", if (!is.null(x$within)) sprintf(", with every %s taken together,", paste(x$within$held, collapse = " and ")),
                   if (is.null(place)) paste(" set no limit to", what) else paste(" place", what, place), "."))
        if (d$ratio_withheld && !is.null(place))
            say("This holds for the isolates tested. mic_quantile_bound_ci() shows how far it can move with other isolates, and mic_compare() tests whether the MICs of the two groups differ.")
    } else say("Not checked: whether the MICs alone fix this ratio. Give the fitted model, or bounds.")
    if (!is.null(x$within))
        say(sprintf("With %s taken separately, both MIC50 lie on the plate in %d of %d (%.1f%% of the isolates).",
                    each_held(x$within$held), x$within$levels_on_plate, x$within$levels,
                    100 * x$within$share))
    if (!is.null(x$category) && is.finite(d$share_shown) && d$share_shown >= 0 && d$share_shown <= 1)
        say(sprintf("Categories of %s show %.1f%% of the difference (%.1f to %.1f).", d$scheme,
                    100 * d$share_shown, 100 * d$share_shown_low, 100 * d$share_shown_high))
    cat("\nEvidence\n")
    print(x$evidence[c("quantity", "value", "source")], row.names = FALSE, ...)
    invisible(x)
}
