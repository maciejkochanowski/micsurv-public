# Defaults and sentences shared by the functions that show a fitted ratio of MICs.

# A fit that names laboratories but asked for no refits has no percentile limits, so
# its default interval is the CR2 one, which needs none. A method or refits that the
# user named stay. One laboratory alone is no unit, so its isolates are.
default_uncertainty <- function(model, uncertainty) {
    b <- model$bootstrap
    if (!identical(uncertainty, "auto") || is.null(b) || !isTRUE(b$requested == 0L)) return(uncertainty)
    if (isTRUE(b$n_clusters >= 2L)) "cluster_cr2" else "model"
}

# The one method that a report is written from, when the user names none: the laboratory as the
# unit where the model names laboratories, the isolate where it does not. Of a contrast that was
# calculated before, the CR2 row, or the first one when it holds no such row.
report_uncertainty <- function(model, uncertainty) {
    if (!identical(uncertainty, "auto")) return(uncertainty)
    if (inherits(model, "micsurv")) return(if (isTRUE(model$bootstrap$n_clusters >= 2L)) "cluster_cr2" else "model")
    have <- if (is.list(model) && is.data.frame(model$table)) as.character(model$table$method)
    if (!length(have) || "cluster_cr2" %in% have) "cluster_cr2" else have[1L]
}

# The column of the independent units under the name the user gave it. A vector of
# identifiers has no name to repeat.
unnamed_unit <- "laboratory (or other unit)"
unit_name <- function(cluster) {
    if (is.call(cluster) && identical(cluster[[1L]], as.name("$"))) cluster <- cluster[[3L]]
    if (!is.symbol(cluster) && !(is.character(cluster) && length(cluster) == 1L)) return(unnamed_unit)
    name <- as.character(cluster)
    if (is.na(name) || !nzchar(name)) unnamed_unit else name
}

# One laboratory in the whole column shows no variation between laboratories. Its isolates are
# then the units, as they are without the column, and the result holds for that laboratory.
one_unit <- function(id) length(id) > 1L && !anyNA(id) && length(unique(as.character(id))) == 1L
one_unit_words <- function(unit = NULL) paste0("All isolates come from one ", if (is.null(unit)) unnamed_unit else unit,
    ", so isolates are the units and the result holds for it alone.")

# Does the plate fix the ratio? The rule is that of mic_identification_report(). NA when
# there are no two groups of isolates to look at, as for a trend along a number.
plate_columns <- function(found) {
    known <- !is.null(found) && !is.null(found$table)
    note <- plate_ratio_note(found)
    data.frame(fixed_by_plate = if (known) is.null(note) else NA,
               plate_note = if (!known) NA_character_ else if (is.null(note)) "" else note,
               stringsAsFactors = FALSE)
}

# The two groups that a coefficient compares: one level of a predictor against its
# reference level, or the two values of a number that lie one unit apart. `compares` says
# what the others are: "one unit" more of a number; the "location" of a group in mg/L, which
# is no ratio at all, in a formula without an intercept; or a "part" of an interaction or
# another coding.
coefficient_groups <- function(x, terms, frame, raw) {
    out <- data.frame(term = colnames(x), variable = NA_character_, reference = NA_character_,
                      level = NA_character_, compares = "part", stringsAsFactors = FALSE)
    factors <- attr(terms, "factors")
    order <- attr(terms, "order")
    assign <- attr(x, "assign")
    if (!is.matrix(factors) || length(assign) != ncol(x)) return(out)
    for (j in which(order == 1L)) {
        name <- rownames(factors)[factors[, j] > 0]
        if (length(name) != 1L || any(factors[name, order > 1L] > 0)) next
        at <- which(assign == j)
        # a column with a space in its name stands between backticks in the formula
        if (!name %in% names(frame)) name <- gsub("^`|`$", "", name)
        v <- frame[[name]]
        if (!is.atomic(v) || is.null(v) || !is.null(dim(v))) next
        if (is_numeric_vector(v)) out$compares[at] <- "one unit" else
            if (identical(attr(terms, "intercept"), 0L) && length(at) == length(unique(v))) {
                out$compares[at] <- "location"
                next
            }
        if (is.null(raw) || nrow(raw) != nrow(frame)) next
        # factor(year) and the like: the levels must be the values of one column of the data
        column <- if (name %in% names(raw)) name else tryCatch(all.vars(str2lang(name)), error = function(e) character())
        if (length(column) != 1L || !column %in% names(raw)) next
        values <- as.character(v)
        if (!identical(values, as.character(raw[[column]]))) next
        if (is_numeric_vector(v)) {
            pair <- sort(unique(v))
            if (length(at) != 1L || length(pair) != 2L) next
            # 2017 and 2019: the plate can be looked at, but the ratio is that for one year
            if (abs(diff(pair) - 1) < 1e-8) out$compares[at] <- "two groups"
            pair <- as.character(pair)
        } else {
            out$compares[at] <- "two groups"
            coding <- attr(x, "contrasts")[[name]]
            if (is.null(coding)) coding <- attr(x, "contrasts")[[paste0("`", name, "`")]]
            levels <- unique(values)
            hit <- match(gsub("`", "", out$term[at], fixed = TRUE), paste0(gsub("`", "", name, fixed = TRUE), levels))
            left <- setdiff(seq_along(levels), hit)
            if (!is.character(coding) || !coding %in% c("contr.treatment", "contr.SAS") || anyNA(hit) || length(left) != 1L) {
                out$compares[at] <- "part"
                next
            }
            pair <- levels[c(left, hit)]
        }
        out$variable[at] <- column
        out$reference[at] <- pair[1L]
        out$level[at] <- pair[-1L]
    }
    out
}

# One row for each combination of predictors and MIC interval, with its isolates, so
# that thousands of isolates cost no more than the cells they fill.
plate_cells <- function(frame, raw, frequency) {
    y <- unclass(frame[[1L]])
    code <- function(v) match(v, unique(v))
    whole <- list(raw_predictors = raw, model = frame, frequency = frequency)
    if (!is.matrix(y) || !all(vapply(raw, function(v) is.atomic(v) && is.null(dim(v)), logical(1)))) return(whole)
    key <- do.call(paste, unname(c(lapply(raw, code), lapply(seq_len(ncol(y)), function(j) code(y[, j])))))
    key <- code(key)
    first <- !duplicated(key)
    list(raw_predictors = raw[first, , drop = FALSE], model = frame[first, , drop = FALSE],
         frequency = as.vector(rowsum(frequency, key, reorder = TRUE)))
}

# The groups of each coefficient and whether the plate fixes their ratio. This is found
# once, when the model is fitted: tidy_micsurv() is called far more often than a fit.
coefficient_plates <- function(x, terms, frame, raw, frequency) {
    out <- cbind(coefficient_groups(x, terms, frame, raw), plate_columns(NULL))
    at <- which(!is.na(out$variable))
    if (!length(at)) return(out)
    cells <- plate_cells(frame, raw, frequency)
    found <- lapply(at, function(i) {
        pair <- stats::setNames(data.frame(c(out$reference[i], out$level[i]), stringsAsFactors = FALSE), out$variable[i])
        plate_columns(tryCatch(identification_auto_bounds(cells, pair, 1:2), error = function(e) NULL))
    })
    out[at, c("fixed_by_plate", "plate_note")] <- do.call(rbind, found)
    out
}

model_plates <- function(model) {
    if (!is.null(model$plate_check)) return(model$plate_check)
    tryCatch(coefficient_plates(model$x, model$terms, model$model, model$raw_predictors, model_frequency(model)),
             error = function(e) cbind(data.frame(term = names(stats::coef(model)), variable = NA_character_,
                 reference = NA_character_, level = NA_character_, compares = "part", stringsAsFactors = FALSE), plate_columns(NULL)))
}

# Name and value of every column of the two profiles, "year 2018, host pigs"
pair_words <- function(pair) vapply(1:2, function(i) paste(names(pair),
    vapply(pair, function(v) as.character(v[i]), character(1)), collapse = ", "), character(1))

# The two groups whose laboratories were counted: by the one predictor that differs,
# whatever is held equal beside it.
group_words <- function(profiles, contrast, group) {
    if (is.null(group) || is.na(group)) return(NULL)
    paste(group, as.character(profiles[[group]][contrast]))
}

# Names of the two groups in words, "year 2018" and "year 2017". With an interaction the
# ratio belongs to the levels held equal, and these are named too.
profile_words <- function(model, profiles, contrast) {
    pair <- profiles[contrast, , drop = FALSE]
    differs <- vapply(pair, function(v) length(unique(as.character(v))) > 1L, logical(1))
    if (!ncol(pair) || !any(differs)) return(paste("profile", contrast))
    if (!identical(contrast_short_labels(model, profiles, contrast), profile_labels(profiles, contrast)))
        pair <- pair[differs]
    pair_words(pair)
}

plain_number <- function(v, few = 3L) vapply(v, function(u) {
    if (is.na(u)) return("-")
    if (is.infinite(u)) return(if (u > 0) "no upper limit" else "no lower limit")
    digits <- if (abs(u) >= 100) 4L else few
    # a limit of 1.003 must not read as 1, the value of no difference
    while (digits < 7L && signif(u, digits) == 1 && abs(u - 1) > 5e-7) digits <- digits + 1L
    u <- signif(u, digits)
    if (u != 0 && (abs(u) >= 1e6 || abs(u) < 1e-4)) return(format(signif(u, 3L), scientific = TRUE))
    format(u, digits = 7L, big.mark = ",", scientific = FALSE, trim = TRUE)
}, character(1), USE.NAMES = FALSE)

# Twofold dilutions with their sign: plus is a higher MIC in the group compared
plain_dilutions <- function(v) {
    v <- round(v, 2L)
    ifelse(is.na(v), "-", sprintf("%+.2f", ifelse(v == 0, 0, v)))
}

# A value with its limits in one cell, so that a table fits a narrow console
with_limits <- function(value, low, high, text = plain_number) paste0(text(value),
    ifelse(is.na(low) | is.na(high), "", paste0(" (", text(low), " to ", text(high), ")")))

plain_level <- function(level) paste0(format(100 * level, digits = 6L, trim = TRUE), "%")

say <- function(...) {
    text <- c(...)
    writeLines(strwrap(text[!is.na(text) & nzchar(text)], width = getOption("width", 80L), exdent = 2L))
}

# The reasons in the tables are written for the statistical log; these are for the reader
plain_reason <- function(reason, unit = NULL) {
    if (length(reason) != 1L || is.na(reason) || !nzchar(reason)) return("")
    if (is.null(unit)) unit <- unnamed_unit
    after <- function() trimws(sub("^[^:]*:", "", reason))
    starts <- function(text) startsWith(reason, text)
    if (starts("Independent replication is missing"))
        return(sprintf(paste("the comparison falls away when a single %s is left out, so the variation between units",
                             "cannot be measured"), unit))
    if (starts("Omitting any listed cluster") || starts("Omission leaves the location unbounded"))
        return(sprintf("without %s the other MICs set no limit to it", after()))
    if (starts("Unresolved location after omission")) return(sprintf("without %s the other MICs do not fix it", after()))
    if (starts("No cluster refits requested")) return("no resamples were asked for (n_boot = 0)")
    if (starts("Fewer than two successful cluster refits")) return("fewer than two of the resamples gave a result")
    if (grepl("effectively identical estimates", reason, fixed = TRUE))
        return(sprintf("leaving out or resampling any %s gives the same result, so there is no variation to measure", unit))
    if (starts("Cluster uncertainty requires")) return("the model was fitted without a column of laboratories or other units")
    if (starts("One or more cluster deletions failed"))
        return(sprintf("the model could not be fitted again without one %s", unit))
    if (starts("Scale replication is numerically unresolved")) return(sprintf("without one %s the spread is not fixed", unit))
    if (starts("The sandwich variance")) return("the calculation gave no usable variance")
    if (starts("No finite joint AFT location estimate"))
        return(paste("the MICs above or below the tested concentrations allow a ratio without limit, as when all MICs of",
                     "a group lie above the plate"))
    if (starts("No retained observations for requested factor level")) return(paste("no isolates with", after()))
    sub("[.]$", "", reason)
}

# The ratio, its interval and the same numbers in twofold dilutions. Where the plate does
# not fix the ratio the note follows at once, and nothing is said about the value 1.
ratio_words <- function(words, ratio, low, high, level, reason = "", held = "", note = "", unit = NULL) {
    reason <- plain_reason(reason, unit)
    if (!is.finite(ratio) || ratio <= 0)
        return(sprintf("No ratio of the MICs for %s and %s could be calculated%s.", words[2L], words[1L],
                       if (nzchar(reason)) paste0(": ", reason) else ""))
    # plate_ratio_note() answers NULL when the plate fixes the ratio
    if (is.null(note)) note <- ""
    limits <- is.finite(low) && is.finite(high)
    first <- sprintf("For %s the MICs are %s times those for %s%s, calculated by the model%s.", words[2L],
        plain_number(ratio), words[1L],
        if (limits) sprintf(" (%s interval %s to %s)", plain_level(level), plain_number(low), plain_number(high)) else "",
        if (is.na(held) || !nzchar(held)) "" else paste(" with", held, "held equal"))
    second <- sprintf("In twofold dilutions the difference is %s%s.", plain_dilutions(log2(ratio)),
        if (limits) sprintf(" (%s to %s)", plain_dilutions(log2(low)), plain_dilutions(log2(high))) else "")
    third <- if (!limits) paste0("No interval was calculated", if (nzchar(reason)) paste0(": ", reason), ".") else
        if (!is.na(note) && nzchar(note)) "" else
        if (low <= 1 && high >= 1) "The interval includes 1, the value of no difference." else
            "The interval does not include 1, the value of no difference."
    c(paste(first, second, third), if (is.na(note)) paste("The plates were not checked for this ratio (a trend along a",
        "number, or a group without isolates), so it can rest on the shape assumed for the model.") else note)
}

# What the interval counts as one independent observation
unit_words <- function(method, unit = NULL, n = NA, groups = c(NA, NA, NA), words = c("", ""),
                       contributing = NA, resamples = NA, limits = TRUE, where = "on this comparison") {
    if (!limits) return("")
    if (method %in% c("model", "wald", "delta") && !is.null(unit) && n %in% 1L) return(one_unit_words(unit))
    if (method %in% c("model", "wald", "delta"))
        return(paste0("The interval counts every isolate as independent",
                      if (is.null(unit)) "." else sprintf(" and leaves out that isolates share a %s.", unit)))
    # a selection of rows of the table has lost the name
    text <- sprintf("The interval counts each %s as one unit", if (is.null(unit)) unnamed_unit else unit)
    if (!is.na(n)) text <- paste0(text, sprintf(": %s in all", format(n)))
    if (!anyNA(groups)) text <- paste0(text, sprintf(", %s with %s, %s with %s, %s with both",
        groups[1L], words[1L], groups[2L], words[2L], groups[3L]))
    text <- paste0(text, ".")
    if (method == "cluster_bootstrap" && !is.na(resamples))
        text <- paste(text, sprintf("It comes from %s resamples of whole units.", format(resamples)))
    # The bound of ci_interpretation(). So few units leave the resampled and the plain
    # sandwich interval too short; the others allow for it as far as they can.
    if (!is.na(contributing) && contributing <= 4L || any(groups[1:2] <= 2L, na.rm = TRUE))
        text <- paste(text, sprintf("So few units bear %s that the interval %s.", where,
            if (method %in% c("cluster_bootstrap", "cluster_sandwich")) "can be too narrow" else "is itself uncertain"))
    text
}

# The row that the first sentence speaks about: one with limits, and one that counts
# laboratories before one that does not.
leading_row <- function(method, low, high) {
    ready <- is.finite(low) & is.finite(high)
    by_unit <- !method %in% c("model", "wald", "delta")
    c(which(ready & by_unit), which(ready), 1L)[1L]
}

# "model" is what uncertainty = takes; the tables say "wald" or "delta" for it
shown_method <- function(method) ifelse(method %in% c("wald", "delta"), "model", method)

print_plain <- function(d) print.data.frame(d, row.names = FALSE, right = TRUE)

# Rows of tidy_micsurv(): sentences for the first comparisons of groups, then the table
say_effects <- function(t, unit, more = 0L, sentences = 2L) {
    named <- !is.na(t$comparison_label)
    place <- t$compares %in% "location"
    lead <- leading_row(t$method, t$conf.low, t$conf.high)
    # speak of the comparisons that have an interval, and of years before forty laboratories
    spoken <- which(named & is.finite(t$fold_change) & t$method == t$method[lead])
    if (any(is.finite(t$conf.low[spoken]))) spoken <- spoken[is.finite(t$conf.low[spoken])]
    levels <- table(t$reference_label[spoken])
    spoken <- utils::head(spoken[order(as.vector(levels[t$reference_label[spoken]]))], sentences)
    for (i in spoken)
        say(ratio_words(c(t$reference_label[i], t$comparison_label[i]), t$fold_change[i], t$conf.low[i],
                        t$conf.high[i], t$conf.level[i], t$reason[i], note = t$plate_note[i], unit = unit))
    level <- plain_level(t$conf.level[1L])
    show <- data.frame(comparison = ifelse(named, paste(t$comparison_label, "vs", bare_level(t)), t$term),
        ratio = plain_number(t$fold_change), low = plain_number(t$conf.low), high = plain_number(t$conf.high),
        dilutions = plain_dilutions(t$log2_shift), stringsAsFactors = FALSE)
    if (any(!is.na(t$fixed_by_plate)))
        show$fixed_by_plate <- ifelse(is.na(t$fixed_by_plate), "-", ifelse(t$fixed_by_plate, "yes", "no"))
    if (length(unique(t$method)) > 1L) show$uncertainty <- shown_method(t$method)
    if (any(t$status != "ok")) show$status <- t$status
    if (any(place)) {
        # the location of the weibull distribution is its 63.2 percent point, not its median
        dist <- attr(t, "dist")
        what <- if (is.null(dist)) "MIC50, or MIC63 for the weibull distribution" else if (dist == "weibull") "MIC63" else "MIC50"
        say(paste0("The formula has no intercept, so these rows are not ratios: each is the MIC of one group in mg/L (", what,
                   "), calculated by the model with ", level, " intervals",
                   if (!all(place)) ", the other terms of the formula at their reference or zero", ":"))
        groups <- show[place, setdiff(names(show), c("dilutions", "fixed_by_plate")), drop = FALSE]
        names(groups)[1:2] <- c("group", "MIC")
        print_plain(groups)
    }
    if (any(!place)) {
        say(paste0("Ratios of MICs calculated by the model, with ", level,
                   " intervals (1 = no difference, 2 = one twofold dilution higher):"))
        print_plain(show[!place, , drop = FALSE])
    }
    if (more > 0L) say(sprintf("%d more rows are in tidy_micsurv().", more))
    say_terms(t)
    loose <- which(!is.na(t$fixed_by_plate) & !t$fixed_by_plate)
    if (length(setdiff(loose, spoken)))
        say(paste("Where fixed_by_plate is no, the plates do not reach the MIC50 of both groups, or do so in too few of",
                  "the laboratories or other groups held equal, and the ratio rests on the shape assumed for the model."))
    else if (!length(loose) && any(!is.na(t$fixed_by_plate)))
        say("fixed_by_plate is yes: the tested concentrations reach the MIC50 of both groups.")
    # the reason that the sentences above have not given yet
    why <- unique(vapply(setdiff(which(!is.finite(t$conf.low)), spoken), function(i) plain_reason(t$reason[i], unit), character(1)))
    why <- setdiff(why[nzchar(why)], vapply(spoken, function(i) plain_reason(t$reason[i], unit), character(1)))
    if (length(why)) say(paste0("Rows without an interval: ", paste(utils::head(why, 2L), collapse = "; or "), "."))
    ok <- t$status == "ok" & t$method == t$method[lead]
    few <- any(t$n_contributing[ok] <= 4L, na.rm = TRUE)
    say(unit_words(t$method[lead], unit, max(t$n_clusters),
                   contributing = if (few) min(t$n_contributing[ok], na.rm = TRUE) else NA,
                   resamples = max(t$n_successful), limits = any(is.finite(t$conf.low)),
                   where = if (sum(ok) > 1L) "on some of these rows" else "on this comparison"))
    invisible(NULL)
}

# "2017" of "year 2017", also when the name of the column has spaces
bare_level <- function(t) substring(t$reference_label, nchar(t$variable) + 2L)

# What a row stands for that compares no two groups
say_terms <- function(t) {
    unit <- unique(t$term[t$compares %in% "one unit"])
    open <- unique(t$term[t$compares %in% "one unit" & is.na(t$fixed_by_plate)])
    part <- unique(t$term[t$compares %in% "part"])
    listed <- function(v) paste(c(utils::head(v, 3L), if (length(v) > 3L) "others"), collapse = ", ")
    if (length(unit)) say(paste0(listed(unit), ": the ratio for one unit more, from the trend over all isolates.",
        if (length(open)) sprintf(" Whether the plates reach the MIC50 was not checked for %s.",
                                  if (length(open) == length(unit)) "it" else listed(open)) else ""))
    if (length(part)) say(sprintf(paste("%s: not a ratio of two groups by itself (an interaction or another coding of a predictor)",
        "and not checked against the plates; cluster_contrast() gives the ratio for two groups that you name."), listed(part)))
}
