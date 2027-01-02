# One call from a table of readings to a report: does a difference between two
# groups hold with the laboratory as the unit, is it larger than the
# reproducibility of the test, and did the control strain or other antibiotics
# in the data move with it? The controls describe what else moved;
# they do not say why. A control that shows no change is evidence only when its
# readings could have shown one, so the report also says whether they rule out a
# shift of margin dilutions.

# The two groups of d within laboratories. by_laboratory: the laboratory is the
# unit, else every reading is. n: readings per group; scan: NULL when no
# concentration splits the readings; shift: can a shift of margin be ruled out?
# outside: readings at or below the lowest concentration or above the highest.
# keep_unit: the main comparison has several laboratories, see cutoff_scan().
compare_scan <- function(d, group, lev, laboratory, by_laboratory, margin, n_perm, conf.level, seed, keep_unit = FALSE) {
    d <- d[as.character(d[[group]]) %in% lev, , drop = FALSE]
    arm <- match(as.character(d[[group]]), lev)
    n <- tabulate(arm, 2L)
    b <- mdc_intervals(d$bounds, seq_len(nrow(d)))
    outside <- sum(b$left == 0 | b$right == Inf, na.rm = TRUE)
    if (any(n == 0L)) return(list(n = n, outside = outside, scan = NULL, shift = NULL))
    lab <- if (!is.null(laboratory) && !is.null(d[[laboratory]])) as.character(d[[laboratory]])
    unit <- if (by_laboratory) lab
    if (!keep_unit && one_unit(unit)) unit <- NULL
    scan <- tryCatch(cutoff_scan(d$bounds, factor(lev[arm], lev), strata = lab, cluster = unit, n_perm = n_perm,
                                 conf.level = conf.level, seed = seed, keep_unit = keep_unit),
                     error = function(e) if (grepl("^No (concentration|stratum)", conditionMessage(e))) NULL else stop(e))
    shift <- if (!is.null(margin)) {
        if (!is.null(seed)) {
            had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
            if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
            on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
                    else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
            set.seed(seed)
        }
        h <- if (is.null(lab)) rep.int(1L, nrow(d)) else match(lab, sort(unique(lab), method = "radix"))
        scan_shift_excluded(b$left, b$right, arm, h, if (!is.null(unit) && anyDuplicated(unit)) unit,
                            margin, n_perm, conf.level)
    }
    list(n = n, outside = outside, scan = scan, shift = shift)
}

# "higher" or "lower": where the comparison group lies at the concentration that differs most
compare_direction <- function(s) {
    if (is.null(s) || !s$differ) return(NA_character_)
    at <- which.min(abs(s$table$cutoff - s$cutoff))
    if (s$table$statistic[at] > 0) "higher" else "lower"
}

# The rows of d with a reading, and a sentence on those without one, by group
compare_readable <- function(d, group, what) {
    ok <- !is.na(d$bounds$left) & !is.na(d$bounds$right)
    if (all(ok)) return(list(data = d, sentence = NULL))
    if (!any(ok)) stop("None of the ", what, " could be read.", call. = FALSE)
    lost <- table(d[[group]], ok)
    list(data = d[ok, , drop = FALSE], sentence = sprintf("Left out because missing or unreadable: %d of %d %s (%s).",
        sum(!ok), length(ok), what, paste(lost[, "FALSE"], "in", rownames(lost), collapse = ", ")))
}

mic_compare <- function(data, group, drug = NULL, antibiotic = NULL, laboratory = NULL, control = NULL,
                        breakpoint = NULL, margin = 1L, n_perm = 9999L, conf.level = .95, seed = NULL)
    compare_groups(data, group, drug, antibiotic, laboratory, control, breakpoint, margin, n_perm, conf.level, seed)

# by_laboratory: the laboratory is the unit; else the isolates are, compared within laboratories
compare_groups <- function(data, group, drug = NULL, antibiotic = NULL, laboratory = NULL, control = NULL,
                           breakpoint = NULL, margin = 1L, n_perm = 9999L, conf.level = .95, seed = NULL, by_laboratory = TRUE) {
    check_conf_level(conf.level)
    if (!is.data.frame(data) || !is.data.frame(data$bounds))
        stop("data needs a column bounds of MIC intervals, as import_mic_table() and mic_to_interval() give.", call. = FALSE)
    column <- function(name, table, what) {
        if (!is.character(name) || length(name) != 1L || !name %in% names(table))
            stop(what, " must name a column.", call. = FALSE)
    }
    column(group, data, "group")
    if (!is.null(laboratory)) column(laboratory, data, "laboratory")
    if (is.null(drug) != is.null(antibiotic))
        stop("Give both antibiotic, the column, and drug, the antibiotic compared, or neither.", call. = FALSE)
    if (is.null(antibiotic)) {
        known <- names(data)[tolower(names(data)) %in% c("antibiotic", "antimicrobial", "antimicrobial_agent", "agent", "drug")]
        held <- vapply(known, function(k) length(unique(stats::na.omit(as.character(data[[k]])))), 1L)
        if (any(held > 1L)) stop(sprintf(paste("The column %s holds %d antibiotics. Name it in antibiotic and the one to be",
            "compared in drug; the others are then used as controls."), known[held > 1L][1L], held[held > 1L][1L]), call. = FALSE)
    }
    readable <- compare_readable(data, group, "MIC results")
    data <- readable$data
    main <- data
    rest <- NULL
    if (!is.null(antibiotic)) {
        column(antibiotic, data, "antibiotic")
        main <- data[as.character(data[[antibiotic]]) %in% drug, , drop = FALSE]
        rest <- data[!as.character(data[[antibiotic]]) %in% drug, , drop = FALSE]
        if (!nrow(main)) stop("No readable MIC of the antibiotic ", drug, ".", call. = FALSE)
    }
    g <- main[[group]]
    lev <- if (is.factor(g)) levels(droplevels(g)) else sort(unique(as.character(g)))
    if (length(lev) != 2L) stop("group must hold exactly two groups for the antibiotic compared.", call. = FALSE)
    lab <- if (!is.null(laboratory)) as.character(main[[laboratory]])
    scan <- mic_cutoff_scan(main$bounds, factor(as.character(g), lev), breakpoint = breakpoint, strata = lab,
                            cluster = if (by_laboratory) lab, margin = margin, n_perm = n_perm, conf.level = conf.level, seed = seed)
    direction <- compare_direction(scan)
    within <- !is.null(laboratory) && !scan$one_unit
    words <- function(p) if (p < .001) "p below 0.001" else paste("p =", format(round(p, 3), nsmall = 3))
    by <- if (is.null(margin) || margin == 1L) "one twofold dilution" else sprintf("%d twofold dilutions", as.integer(margin))
    apart <- scan$table$cutoff[is.na(scan$table$statistic)]
    listed <- function(v) paste(format(v, trim = TRUE), collapse = ", ")
    sentence <- c(scan_sentence(scan, laboratory_words), scan_breakpoint_sentences(scan, laboratory_words),
        if (length(scan$undecided)) sprintf("Concentrations not compared, because %s: %s mg/L.%s",
            if (within) "in no laboratory do all plates tell which MICs are higher" else "not every plate tells which MICs are higher",
            listed(scan$undecided),
            if (is.null(laboratory)) " Name the laboratory to compare the isolates within laboratories." else ""),
        if (length(apart)) sprintf(
            "Concentrations not compared, because no laboratory holds both groups with isolates on both sides: %s mg/L.", listed(apart)),
        readable$sentence,
        if (is.null(control) && scan$differ) sprintf(
            "No results of a control strain were given, so a%s shift of the test itself is not excluded.",
            if (!is.null(scan$beyond) && scan$beyond$differ) " larger" else ""))

    control_scan <- NULL
    if (!is.null(control)) {
        if (!is.data.frame(control) || !is.data.frame(control$bounds))
            stop("control needs a column bounds, like data.", call. = FALSE)
        column(group, control, "group (in control)")
        if (!is.null(antibiotic) && antibiotic %in% names(control))
            control <- control[as.character(control[[antibiotic]]) %in% drug, , drop = FALSE]
        readable <- compare_readable(control, group, "results of the control strain")
        control <- readable$data
        # the control asks about the test in the laboratories that read it, so its readings are the units
        k <- compare_scan(control, group, lev, laboratory, FALSE, margin, n_perm, conf.level, seed)
        s <- k$scan
        d <- compare_direction(s)
        excluded <- !is.null(k$shift) && k$shift$excluded
        control_scan <- list(n = sum(k$n), n_reference = k$n[1L], n_comparison = k$n[2L], n_outside = k$outside,
                             differ = !is.null(s) && s$differ, direction = d,
                             p_value = if (is.null(s)) NA_real_ else s$p_value,
                             shift_excluded = if (is.null(k$shift)) NA else excluded,
                             p_shift = if (is.null(k$shift)) NA_real_ else k$shift$p, scan = s)
        counts <- sprintf("%d results in %s, %d in %s", k$n[1L], lev[1L], k$n[2L], lev[2L])
        sentence <- c(sentence, if (any(k$n == 0L))
            "The control strain was not tested in both groups, so it says nothing about the test."
            else if (control_scan$differ) paste0(
                sprintf("The MICs of the control strain changed too, towards %s values (%s; %s)", d, words(s$p_value), counts),
                if (identical(d, direction)) ": a change of the test itself is not excluded",
                if (excluded) sprintf("; a shift of %s is ruled out (%s)", by, words(k$shift$p)), ".")
            else if (is.null(k$shift)) sprintf(
                "The MICs of the control strain show no change (%s). Whether they rule one out is not tested without a margin.", counts)
            else if (excluded) sprintf(
                "The MICs of the control strain show no change and rule out a shift of %s of the test (%s; %s).", by, words(k$shift$p), counts)
            else paste0(sprintf(
                "The MICs of the control strain show no change, but they do not rule out a shift of %s of the test either (%s; %s).",
                by, words(k$shift$p), counts),
                if (2L * k$outside >= sum(k$n)) sprintf(
                    " %d of the %d lie at or below the lowest concentration of the plate or above the highest, where a shift does not show.",
                    k$outside, sum(k$n))), readable$sentence)
    }

    others <- NULL
    if (!is.null(rest) && nrow(rest)) {
        names_of <- sort(unique(as.character(rest[[antibiotic]])))
        others <- do.call(rbind, lapply(names_of, function(a) {
            d <- rest[as.character(rest[[antibiotic]]) == a, , drop = FALSE]
            k <- compare_scan(d, group, lev, laboratory, by_laboratory, margin, n_perm, conf.level, seed, keep_unit = within && by_laboratory)
            s <- k$scan
            if (is.null(s)) return(NULL)
            where <- compare_direction(s)
            data.frame(antibiotic = a, n_reference = s$n[1L], n_comparison = s$n[2L], p_value = s$p_value,
                       differ = s$differ, direction = where,
                       same_direction = !is.na(where) && identical(where, direction),
                       shift_excluded = if (is.null(k$shift)) NA else k$shift$excluded,
                       p_shift = if (is.null(k$shift)) NA_real_ else k$shift$p, stringsAsFactors = FALSE)
        }))
        if (!is.null(others)) {
            if (!is.na(direction)) {
                same <- others$antibiotic[others$same_direction]
                sentence <- c(sentence, sprintf("%d of %d other antibiotics in the data changed in the same direction%s.",
                    length(same), nrow(others), if (length(same)) paste0(" (", paste(same, collapse = ", "), ")") else ""))
            } else sentence <- c(sentence, sprintf("%d of %d other antibiotics in the data changed.",
                    sum(others$differ), nrow(others)))
            if (!is.null(margin)) sentence[length(sentence)] <- paste(sentence[length(sentence)], sprintf(
                "For %d of the %d a shift of %s is ruled out.", sum(others$shift_excluded), nrow(others), by))
        }
    }
    if (is.null(laboratory)) sentence <- c(sentence,
        "No laboratory is given: isolates are the units, and a difference may be that of one laboratory.")

    structure(list(scan = scan, control = control_scan, others = others, groups = lev, drug = drug,
                   laboratories = if (is.null(laboratory)) NA_integer_ else length(unique(lab)),
                   sentence = sentence), class = "mic_compare")
}

print.mic_compare <- function(x, ...) {
    cat(if (!is.null(x$drug)) paste0(x$drug, ": ") else "", x$groups[2L], " (", x$scan$n[2L], " isolates) versus ",
        x$groups[1L], " (", x$scan$n[1L], " isolates)",
        if (!is.na(x$laboratories)) sprintf(", %d laborator%s", x$laboratories, if (x$laboratories == 1L) "y" else "ies") else "",
        "\n", sep = "")
    for (s in x$sentence) writeLines(strwrap(s, width = getOption("width", 80L), exdent = 2L))
    if (!is.null(x$others)) {
        cat("Other antibiotics in the data:\n")
        print(x$others[c("antibiotic", "n_reference", "n_comparison", "p_value", "direction")], row.names = FALSE, ...)
    }
    invisible(x)
}
