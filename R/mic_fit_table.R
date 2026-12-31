# Observed and fitted reading counts, one row per panel cell.
#
# A fitted AFT is checked against the readings it was fitted to, cell by cell:
# the expected count of a cell is the sum over that cell's rows of the fitted
# probability of the cell, so expected counts respect each row's own panel and
# each row's own linear predictor. This is the table that shows where a common
# shift fails, which neither a ratio nor a quantile reports.
#
# The Pearson sum is descriptive. Parameters were fitted on the same readings
# and cells are pooled across profiles, so it is not a chi-squared statistic
# with nominal degrees of freedom. Read the per-cell residuals, not a p-value.
panel_cells <- function(grid) {
    if (!is_numeric_vector(grid) || length(grid) < 1L || any(!is.finite(grid) | grid <= 0) ||
        is.unsorted(grid, strictly = TRUE))
        stop("Each panel grid must be strictly increasing finite positive concentrations.", call. = FALSE)
    list(lower = c(0, grid), upper = c(grid, Inf),
         label = c(paste0("<=", format(grid[1L], trim = TRUE)),
                   if (length(grid) > 1L) format(grid[-1L], trim = TRUE),
                   paste0(">", format(grid[length(grid)], trim = TRUE))))
}

# Endpoints come from the same documented wells, so a relative tolerance is
# enough to match a reading to its cell without accepting a different well.
same_well <- function(x, y, tol = 1e-8) {
    (x == y) | (is.finite(x) & is.finite(y) & x > 0 & y > 0 & abs(log(x / y)) <= tol)
}

cell_index <- function(left, right, cells) {
    index <- rep(NA_integer_, length(left))
    for (j in seq_along(cells$lower)) {
        at <- is.na(index) & same_well(left, cells$lower[j]) & same_well(right, cells$upper[j])
        index[at] <- j
    }
    index
}

# Group the analysis rows by the panel each reading was read on. Without a
# supplied dictionary the grid is reconstructed from the observed endpoints
# inside the documented limits, which can only miss an unobserved well.
mic_panel_keys <- function(model, panels, panel = NULL) {
    n <- nrow(model$x)
    limits <- model$panel_range
    known <- rep(FALSE, n)
    if (!is.null(limits)) known <- is.finite(limits$panel_min) & is.finite(limits$panel_max)
    key <- rep("undocumented panel", n)
    key[known] <- sprintf("(%s, %s]", format(limits$panel_min[known], trim = TRUE),
                          format(limits$panel_max[known], trim = TRUE))
    if (is.null(panels)) {
        if (!is.null(panel)) stop("`panel` needs `panels`.", call. = FALSE)
        bounds <- mic_intervals(model$y)
        grids <- lapply(split(seq_len(n), key), function(rows) {
            ends <- c(bounds$left[rows], bounds$right[rows])
            ends <- sort(unique(ends[is.finite(ends) & ends > 0]))
            if (all(known[rows]))
                ends <- ends[ends >= min(limits$panel_min[rows]) & ends <= max(limits$panel_max[rows])]
            if (!length(ends)) stop("A panel has no finite reading endpoint.", call. = FALSE)
            ends
        })
        return(list(key = key, grids = grids, reconstructed = TRUE))
    }
    if (!is.list(panels) || !length(panels) || is.null(names(panels)) ||
        anyDuplicated(names(panels)) || any(!nzchar(names(panels))))
        stop("Supply panels as a named list of concentration grids.", call. = FALSE)
    invisible(lapply(panels, panel_cells))
    if (!is.null(panel)) {
        key <- diagnostic_groups(model, panel)
        absent <- setdiff(key, names(panels))
        if (length(absent))
            stop("No supplied panel is named ", absent[1L], ".", call. = FALSE)
        return(list(key = key, grids = panels[unique(key)], reconstructed = FALSE))
    }
    if (!all(known))
        stop("Matching supplied panels needs documented panel limits on every analysis row: refit with mic_to_interval(panel = ...).",
             call. = FALSE)
    ends <- vapply(panels, range, numeric(2))
    named <- vapply(unique(key), function(k) {
        row <- which(key == k)[1L]
        hit <- which(same_well(ends[1L, ], limits$panel_min[row]) &
                     same_well(ends[2L, ], limits$panel_max[row]))
        if (length(hit) != 1L)
            stop("No single supplied panel has the limits ", k, ". When plates share their lowest and highest concentration, ",
                 "name the plate of every row in `panel`.", call. = FALSE)
        names(panels)[hit]
    }, character(1))
    list(key = unname(named[key]), grids = panels[unique(named)], reconstructed = FALSE)
}

mic_fit_table <- function(model, panels = NULL, by = NULL, panel = NULL) {
    check_mic_model(model)
    labels <- diagnostic_groups(model, by)
    design <- mic_panel_keys(model, panels, panel)
    bounds <- mic_intervals(model$y)
    w <- model_frequency(model)
    eta <- model$linear.predictors
    parts <- list()
    for (p in names(design$grids)) {
        cells <- panel_cells(design$grids[[p]])
        rows <- which(design$key == p)
        index <- cell_index(bounds$left[rows], bounds$right[rows], cells)
        if (anyNA(index)) {
            bad <- rows[which(is.na(index))[1L]]
            stop(sprintf(paste("Analysis row %d (%g, %g] mg/L does not match a cell of panel %s. Plates with the same lowest and highest",
                                "concentration can differ in between: supply them in `panels` and name the plate of every row in `panel`."),
                         bad, bounds$left[bad], bounds$right[bad], p), call. = FALSE)
        }
        for (gr in unique(labels[rows])) {
            at <- labels[rows] == gr
            cell <- index[at]
            weight <- w[rows][at]
            linear <- eta[rows][at]
            observed <- vapply(seq_along(cells$lower), function(j) sum(weight[cell == j]), numeric(1))
            expected <- vapply(seq_along(cells$lower), function(j)
                sum(weight * (mic_survival(cells$lower[j], linear, model$scale, model$dist) -
                              mic_survival(cells$upper[j], linear, model$scale, model$dist))),
                numeric(1))
            parts[[length(parts) + 1L]] <- data.frame(group = gr, panel = p, reading = cells$label,
                lower = cells$lower, upper = cells$upper, observed = observed, expected = expected,
                stringsAsFactors = FALSE)
        }
    }
    table <- do.call(rbind, parts)
    rownames(table) <- NULL
    if (any(table$expected <= 0 & table$observed > 0))
        warning("A cell with observed readings has zero fitted probability.", call. = FALSE)
    table$pearson <- ifelse(table$expected > 0, (table$observed - table$expected)^2 / table$expected,
                            ifelse(table$observed > 0, Inf, 0))
    table$std_residual <- ifelse(table$expected > 0,
                                 (table$observed - table$expected) / sqrt(table$expected), NA_real_)
    pieces <- split(seq_len(nrow(table)), list(table$group, table$panel), drop = TRUE)
    summary <- do.call(rbind, lapply(pieces, function(i) data.frame(
        group = table$group[i[1L]], panel = table$panel[i[1L]], cells = length(i),
        n = sum(table$observed[i]), pearson = sum(table$pearson[i]),
        max_abs_std_residual = max(abs(table$std_residual[i]), na.rm = TRUE),
        stringsAsFactors = FALSE)))
    summary <- summary[order(summary$panel, summary$group), ]
    rownames(summary) <- NULL
    structure(list(table = table, summary = summary, panels = design$grids,
                   reconstructed_panels = design$reconstructed, dist = model$dist,
                   scale = model$scale, groups = unique(labels),
                   note = paste("Expected counts use each row's own panel and linear predictor.",
                       "The Pearson sum is descriptive: parameters were fitted on these readings",
                       "and cells pool profiles, so it has no nominal degrees of freedom.")),
              class = "mic_fit_table")
}

print.mic_fit_table <- function(x, ...) {
    t <- x$table
    plates <- length(unique(t$panel)) > 1L
    label <- function(d) trimws(paste0(ifelse(d$group == "All", "", d$group),
        if (plates) paste0(" (plate ", d$panel, ")") else "", " at ", d$reading, " mg/L"))
    # the rule by which mic_identification_report() judges the fit
    off <- identification_misfit(x, 3, 1, NULL)
    if (nrow(off)) {
        top <- utils::head(off, 3L)
        say(sprintf("The model does not reproduce the MICs in %d of %d rows: %s%s.", nrow(off), nrow(t),
            paste(sprintf("%s (%s isolates observed, %.1f expected)", label(top), format(top$observed, trim = TRUE),
                          top$expected), collapse = "; "),
            if (nrow(off) > 3L) sprintf("; and %d more, marked below", nrow(off) - 3L) else ""))
    } else say(paste("The model reproduces the MICs within the limits of this check: in no row is the number of isolates",
                     "further from the expected one than three times its square root, and none was found where fewer",
                     "than one is expected."))
    cat("Isolates observed at each MIC (mg/L), and expected by the model (", x$dist, "):\n", sep = "")
    # the flagged rows are always among those shown
    shown <- seq_len(min(nrow(t), 60L))
    if (nrow(t) > 60L) shown <- sort(utils::head(unique(c(match(rownames(off), rownames(t)), seq_len(nrow(t)))), 60L))
    show <- data.frame(group = t$group, plate = t$panel, MIC = t$reading, observed = format(t$observed, trim = TRUE),
                       expected = sprintf("%.1f", t$expected),
                       differs = ifelse(rownames(t) %in% rownames(off), "*", ""), stringsAsFactors = FALSE)
    if (!plates) show$plate <- NULL
    if (!nrow(off)) show$differs <- NULL
    print_plain(show[shown, , drop = FALSE])
    if (length(shown) < nrow(t)) say(sprintf("%d of %d rows are shown; the element table holds all.", length(shown), nrow(t)))
    if (nrow(off)) say(paste("* the difference is more than three times the square root of the expected number, or isolates",
                             "were found where fewer than one is expected."))
    if (x$reconstructed_panels)
        say(paste("The tested concentrations were taken from the MICs themselves; one that no MIC names is missing",
                  "from the table unless panels is given."))
    say("The check describes the fit and is not a test: the model was fitted to these same isolates.")
    invisible(x)
}
