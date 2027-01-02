# Figures of the HTML report, written as SVG text. The report draws its own figures, so that it looks the same
# whether it is written by the package or by the app, on any operating system, and needs no graphics device.

report_ink <- "#1a1a1a"
report_grey <- c(dark = "#4d4d4d", mid = "#8c8c8c", light = "#bdbdbd", faint = "#e6e6e6")
report_accent <- "#3f6fa8"
report_font <- "Arial, 'Liberation Sans', 'Helvetica Neue', Helvetica, sans-serif"

svg_escape <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub("\"", "&quot;", x, fixed = TRUE)
}

svg_num <- function(x) {
    x <- round(x, 2)
    out <- formatC(x, format = "f", digits = 2)
    out <- sub("0+$", "", out)
    sub("[.]$", "", out)
}

svg_text <- function(x, y, label, size = 12, anchor = "start", weight = "normal", fill = report_ink, rotate = NULL,
                     baseline = NULL, style = NULL) {
    sprintf("<text x=\"%s\" y=\"%s\" font-size=\"%s\" text-anchor=\"%s\"%s%s%s%s fill=\"%s\">%s</text>",
            svg_num(x), svg_num(y), size, anchor,
            if (weight != "normal") sprintf(" font-weight=\"%s\"", weight) else "",
            if (!is.null(rotate)) sprintf(" transform=\"rotate(%s %s %s)\"", rotate, svg_num(x), svg_num(y)) else "",
            if (!is.null(baseline)) sprintf(" dominant-baseline=\"%s\"", baseline) else "",
            if (!is.null(style)) sprintf(" font-style=\"%s\"", style) else "",
            fill, svg_escape(label))
}

svg_line <- function(x1, y1, x2, y2, stroke = report_ink, width = 1, dash = NULL) {
    sprintf("<line x1=\"%s\" y1=\"%s\" x2=\"%s\" y2=\"%s\" stroke=\"%s\" stroke-width=\"%s\"%s/>",
            svg_num(x1), svg_num(y1), svg_num(x2), svg_num(y2), stroke, width,
            if (!is.null(dash)) sprintf(" stroke-dasharray=\"%s\"", dash) else "")
}

svg_rect <- function(x, y, w, h, fill, stroke = "none", title = NULL) {
    sprintf("<rect x=\"%s\" y=\"%s\" width=\"%s\" height=\"%s\" fill=\"%s\" stroke=\"%s\">%s</rect>",
            svg_num(x), svg_num(y), svg_num(max(w, 0)), svg_num(max(h, 0)), fill, stroke,
            if (!is.null(title)) paste0("<title>", svg_escape(title), "</title>") else "")
}

svg_circle <- function(x, y, r, fill, stroke = "none", width = 1, title = NULL) {
    sprintf("<circle cx=\"%s\" cy=\"%s\" r=\"%s\" fill=\"%s\" stroke=\"%s\" stroke-width=\"%s\">%s</circle>",
            svg_num(x), svg_num(y), r, fill, stroke, width,
            if (!is.null(title)) paste0("<title>", svg_escape(title), "</title>") else "")
}

svg_path <- function(x, y, stroke = report_ink, width = 1.5, dash = NULL) {
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 2L) return(character())
    d <- paste0(c("M", rep("L", sum(ok) - 1L)), svg_num(x[ok]), ",", svg_num(y[ok]), collapse = " ")
    sprintf("<path d=\"%s\" fill=\"none\" stroke=\"%s\" stroke-width=\"%s\" stroke-linejoin=\"round\"%s/>", d, stroke, width,
            if (!is.null(dash)) sprintf(" stroke-dasharray=\"%s\"", dash) else "")
}

svg_document <- function(width, height, body, label) {
    paste0(sprintf(paste0("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 %s %s\" width=\"100%%\" role=\"img\" ",
                          "aria-label=\"%s\" font-family=\"%s\">"), width, height, svg_escape(label), report_font),
           paste(unlist(body), collapse = "\n"), "</svg>")
}

# Rounded ticks for an axis from 0 to top.
svg_ticks <- function(top, n = 5L) {
    if (!is.finite(top) || top <= 0) return(c(0, 1))
    pretty(c(0, top), n = n)
}

# Readable label of an MIC interval, as the plate recorded it.
report_label <- function(left, right) {
    num <- function(v) format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
    ifelse(left <= 0, paste0("\u2264", num(right)), ifelse(!is.finite(right), paste0(">", num(left)), num(right)))
}

# Figure 1: the MICs of the two groups, as percentages of the isolates at every recorded result.
report_figure_distribution <- function(dist, groups, n, cutoff = NA_real_, breakpoint = NULL, drug = NULL, unit = "mg/L") {
    W <- 860; H <- 430; left <- 78; right <- 24; top <- 70; bottom <- 74
    pw <- W - left - right; ph <- H - top - bottom
    k <- nrow(dist)
    pct <- 100 * cbind(dist$n_reference / max(n[1L], 1), dist$n_comparison / max(n[2L], 1))
    ticks <- svg_ticks(max(pct, 1))
    ymax <- max(ticks)
    y <- function(v) top + ph * (1 - v / ymax)
    slot <- pw / k; bw <- min(slot * .38, 46)
    fill_ref <- report_grey[["light"]]; fill_cmp <- report_grey[["dark"]]
    out <- list()
    for (t in ticks) out[[length(out) + 1L]] <- c(svg_line(left - 6, y(t), left, y(t), report_ink, 1),
                                                   svg_text(left - 10, y(t) + 4, svg_num(t), 12, "end"))
    if (length(ticks) > 1L) for (t in ticks[-1L]) out[[length(out) + 1L]] <- svg_line(left, y(t), W - right, y(t), report_grey[["faint"]], 1)
    hit <- is.finite(cutoff) & dist$left == cutoff
    for (i in seq_len(k)) {
        x0 <- left + slot * (i - 1) + slot / 2
        cmp_fill <- if (hit[i]) report_accent else fill_cmp
        out[[length(out) + 1L]] <- c(
            svg_rect(x0 - bw, y(pct[i, 1L]), bw - 1, y(0) - y(pct[i, 1L]), fill_ref,
                     title = sprintf("%s, %s mg/L: %s isolates (%.1f%%)", groups[1L], dist$label[i], dist$n_reference[i], pct[i, 1L])),
            svg_rect(x0 + 1, y(pct[i, 2L]), bw - 1, y(0) - y(pct[i, 2L]), cmp_fill,
                     title = sprintf("%s, %s mg/L: %s isolates (%.1f%%)", groups[2L], dist$label[i], dist$n_comparison[i], pct[i, 2L])),
            svg_line(x0, y(0), x0, y(0) + 5, report_ink, 1),
            svg_text(x0, y(0) + 22, dist$label[i], 13, "middle"))
        if (hit[i]) out[[length(out) + 1L]] <- c(
            svg_text(x0 - bw / 2, y(pct[i, 1L]) - 7, report_count(dist$n_reference[i]), 12, "middle"),
            svg_text(x0 + bw / 2, y(pct[i, 2L]) - 7, report_count(dist$n_comparison[i]), 12, "middle", fill = report_accent))
    }
    if (!is.null(breakpoint) && is.finite(breakpoint)) {
        # the breakpoint lies between the last result at or below it and the first one above it
        below <- which(dist$right <= breakpoint & is.finite(dist$right))
        at <- if (length(below)) max(below) else 0L
        if (at < k) {
            xb <- left + slot * at
            out[[length(out) + 1L]] <- c(svg_line(xb, top - 18, xb, y(0), report_ink, 1.3, "5 4"),
                                         svg_text(xb - 6, top - 6, "breakpoint", 12, "end"),
                                         svg_text(xb + 6, top + 12, "resistant", 12, "start"))
        }
    }
    out[[length(out) + 1L]] <- c(svg_line(left, top - 4, left, y(0), report_ink, 1), svg_line(left, y(0), W - right, y(0), report_ink, 1),
        svg_text(22, top + ph / 2, "Isolates (%)", 13, "middle", rotate = -90),
        svg_text(left + pw / 2, H - 18, sprintf("MIC%s (%s)", if (!is.null(drug)) paste(" of", drug) else "", unit), 13, "middle"),
        svg_rect(left + 4, 14, 14, 14, fill_ref), svg_text(left + 24, 26, sprintf("%s (%s isolates)", groups[1L], report_count(n[1L])), 13),
        svg_rect(left + 4, 36, 14, 14, fill_cmp), svg_text(left + 24, 48, sprintf("%s (%s isolates)", groups[2L], report_count(n[2L])), 13))
    svg_document(W, H, out, "MICs of the two groups")
}

# Figure 2: the percentage of isolates with an MIC above every tested concentration, as in the table below it.
report_figure_scan <- function(tab, groups, alpha, breakpoint = NULL, cutoff = NA_real_, unit = "mg/L") {
    W <- 860; H <- 360; left <- 78; right <- 30; top <- 50; bottom <- 64
    pw <- W - left - right; ph <- H - top - bottom
    k <- nrow(tab)
    a <- 100 * tab$above_reference; b <- 100 * tab$above_comparison
    y <- function(v) top + ph * (1 - v / 100)
    x <- function(i) left + pw * (i - .5) / k
    out <- list()
    for (t in seq(0, 100, 20)) out[[length(out) + 1L]] <- c(svg_line(left, y(t), W - right, y(t), if (t) report_grey[["faint"]] else report_ink, 1),
                                                             svg_text(left - 10, y(t) + 4, t, 12, "end"))
    sig <- !is.na(tab$p_adjusted) & tab$p_adjusted < alpha
    for (i in which(sig)) out[[length(out) + 1L]] <- svg_rect(x(i) - pw / k / 2 + 4, top, pw / k - 8, ph, "#eef3f9")
    if (!is.null(breakpoint) && any(tab$cutoff == breakpoint)) {
        i <- which(tab$cutoff == breakpoint)
        out[[length(out) + 1L]] <- c(svg_line(x(i), top - 12, x(i), y(0), report_ink, 1.2, "5 4"), svg_text(x(i) + 6, top - 2, "breakpoint", 12))
    }
    out[[length(out) + 1L]] <- c(svg_path(x(seq_len(k)), y(a), report_grey[["light"]], 2.2), svg_path(x(seq_len(k)), y(b), report_grey[["dark"]], 2.2))
    for (i in seq_len(k)) {
        col <- if (sig[i]) report_accent else report_grey[["dark"]]
        p <- if (is.na(tab$p_adjusted[i])) "not compared" else report_p(tab$p_adjusted[i])
        out[[length(out) + 1L]] <- c(
            svg_circle(x(i), y(a[i]), 5, "#ffffff", report_grey[["mid"]], 2, sprintf("%s: %.1f%% above %s mg/L", groups[1L], a[i], svg_num(tab$cutoff[i]))),
            svg_circle(x(i), y(b[i]), 5, col, col, 1, sprintf("%s: %.1f%% above %s mg/L", groups[2L], b[i], svg_num(tab$cutoff[i]))),
            svg_text(x(i), y(0) + 20, paste0(">", svg_num(tab$cutoff[i])), 13, "middle"),
            svg_text(x(i), y(0) + 37, p, 11, "middle", fill = if (sig[i]) report_accent else report_grey[["mid"]]))
    }
    out[[length(out) + 1L]] <- c(svg_text(22, top + ph / 2, "Isolates above (%)", 13, "middle", rotate = -90),
        svg_text(left + pw / 2, H - 6, sprintf("MIC above the tested concentration (%s), with the p value adjusted for all concentrations", unit), 12, "middle",
                 fill = report_grey[["dark"]]),
        svg_circle(left + 11, 21, 5, "#ffffff", report_grey[["mid"]], 2), svg_text(left + 24, 25, groups[1L], 13),
        svg_circle(left + 151, 21, 5, report_grey[["dark"]], report_grey[["dark"]]), svg_text(left + 164, 25, groups[2L], 13),
        svg_rect(left + 292, 13, 16, 16, "#eef3f9"), svg_text(left + 315, 25, "difference shown", 13))
    svg_document(W, H, out, "Percentage of isolates above every tested concentration")
}

# Figure 3: the percentage above one concentration in every laboratory, in both groups.
report_figure_laboratories <- function(labs, groups, cutoff, unit = "mg/L") {
    labs <- labs[order(labs$change, labs$laboratory), , drop = FALSE]
    k <- nrow(labs)
    row <- if (k > 40L) 13 else 18
    W <- 860; left <- 250; right <- 120; top <- 56; bottom <- 50
    H <- top + bottom + row * k
    pw <- W - left - right
    x <- function(v) left + pw * v / 100
    out <- list()
    for (t in seq(0, 100, 20)) out[[length(out) + 1L]] <- c(svg_line(x(t), top - 6, x(t), H - bottom + 4, report_grey[["faint"]], 1),
                                                             svg_text(x(t), H - bottom + 22, t, 12, "middle"))
    size <- if (k > 40L) 10 else 12
    for (i in seq_len(k)) {
        yy <- top + row * (i - .5)
        a <- 100 * labs$reference[i]; b <- 100 * labs$comparison[i]
        col <- if (labs$change[i] > 0) report_accent else if (labs$change[i] < 0) report_grey[["dark"]] else report_grey[["mid"]]
        out[[length(out) + 1L]] <- c(
            svg_text(left - 12, yy + 4, report_trim(labs$laboratory[i], 34), size, "end"),
            svg_line(x(a), yy, x(b), yy, col, 2),
            svg_circle(x(a), yy, if (k > 40L) 3.2 else 4.2, "#ffffff", report_grey[["mid"]], 1.6,
                       sprintf("%s, %s: %.1f%% of %d", labs$laboratory[i], groups[1L], a, labs$n_reference[i])),
            svg_circle(x(b), yy, if (k > 40L) 3.2 else 4.2, col, col, 1,
                       sprintf("%s, %s: %.1f%% of %d", labs$laboratory[i], groups[2L], b, labs$n_comparison[i])),
            svg_text(W - right + 12, yy + 4, sprintf("%d / %d", labs$n_reference[i], labs$n_comparison[i]), size - 1, fill = report_grey[["mid"]]))
    }
    out[[length(out) + 1L]] <- c(
        svg_text(left + pw / 2, H - 12, sprintf("Isolates with an MIC above %s %s (%%)", svg_num(cutoff), unit), 13, "middle"),
        svg_text(W - right + 12, top - 14, "isolates", 11, fill = report_grey[["mid"]]),
        svg_circle(left + 6, 22, 5, "#ffffff", report_grey[["mid"]], 2), svg_text(left + 18, 26, groups[1L], 13),
        svg_circle(left + 136, 22, 5, report_accent, report_accent), svg_text(left + 148, 26, paste(groups[2L], "higher"), 13),
        svg_circle(left + 296, 22, 5, report_grey[["dark"]], report_grey[["dark"]]), svg_text(left + 308, 26, paste(groups[2L], "lower or equal"), 13))
    svg_document(W, H, out, "Percentage above the concentration in every laboratory")
}

# Figure 4: every period, the percentage above the concentration and the percentage resistant.
report_figure_years <- function(years, cutoff, breakpoint = NULL, chosen = character(), unit = "mg/L", joined = TRUE) {
    W <- 860; H <- 340; left <- 78; right <- 30; top <- 50; bottom <- 56
    pw <- W - left - right; ph <- H - top - bottom
    k <- nrow(years)
    y <- function(v) top + ph * (1 - v / 100)
    x <- function(i) left + pw * (i - .5) / k
    out <- list()
    for (t in seq(0, 100, 20)) out[[length(out) + 1L]] <- c(svg_line(left, y(t), W - right, y(t), if (t) report_grey[["faint"]] else report_ink, 1),
                                                             svg_text(left - 10, y(t) + 4, t, 12, "end"))
    for (i in which(years$period %in% chosen)) out[[length(out) + 1L]] <- svg_rect(x(i) - pw / k / 2 + 6, top, pw / k - 12, ph, "#f2f2f2")
    a <- 100 * years$above
    if (joined) out[[length(out) + 1L]] <- svg_path(x(seq_len(k)), y(a), report_accent, 2.4)
    if (joined && !is.null(years$resistant) && any(is.finite(years$resistant)))
        out[[length(out) + 1L]] <- svg_path(x(seq_len(k)), y(100 * years$resistant), report_grey[["dark"]], 2, "6 4")
    for (i in seq_len(k)) {
        out[[length(out) + 1L]] <- c(
            svg_line(x(i), y(100 * years$low[i]), x(i), y(100 * years$high[i]), report_accent, 1.2),
            svg_circle(x(i), y(a[i]), 5, report_accent, report_accent, 1,
                       sprintf("%s: %.1f%% above %s mg/L (%d isolates)", years$period[i], a[i], svg_num(cutoff), years$isolates[i])),
            svg_text(x(i), y(0) + 20, years$period[i], 13, "middle", weight = if (years$period[i] %in% chosen) "bold" else "normal"),
            svg_text(x(i), y(0) + 37, report_count(years$isolates[i]), 11, "middle", fill = report_grey[["mid"]]))
        if (!is.null(years$resistant) && is.finite(years$resistant[i]))
            out[[length(out) + 1L]] <- svg_circle(x(i), y(100 * years$resistant[i]), 3.5, "#ffffff", report_grey[["dark"]], 1.6,
                                                  sprintf("%s: %.1f%% resistant", years$period[i], 100 * years$resistant[i]))
    }
    out[[length(out) + 1L]] <- c(svg_text(22, top + ph / 2, "Isolates (%)", 13, "middle", rotate = -90),
        svg_line(left + 4, 21, left + 30, 21, report_accent, 2.4), svg_text(left + 38, 25, sprintf("MIC above %s %s (95%% CI)", svg_num(cutoff), unit), 13),
        if (!is.null(years$resistant) && any(is.finite(years$resistant))) c(
            svg_line(left + 300, 21, left + 326, 21, report_grey[["dark"]], 2, "6 4"),
            svg_text(left + 334, 25, sprintf("resistant (MIC above %s %s)", svg_num(breakpoint), unit), 13)))
    svg_document(W, H, out, if (joined) "Every period" else "Every group")
}

# Figure 5: the ratio of the MICs on a log2 scale, with the range that the MICs alone allow.
report_figure_ratio <- function(ratio, low, high, bound_low, bound_high, withheld, groups) {
    W <- 860; H <- 170; left <- 60; right <- 60; top <- 46
    vals <- log2(c(ratio, low, high, bound_low, bound_high, 1 / 8, 8))
    vals <- vals[is.finite(vals)]
    lim <- max(3, ceiling(max(abs(vals))))
    lim <- min(lim, 10)
    x <- function(v) left + (W - left - right) * (pmin(pmax(log2(v), -lim), lim) + lim) / (2 * lim)
    yy <- top + 46
    out <- list(svg_rect(x(.5), top + 10, x(2) - x(.5), 72, "#f4f4f4"),
                svg_text(x(1), top + 2, "within one dilution", 11, "middle", fill = report_grey[["mid"]]))
    # labels beside the bars, or over and under them where the bars reach the end of the axis
    edge <- function(v) x(v) > W - right - 90
    for (t in seq(-lim, lim, by = if (lim > 6) 2 else 1)) {
        v <- 2^t
        out[[length(out) + 1L]] <- c(svg_line(x(v), top + 84, x(v), top + 90, report_ink, 1),
                                     svg_text(x(v), top + 106, if (t < 0) paste0("1/", 2^-t) else svg_num(v), 12, "middle"))
    }
    out[[length(out) + 1L]] <- c(svg_line(x(2^-lim), top + 84, x(2^lim), top + 84, report_ink, 1), svg_line(x(1), top + 10, x(1), top + 84, report_ink, 1, "3 3"))
    if (is.finite(bound_low) || is.finite(bound_high)) {
        bl <- if (is.finite(bound_low) && bound_low > 0) bound_low else 2^-lim
        bh <- if (is.finite(bound_high)) bound_high else 2^lim
        out[[length(out) + 1L]] <- c(svg_rect(x(bl), yy - 24, x(bh) - x(bl), 10, report_grey[["light"]],
                                              title = "range of the ratio of the two MIC50 that the MICs alone allow"),
                                     svg_text(if (edge(bh)) x(bh) else x(bh) + 8, if (edge(bh)) yy - 28 else yy - 15, "MICs alone", 11, if (edge(bh)) "end" else "start", fill = report_grey[["dark"]]))
    }
    if (is.finite(ratio)) {
        col <- if (withheld) report_grey[["mid"]] else report_accent
        end <- if (is.finite(high)) high else ratio
        if (is.finite(low) && is.finite(high)) out[[length(out) + 1L]] <- svg_line(x(low), yy + 8, x(high), yy + 8, col, 2.4)
        out[[length(out) + 1L]] <- c(svg_circle(x(ratio), yy + 8, 6, if (withheld) "#ffffff" else col, col, 2),
                                     svg_text(x(end) + if (edge(end)) 0 else 10, yy + if (edge(end)) 28 else 12,
                                              if (withheld) "model, for the record only" else "model (95% CI)", 11, if (edge(end)) "end" else "start", fill = col))
    }
    out[[length(out) + 1L]] <- c(svg_text(left, 16, sprintf("How many times higher are the MICs of %s than those of %s?", groups[2L], groups[1L]), 13,
                                          weight = "bold"))
    svg_document(W, H + 14, out, "Ratio of the MICs")
}
