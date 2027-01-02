# write_mic_report(): the report of mic_report() as one self-contained HTML file, with its figures as SVG.

html_escape <- function(x) svg_escape(x)

report_code <- function(x) {
    s <- x$settings
    q <- function(v) if (is.null(v)) "NULL" else if (is.character(v)) paste0("\"", gsub("\"", "\\\\\"", v), "\"") else format(v, scientific = FALSE)
    args <- c(sprintf("group = %s", q(s$group)), sprintf("reference = %s", q(s$reference)), sprintf("comparison = %s", q(s$comparison)),
              if (!is.null(s$antibiotic)) c(sprintf("antibiotic = %s", q(s$antibiotic)), sprintf("drug = %s", q(s$drug))),
              if (!is.null(s$laboratory)) sprintf("laboratory = %s", q(s$laboratory)),
              if (s$control) "control = controls",
              if (!is.null(s$breakpoint)) sprintf("breakpoint = %s", q(s$breakpoint)),
              if (!identical(as.integer(s$margin), 1L)) sprintf("margin = %s", q(s$margin)),
              sprintf("n_perm = %s", q(as.integer(s$n_perm))), sprintf("seed = %s", q(as.integer(s$seed))),
              if (!identical(s$conf.level, .95)) sprintf("conf.level = %s", q(s$conf.level)),
              if (!is.null(s$given$isolate)) sprintf("isolate = %s", q(s$given$isolate)),
              if (!is.null(s$given$organism)) sprintf("organism = %s", q(s$given$organism)),
              if (!is.null(s$given$title)) sprintf("title = %s", q(s$given$title)),
              if (!is.null(s$given$author)) sprintf("author = %s", q(s$given$author)),
              sprintf("date = %s", q(x$date)))
    c(paste0("report <- mic_report(mics, ", paste(args, collapse = ",\n                     "), ")"),
      sprintf("write_mic_report(report, %s)", q(report_file(x))))
}

# The name of the file: the antibiotic and the two groups, in letters that every system accepts.
report_file <- function(x) {
    v <- iconv(c(x$settings$drug, x$groups[2L], "vs", x$groups[1L]), "UTF-8", "ASCII//TRANSLIT", sub = "")
    v <- gsub("^-+|-+$", "", gsub("[^A-Za-z0-9]+", "-", v))
    paste0(paste(c("micsurv", v[nzchar(v)]), collapse = "-"), ".html")
}

report_table <- function(d, header, align = NULL, class = NULL) {
    if (is.null(d) || !nrow(d)) return("")
    if (is.null(align)) align <- ifelse(vapply(d, is.numeric, TRUE), "num", "")
    head <- paste0("<tr>", paste0("<th class=\"", align, "\">", html_escape(header), "</th>", collapse = ""), "</tr>")
    rows <- vapply(seq_len(nrow(d)), function(i) paste0("<tr>", paste0("<td class=\"", align, "\">",
        vapply(d[i, , drop = FALSE], function(v) html_escape(as.character(v)), ""), "</td>", collapse = ""), "</tr>"), "")
    paste0("<table", if (!is.null(class)) sprintf(" class=\"%s\"", class) else "", "><thead>", head, "</thead><tbody>",
           paste(rows, collapse = ""), "</tbody></table>")
}

report_figure <- function(svg, number, caption) {
    sprintf("<figure>%s<figcaption><span class=\"fig\">Figure %d.</span> %s</figcaption></figure>", svg, number, caption)
}

report_css <- function() {
    f <- system.file("report", "report.css", package = "micsurv")
    if (!nzchar(f)) stop("The style sheet of the report is missing from the installation of micsurv.", call. = FALSE)
    paste(readLines(f, encoding = "UTF-8", warn = FALSE), collapse = "\n")
}

mic_report_html <- function(x) {
    if (!inherits(x, "mic_report")) stop("x must be the result of mic_report().", call. = FALSE)
    s <- x$settings; g <- x$groups; unit <- s$unit
    e <- html_escape
    scan <- x$compare$scan
    alpha <- 1 - s$conf.level
    mg <- function(v) paste(report_mg(v), unit)
    fig <- 0L
    nextfig <- function() { fig <<- fig + 1L; fig }

    facts <- c("Compared" = sprintf("%s against %s", g[2L], g[1L]),
               "Isolates" = sprintf("%s and %s", report_count(x$n[1L]), report_count(x$n[2L])),
               "Laboratories" = if (!is.na(x$laboratory_count)) as.character(x$laboratory_count) else "not given",
               "Breakpoint" = if (!is.null(s$breakpoint)) paste("resistant above", mg(s$breakpoint)) else "not given",
               "Control strain" = if (s$control) "given" else "not given",
               "Date" = x$date)
    header <- paste0("<header class=\"cover\"><div class=\"kicker\">micsurv report</div><h1>", e(x$title), "</h1>",
        "<p class=\"subtitle\">", e(sprintf("%s (%s isolates) compared with %s (%s isolates)", g[2L], report_count(x$n[2L]), g[1L], report_count(x$n[1L]))),
        if (!is.null(x$author)) paste0("<br>", e(x$author)) else "", "</p><dl class=\"facts\">",
        paste0("<div><dt>", e(names(facts)), "</dt><dd>", e(facts), "</dd></div>", collapse = ""), "</dl></header>")

    ans <- paste0("<ol class=\"answers\">", paste0(vapply(seq_along(x$answers), function(i) {
        a <- x$answers[[i]]
        sprintf("<li class=\"%s\"><span class=\"num\">%d</span><div><h3>%s</h3><p>%s</p>%s</div></li>", if (a$flag) "flag" else "", i,
                e(a$question), e(a$answer), if (!is.null(a$detail)) sprintf("<p class=\"detail\">%s</p>", e(a$detail)) else "")
    }, ""), collapse = ""), "</ol>")
    lead <- paste0("<div class=\"lead\"><p>", e(x$conclusion), "</p></div>",
        if (x$left_out$n) paste0("<p class=\"left-out\">", e(report_left_out_sentence(x$left_out)), "</p>") else "",
        report_table(x$summary, c("", g[1L], g[2L], "p"), align = c("", "num", "num", "num"), class = "summary"))
    f1 <- report_figure(report_figure_distribution(x$distribution, g, x$n, x$cutoff, s$breakpoint, s$drug, unit), nextfig(),
        paste0(e(sprintf("Percentage of the isolates at every recorded MIC. Results such as %s are limits: the plate stopped there.",
                         paste(unique(x$distribution$label[x$distribution$left <= 0 | !is.finite(x$distribution$right)])[1L]))),
               if (scan$differ) e(sprintf(" In colour: the MIC just above %s, where the groups differ most; numbers of isolates above the bars.", mg(x$cutoff))) else ""))
    part1 <- paste0("<section class=\"overview\"><h2>Result</h2>", lead, f1, "<h2>Seven questions</h2>", ans, "</section>")

    tab <- scan$table
    labs <- !is.na(x$laboratory_count)
    scan_tab <- data.frame(paste0(">", report_mg(tab$cutoff)), report_pct(tab$above_reference), report_pct(tab$above_comparison),
                           sprintf("%+.1f", 100 * tab$difference),
                           ifelse(is.na(tab$within_reference), "\u2013", sprintf("%+.1f", 100 * (tab$within_comparison - tab$within_reference))),
                           ifelse(is.na(tab$p_adjusted), "\u2013", report_p_cell(tab$p_adjusted)),
                           report_count(tab$isolates), as.integer(tab$strata), stringsAsFactors = FALSE)[c(TRUE, TRUE, TRUE, TRUE, labs, TRUE, TRUE, labs)]
    f2 <- report_figure(report_figure_scan(tab, g, alpha, s$breakpoint, x$cutoff, unit), nextfig(),
        e(paste("At every tested concentration, the percentage of isolates with a higher MIC,",
                if (!is.na(x$laboratory_count)) sprintf("in the laboratories whose plates tell it; the p value comes from permutations of the groups within laboratories%s, and allows for the number of concentrations.", if (is.null(x$few)) ", with the laboratory as the unit" else "") else
                    "with the isolates as units; the p value comes from permutations of the groups and allows for the number of concentrations.")))
    few <- x$few
    unit_words <- if (!is.null(few)) sprintf("the isolates are the units and are compared within laboratories, because %d laboratories with both groups cannot give a p value below %s", few$laboratories, format(signif(few$lowest, 2))) else "with the laboratory as the unit"
    part2 <- paste0("<section><h2>Where do the MICs differ?</h2><p>", e(report_scan_sentence(scan)), "</p>", f2,
        report_table(scan_tab, c(paste0("MIC above (", unit, ")"), g[1L], g[2L], "difference (points)", if (!is.na(x$laboratory_count)) "the same within laboratories", "p adjusted", "isolates", if (!is.na(x$laboratory_count)) "laboratories")),
        "</section>")

    part3 <- ""
    if (!is.null(x$laboratories) && nrow(x$laboratories)) {
        l <- x$laboratories
        f3 <- report_figure(report_figure_laboratories(l, g, x$cutoff, unit), nextfig(),
            e(sprintf("Percentage of the isolates with an MIC above %s in every laboratory that holds both groups; the line joins %s and %s. On the right the numbers of isolates.",
                      mg(x$cutoff), g[1L], g[2L])))
        part3 <- paste0("<section><h2>Is it one laboratory?</h2><p>", e(x$answers[[6L]]$laboratories), "</p>", f3, "</section>")
    }

    part5 <- if (!is.null(x$model)) {
        t <- x$model$table
        f5 <- report_figure(report_figure_ratio(if (isTRUE(t$ratio_withheld)) t$ratio_as_fitted else t$ratio,
                                                if (isTRUE(t$ratio_withheld)) t$conf.low_as_fitted else t$conf.low,
                                                if (isTRUE(t$ratio_withheld)) t$conf.high_as_fitted else t$conf.high,
                                                t$bound_low, t$bound_high, isTRUE(t$ratio_withheld), g), nextfig(),
            e(paste("Ratio of the MICs of the two groups from a survival (accelerated failure time) model with a log-logistic distribution,",
                    if (!is.na(x$laboratory_count)) "with the laboratory held equal; the interval is cluster-robust (CR2) with the laboratory as the unit." else "with a model-based interval.",
                    "The grey bar is the range of the ratio of the two MIC50 that the MICs themselves allow, without any model; the shaded band marks one twofold dilution either way.")))
        paste0("<section><h2>By how many dilutions?</h2><p>", e(paste0(t$sentence, if (is.finite(t$ratio) && !isTRUE(t$ratio_withheld)) report_few_interval(x$few))), "</p>",
               if (isTRUE(t$ratio_withheld)) paste0("<p>", e(t$reason), "</p>") else "", f5, "</section>")
    } else paste0("<section><h2>By how many dilutions?</h2><p>", e(paste("The model could not be fitted:", x$model_error)), "</p></section>")

    part4 <- ""
    if (!is.null(x$years)) {
        y <- x$years
        f4 <- report_figure(report_figure_years(y, x$cutoff, s$breakpoint, g, unit, s$in_time), nextfig(),
            e(sprintf(if (s$in_time) "Every period in the data: the percentage of isolates with an MIC above %s, with a 95%% Wilson interval, among the isolates whose plates tell it%s. The two periods compared are shaded."
                      else "Every group in the data: the percentage of isolates with an MIC above %s, with a 95%% Wilson interval, among the isolates whose plates tell it%s. The two groups compared are shaded.",
                      mg(x$cutoff), if (!is.null(s$breakpoint)) ", and the percentage resistant" else "")))
        st <- if (!is.null(x$series)) {
            t <- x$series$table
            data.frame(as.character(t$period), as.character(t$previous), ifelse(is.na(t$cutoff), "\u2013", paste0(">", report_mg(t$cutoff))),
                       ifelse(is.na(t$above_previous), "\u2013", report_pct(t$above_previous)), ifelse(is.na(t$above_period), "\u2013", report_pct(t$above_period)),
                       ifelse(is.na(t$p_value), "\u2013", report_p_cell(t$p_value)),
                       ifelse(is.na(t$differ), "not compared", ifelse(t$differ, ifelse(is.na(t$status), "change", t$status), "no change")), stringsAsFactors = FALSE)
        }
        part4 <- paste0("<section>", if (s$in_time) paste0("<h2>Did it last?</h2><p>", e(x$answers[[7L]]$answer), "</p>") else "<h2>All groups in the data</h2>", f4,
            if (!is.null(x$series)) paste0("<p>", e(paste(x$series$sentence, collapse = " ")), "</p>",
                report_table(st, c("period", "against", "MIC above", "before", "now", "p", "change"))),
            if (!is.null(x$series_error)) paste0("<p class=\"note\">The series scan was not run: ", e(x$series_error), "</p>"), "</section>")
    }

    other <- ""
    o <- x$compare$others
    if (!is.null(o) && nrow(o)) {
        od <- data.frame(o$antibiotic, report_count(o$n_reference), report_count(o$n_comparison), report_p_cell(o$p_value),
                         ifelse(o$differ, o$direction, "no change"), ifelse(is.na(o$shift_excluded), "\u2013", ifelse(o$shift_excluded, "yes", "no")),
                         stringsAsFactors = FALSE)
        other <- paste0("<section><h2>Other antibiotics in the data</h2><p>A shift of the test would often move the MICs of other antibiotics too.</p>",
                        report_table(od, c("antibiotic", g[1L], g[2L], "p", "change", "shift of one dilution ruled out")), "</section>")
    }
    control <- ""
    if (!is.null(x$compare$control)) {
        k <- x$compare$control
        control <- paste0("<section><h2>Control strain</h2><p>", e(sprintf("%d results in %s and %d in %s.", k$n_reference, g[1L], k$n_comparison, g[2L])), " ",
            if (x$control_left) e(sprintf("%s results without a group are not counted. ", report_count(x$control_left))) else "",
                          e(paste(grep("control strain", x$compare$sentence, value = TRUE), collapse = " ")), "</p></section>")
    }

    checks <- paste0("<section><h2>The data</h2>", report_table(x$checks$table, c("", g[1L], g[2L]), align = c("", "num", "num")),
        if (length(x$checks$notes)) paste0("<ul class=\"notes\">", paste0("<li>", e(x$checks$notes), "</li>", collapse = ""), "</ul>") else "", "</section>")

    pl <- x$plates
    plates <- if (!is.null(pl)) paste0("<section><h2>The plates</h2>",
        report_table(data.frame(pl$group, report_count(pl$isolates), report_count(pl$below), report_count(pl$inside), report_count(pl$above), pl$ranges,
                                stringsAsFactors = FALSE),
                     c("group", "isolates", "at or below the lowest concentration", "inside the tested range", "above the highest", "tested ranges")),
        if (!is.null(x$plates_shared)) paste0("<p>", e(x$plates_shared), "</p>") else "",
        "</section>") else ""

    # what the report already says in its place is not repeated
    rest <- grep("^(Left out because|At the breakpoint of|No results of a control strain|No laboratory is given)", x$compare$sentence[-1L], value = TRUE, invert = TRUE)
    methods <- paste0("<section class=\"methods\"><h2>How this report was made</h2>",
        "<p>Every MIC is used as the interval between two tested concentrations: 4 mg/L stands for any value above 2 and up to 4 mg/L, ",
        "\u22640.25 mg/L for any value up to 0.25 mg/L and &gt;4 mg/L for any value above 4 mg/L. At every tested concentration the percentages of isolates with a higher MIC ",
        "are compared", if (!is.na(x$laboratory_count)) paste0(" within laboratories and combined over them (Mantel-Haenszel statistic)", if (is.null(few)) ", " else "; ", e(unit_words)) else "",
        e(sprintf("; one p value from %s permutations allows for the number of concentrations. The difference is also compared with a shift of every MIC by %s, about the variation of repeated tests of one strain. ",
                  report_count(s$n_perm), if (s$margin == 1L) "one twofold dilution" else paste(s$margin, "twofold dilutions"))),
        "The ratio of the MICs comes from a survival (accelerated failure time) model and is reported only where the plates measured both MIC50. MIC50 and MIC90 are read from the MICs without a model.</p>",
        if (length(rest)) paste0("<ul class=\"notes\">", paste0("<li>", e(rest), "</li>", collapse = ""), "</ul>") else "",
        "<h3>To repeat this report in R</h3><pre><code>", e(paste(c("library(micsurv)", "# mics <- read_mic_table(...)   # the MICs, read as in the manual",
                                                                if (s$control) "# controls <- read_mic_table(...)   # results of the control strain",
                                                                report_code(x)), collapse = "\n")), "</code></pre>",
        "<p class=\"small\">", e(sprintf("micsurv %s, %s. Seed %s, %s permutations, confidence level %s. Data fingerprint (MD5 of the MICs compared): %s.",
                                       x$version, x$r_version, s$seed, report_count(s$n_perm), s$conf.level, x$fingerprint)), "</p></section>")

    paste0("<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">",
           "<meta name=\"generator\" content=\"micsurv ", e(x$version), "\"><title>", e(x$title), "</title><style>\n", report_css(), "\n</style></head><body><main>",
           header, part1, part2, part3, part5, part4, other, control, checks, plates, methods,
           "<footer>", e(sprintf("micsurv %s. The same report is written by write_mic_report() in R and by the micsurv app.", x$version)), "</footer>",
           "</main></body></html>\n")
}

write_mic_report <- function(x, file = NULL) {
    html <- mic_report_html(x)
    if (is.null(file)) file <- report_file(x)
    con <- file(file, open = "wb")
    on.exit(close(con))
    writeBin(charToRaw(enc2utf8(html)), con)
    invisible(normalizePath(file))
}
