# Audit the same eligible cohort, including the complete laboratory dictionary.
panel_inputs <- function(report) {
    if (!inherits(report, "mic_contrast_report") || is.null(report$design))
        stop("Supply a mic_contrast_report from micsurv 0.4.10 or later.")
    d <- report$analysis_data
    z <- report$design
    p <- as.character(d[[z$panel]])
    w <- report$comparison$frequency
    if (!identical(d$.mic_row, report$analysis_rows) || !nrow(d) ||
        length(w) != nrow(d) || any(!is.finite(w) | w <= 0 | w != floor(w)) ||
        length(p) != nrow(d) || any(!p %in% names(z$panels)))
        stop("The report cohort, frequencies or panels are inconsistent.")
    b <- d$bounds
    if (!is.data.frame(b) || anyNA(b$left) || anyNA(b$right) ||
        any(b$left < 0 | b$left >= b$right) || !identical(attr(b,"scale"),"raw"))
        stop("Expected valid (left, right] bounds in mg/L.")
    list(data=d, id=p, grids=z$panels[unique(p)], w=w, z=z, b=b)
}

# Numeric grouping codes prevent collisions between dotted factor levels.
panel_blocks <- function(columns, n) {
    if (!length(columns)) return(list(seq_len(n)))
    codes <- lapply(columns, function(z) match(z, unique(z)))
    split(seq_len(n), do.call(paste, c(unname(codes), list(sep="/"))))
}

mic_common_grid <- function(report) {
    q <- panel_inputs(report)
    grid <- sort(Reduce(intersect, unname(q$grids)))
    if (!length(grid)) stop("No shared concentration. Retain the original intervals.")
    b <- q$b
    lower <- c(0, grid)[1L + findInterval(b$left, grid)]
    upper <- c(grid, Inf)[1L + findInterval(b$right, grid, left.open=TRUE)]
    audit <- data.frame(row=q$data$.mic_row, panel=q$id, n=q$w, left=b$left,
                        right=b$right, shared_left=lower, shared_right=upper,
                        widened=lower < b$left | upper > b$right)
    out <- q$data[unique(c(".mic_row", q$z$predictors, q$z$count, q$z$cluster))]
    b$left <- lower
    b$right <- upper
    b$panel_min <- min(grid)
    b$panel_max <- max(grid)
    # A limit in the original file can span multiple retained dilutions.
    # Preserve the endpoints even when no ordinary reading can encode them.
    b$raw <- paste0("(", lower, ",", upper, "]")
    b$censoring <- ifelse(lower == 0, "left",
                          ifelse(is.infinite(upper), "right", "interval"))
    all_open <- lower == 0 & is.infinite(upper)
    if (any(all_open))
        stop("Coarsening would erase all information at source row(s): ",
             paste(audit$row[all_open],collapse=", "))
    out$bounds <- b
    structure(list(grid=grid, data=out, audit=audit, widened=sum(q$w[audit$widened]),
                   group=if (length(q$z$different)==1L) q$z$different, panels=q$grids),
              class=c("mic_common_grid","list"))
}

print.mic_common_grid <- function(x, ...) {
    a <- x$audit
    total <- sum(a$n)
    k <- length(x$panels)
    same <- length(unique(unname(x$panels)))==1L
    one <- length(x$grid)==1L
    if (one && !same) pw_say("The ",k," plates have only one concentration in common, ",pw_number(x$grid)," mg/L.")
    else pw_say(shared_sentence(x$panels,x$grid))
    if (x$widened>0) pw_say("Recoded to ",if (one) "it" else "these concentrations",", ",pw_number(x$widened)," of ",
        pw_isolates(total)," (",pw_percent(100*x$widened/total),") lose detail: a range of MICs replaces the ",
        "MIC that the laboratory reported.")
    else pw_say("No isolate loses detail when recoded to ",if (one) "it." else "them.")
    if (one) pw_say("Warning: with one concentration an isolate can only be at or below ",pw_number(x$grid),
        " mg/L or above it. A change of MICs that does not cross ",pw_number(x$grid),
        " mg/L can no longer be seen, and MIC50 and MIC90 are only <=",pw_number(x$grid)," or >",
        pw_number(x$grid),".")
    cat("\n")
    # Isolates of each group at the recoded MICs, lowest first
    label <- pw_mic(a$shared_left,a$shared_right,seen=a$shared_left>0 & is.finite(a$shared_right) &
        match(a$shared_right,x$grid)==match(a$shared_left,x$grid)+1L)
    rows <- unique(label[order(a$shared_left,a$shared_right)])
    g <- if (is.null(x$group)) rep("isolates",nrow(a)) else mdc_display(x$data[[x$group]])
    groups <- if (!is.null(x$group) && is.factor(x$data[[x$group]]))
        intersect(levels(x$data[[x$group]]),g) else as.character(mdc_display(sort(unique(
            if (is.null(x$group)) g else x$data[[x$group]]))))
    columns <- lapply(groups,function(v) {
        n <- sum(a$n[g==v])
        c(vapply(rows,function(r) pw_share(sum(a$n[g==v & label==r]),n),character(1)),
          pw_number(n),pw_share(sum(a$n[g==v & a$widened]),n))
    })
    pw_table(pw_columns(stats::setNames(c(list(c(rows,"all","lose detail")),columns),c("MIC (mg/L)",groups))),...)
    invisible(x)
}
