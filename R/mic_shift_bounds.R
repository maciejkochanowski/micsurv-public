# One bounded-difference event for both signed directions of all K pairs.
shift_projection <- function(a,b,lo,hi,unit_variance,conf.level,extra=0L,inference="hoeffding") {
    pairs <- expand.grid(reference=a, comparison=b, KEEP.OUT.ATTRS=FALSE)
    pairs$ratio <- pairs$comparison / pairs$reference
    pairs$lower <- as.numeric(lo)
    pairs$upper <- as.numeric(hi)
    margin <- sqrt(0.5 * unit_variance * log(2*(nrow(pairs)+extra)/(1-conf.level)))
    if (inference=="pinelis")
        margin <- pinelis_margin(unit_variance,(1-conf.level)/(2*(nrow(pairs)+extra)))
    pairs$conf.low <- pmax(-1,pairs$lower-margin)
    pairs$conf.high <- pmin(1,pairs$upper+margin)
    low <- max(c(0,pairs$ratio[pairs$conf.low>0]))
    high <- min(c(Inf,pairs$ratio[pairs$conf.high<0]))
    pairs$binding <- (pairs$conf.low>0 & pairs$ratio==low) |
                     (pairs$conf.high<0 & pairs$ratio==high)
    list(pairs=pairs, shared=pairs[pairs$reference==pairs$comparison,,drop=FALSE],
         lower=low, upper=high, empty=low>=high, margin=margin)
}

mic_shift_bounds <- function(report, conf.level=.95, intervals=FALSE,
                             inference=c("hoeffding","pinelis")) {
    inference <- match.arg(inference)
    check_conf_level(conf.level)
    q <- panel_inputs(report)
    group <- q$z$different
    if (length(group)!=1L)
        stop("The profiles must differ in one group column.")
    raw <- report$comparison$profiles[[group]]
    arm <- match(q$data[[group]],raw)
    levels <- mdc_display(raw)
    if (anyNA(arm)) stop("mic_shift_bounds() compares two groups, but the report also holds isolates with ",group," ",
        paste(setdiff(mdc_display(sort(unique(q$data[[group]]))),levels),collapse=", "),
        ". Import only the isolates of ",paste(levels,collapse=" and "),".")
    if (length(unique(arm)) != 2L)
        stop("mic_shift_bounds() compares two groups; the report holds isolates of one only.")
    others <- setdiff(q$z$predictors,group)
    groups <- panel_blocks(as.list(q$data[others]), nrow(q$data))
    stratum <- integer(length(arm))
    for (s in seq_along(groups)) stratum[groups[[s]]] <- s
    counts <- vapply(1:2, function(j) vapply(groups, function(i)
        sum(q$w[i][arm[i]==j]),numeric(1)),numeric(length(groups)))
    counts <- matrix(counts,ncol=2L)
    if (any(counts==0)) stop("Both groups must occur in every adjustment stratum.")
    target <- rowSums(counts)/sum(counts)
    weights <- target[stratum] * q$w / counts[cbind(stratum,arm)]
    if (is.null(q$z$cluster)) {
        # A frequency cell represents w separate independent observations.
        variance <- sum(weights^2 / q$w)
        units <- sum(q$w)
    } else {
        id <- q$data[[q$z$cluster]]
        if (anyNA(id)) stop("Cluster identifiers must be complete.")
        # An independent cluster may appear in several strata and both arms.
        mass <- rowsum(weights,id,reorder=FALSE)
        variance <- sum(mass^2)
        units <- nrow(mass)
    }
    bands <- lapply(1:2, function(j) {
        i <- which(arm==j)
        cuts <- sort(unique(unlist(q$grids[unique(q$id[i])],use.names=FALSE)))
        data.frame(threshold=cuts,
          certain=vapply(cuts,function(c) sum(weights[i][q$b$right[i]<=c]),numeric(1)),
          possible=vapply(cuts,function(c) sum(weights[i][q$b$left[i]<c]),numeric(1)))
    })
    a <- bands[[1L]]
    b <- bands[[2L]]
    if (!is.logical(intervals) || length(intervals)!=1L || is.na(intervals))
        stop("intervals must be TRUE or FALSE.")
    selected <- if (intervals) mic_bands(Reduce(intersect,unname(q$grids)))
    m <- if (intervals) nrow(selected) else 0L
    ans <- shift_projection(a$threshold,b$threshold,outer(a$certain,b$possible,"-"),
        outer(a$possible,b$certain,"-"),variance,conf.level,m,inference)
    if (intervals) {
        ans$comparisons <- nrow(ans$pairs)+m
        ans$intervals <- mdc_band_table(q$b,weights,q$w,arm,
            if (!is.null(q$z$cluster)) id,selected,(1-conf.level)/ans$comparisons,inference)
    }
    ans$inference <- inference
    ans$group <- group
    ans$levels <- levels
    ans$conf.level <- conf.level
    ans$units <- units
    ans$cluster <- q$z$cluster
    ans$one_unit <- q$z$one_unit
    ans$adjusted_for <- others
    ans$weights <- data.frame(row=q$data$.mic_row,arm=arm,stratum=stratum,
                              frequency=q$w,weight=weights)
    ans$strata <- data.frame(stratum=seq_along(groups),reference=counts[,1],
                             comparison=counts[,2],weight=target)
    ans$cdf <- bands
    structure(ans,class="mic_shift_bounds")
}

print.mic_shift_bounds <- function(x, ...) {
    a <- x$levels[1L]
    b <- x$levels[2L]
    level <- paste0(format(100*x$conf.level),"%")
    d <- x$shared
    at <- function(i) paste(pw_list(pw_number(d$reference[i])),"mg/L")
    limits <- function(i) paste(pw_points(100*d$conf.low[i]),"to",pw_points(100*d$conf.high[i]))
    up <- which(d$conf.low>0)
    down <- which(d$conf.high<0)
    if (!nrow(d)) {
        pw_say("The plates have no concentration in common, so the percentages of isolates above a concentration cannot be ",
               "compared directly between ",a," and ",b,".")
    } else if (!length(up) && !length(down)) {
        k <- which.max(abs(d$lower+d$upper))
        pw_say("No change in the percentage of isolates above a concentration is shown between ",a," and ",b,": the ",
               if (nrow(d)>1L) "largest ","difference is ",pw_points(100*d$lower[k],100*d$upper[k])," percentage points above ",
               at(k)," (",level," limits ",limits(k),").")
    } else {
        for (i in list(up,down)) if (length(i))
            pw_say("The percentage of isolates with an MIC above ",at(i)," was ",if (identical(i,up)) "higher" else "lower",
                   " in ",b," than in ",a,".")
    }
    isolates <- sum(x$weights$frequency)
    pw_say("Based on ",pw_isolates(isolates),if (!is.null(x$cluster)) paste0(" from ",pw_number(x$units),if (x$units==1) " value of " else " values of ",x$cluster),
           if (length(x$adjusted_for)) paste0(", compared within the same ",pw_list(x$adjusted_for)),".")
    if (!is.null(x$one_unit)) pw_say(one_unit_words(x$one_unit))
    if (nrow(d)) {
        cat("\n")
        tab <- data.frame(pw_number(d$reference),pw_points(100*d$lower,100*d$upper),limits(seq_len(nrow(d))))
        names(tab) <- c("above (mg/L)",paste(b,"minus",a),paste(level,"limits"))
        pw_table(tab,...)
        pw_say("Differences in percentage points. The limits hold for all concentrations together.")
    }
    if (!is.null(x$intervals) && nrow(x$intervals)) {
        cat("\n")
        v <- x$intervals
        tab <- data.frame(pw_mic(v$left,v$right),pw_points(100*v$delta_lower,100*v$delta_upper),
                          paste(pw_points(100*v$ci_lower),"to",pw_points(100*v$ci_upper)))
        names(tab) <- c("MIC (mg/L)",paste(b,"minus",a),paste(level,"limits"))
        pw_table(utils::head(tab,15L),...)
        pw_say("Differences in the percentage of isolates with an MIC in this range, within the same limits.",
               if (nrow(tab)>15L) paste0(" ",nrow(tab)-15L," more ranges are in the returned table of intervals."))
    }
    # A factor is worth a line only if the limits exclude some value of it
    if (x$empty) pw_say("The MICs did not all change by one and the same factor: no factor fits the limits at every concentration.")
    else if (x$lower>0 || is.finite(x$upper))
        pw_say("If all MICs changed by one factor, those of ",b," are ",ratio_text(x$lower,x$upper)," times those of ",a,".")
    invisible(x)
}
