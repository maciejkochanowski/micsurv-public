# A summary is a view of one frozen family of comparisons. Never fit a new
# model, silently replace an endpoint or reallocate error after filtering.
review_range <- function(lo,hi) {
    fmt <- function(y) ifelse(y!=0 & abs(y)<.05,sprintf("%.2g",y),sprintf("%.1f",y))
    ifelse(lo==hi,fmt(lo),paste0("[",fmt(lo),", ",fmt(hi),"]"))
}

review_labels <- function(tab) {
    if ("threshold" %in% names(tab)) paste(">",tab$threshold)
    else paste0("(",tab$left,", ",tab$right,"]")
}

review_sentence <- function(tab,x) {
    what <- if ("threshold" %in% names(tab)) paste("Above",tab$threshold) else paste("Above",tab$left,"and up to",tab$right)
    sprintf(paste0("%s mg/L: %s of the isolates in %s and %s in %s, a change of %s percentage points. ",
        "%s%% limits for all comparisons together %s: %s"),
        what,mdc_share(tab$reference_lower,tab$reference_upper),x$reference,
        mdc_share(tab$comparison_lower,tab$comparison_upper),x$comparison,
        mdc_span(100*tab$delta_lower,100*tab$delta_upper,TRUE),format(100*x$conf.level),
        mdc_ends(100*tab$ci_lower,100*tab$ci_upper),
        ifelse(tab$direction=="unresolved","they include no change.",
            ifelse(tab$direction=="increase","an increase.","a decrease.")))
}

review_count <- function(n,unit) paste(n,paste0(unit,if (n!=1L) "s" else ""))

summary.mic_review <- function(object,...,threshold=NULL,interval=NULL) {
    if (length(list(...))) stop("Specify threshold or interval by name.")
    if (!is.null(threshold) && !is.null(interval))
        stop("Choose either threshold or interval.")
    x <- object
    r <- x$report
    d <- r$distribution
    t <- x$result
    b <- x$intervals
    shared <- x$resolution$shared
    t$shared <- t$threshold %in% shared
    t$status <- ifelse(t$direction=="unresolved","unresolved","supported")
    if (nrow_or_zero(b)) {
        b$adjacent <- review_is_adjacent(b,shared)
        b$status <- ifelse(b$direction=="unresolved","unresolved","supported")
    }
    if (!is.null(threshold)) {
        if (!is_numeric_vector(threshold) || length(threshold)!=1L ||
            !threshold %in% t$threshold)
            stop("Select one threshold already in the review, in mg/L.")
        t <- t[t$threshold==threshold,,drop=FALSE]
        b <- NULL
    }
    if (!is.null(interval)) {
        if (!is_numeric_vector(interval) || length(interval)!=2L ||
            any(!is.finite(interval)) || interval[1]<=0 || interval[1]>=interval[2])
            stop("Use interval = c(left, right) with 0 < left < right in mg/L.")
        if (is.null(b)) stop("No intervals requested. Use intervals=TRUE when creating the review.")
        b <- b[b$left==interval[1] & b$right==interval[2],,drop=FALSE]
        if (!nrow(b)) stop("Select an interval already in the review.")
        t <- t[FALSE,,drop=FALSE]
    }
    scales <- x$scale_sensitivity
    sensitive <- review_scale_change(scales)
    reportable <- identical(x$advice$status,"conditional_ratio") && !sensitive
    status <- if (!identical(r$aft_status,"ok")) "unavailable" else if (sensitive)
        "sensitive" else if (reportable) "conditional" else "unresolved"
    model <- list(family=r$primary,status=status,reportable=reportable,
                  profiles=r$aft$comparison$profiles,table=r$aft$table,
                  scales=if (identical(scales$status,"ok")) scales$table,
                  audit=x$audit$summary,warning=x$advice$warning,ratio_note=plate_ratio_note(r$aft$plate_bounds),
                  isolates=if (!is.null(r$aft)) report_model_isolates(r))
    nb <- sum(b$status=="supported")
    sentence <- if (nrow(t)+nrow_or_zero(b)==1L)
        review_sentence(if (nrow(t)) t else b,d)
    else paste(c(if (nrow(t)) mdc_answer(t,d$reference,d$comparison),if (nrow_or_zero(b))
        sprintf("Of the %d intervals of MICs, %s a change.",nrow(b),if (nb==0L) "none shows" else if (nb==1L) "1 shows" else paste(nb,"show"))),
        collapse=" ")
    if (!isTRUE(x$comparability$estimable))
        sentence <- paste(sentence,review_comparable(x$comparability$estimable,x$comparability$missing))
    if (sensitive)
        sentence <- paste(sentence,"The direction of the calculated ratio depends on the spread given to the two groups.")
    if (!is.null(r$design$cluster) && d$n_shared_clusters<2)
        sentence <- paste(sentence,"The comparison does not show a change within a",paste0(r$design$cluster,"."))
    structure(list(organism=r$organism,antibiotic=r$antibiotic,group=d$group,
        reference=d$reference,comparison=d$comparison,n_reference=d$n_reference,
        n_comparison=d$n_comparison,n_excluded=d$n_excluded,n_outside_groups=d$n_outside_groups,
        cluster=r$design$cluster,one_unit=r$design$one_unit,n_clusters=d$n_clusters,n_shared_clusters=d$n_shared_clusters,
        weighting=d$weighting,standardize=d$standardize,strata=r$design$strata,
        adjustment=d$adjustment,target=d$target,estimable=x$comparability$estimable,
        panels=x$comparability$edges,shared=shared,conf.level=d$conf.level,
        confidence_budget=d$confidence_budget,error_family=x$settings$error_family,
        n_thresholds=nrow(x$result),n_intervals=nrow_or_zero(x$intervals),
        thresholds=t,intervals=b,sample=x$resolution$sample,ratios=x$resolution$ratios,
        both=!is.null(d$population_ratios),
        model=model,statement=sentence,notes=x$advice$notes,unavailable=x$unavailable),
        class="summary.mic_review")
}

review_display <- function(tab,reference,comparison) {
    if (!nrow_or_zero(tab)) return(NULL)
    out <- mdc_show(cbind(tab[setdiff(names(tab),"threshold")],
        threshold=if ("threshold" %in% names(tab)) paste0(">",tab$threshold) else paste0(">",tab$left," to ",tab$right)),reference,comparison)
    names(out)[1L] <- "MIC_mg_L"
    out
}

print.summary.mic_review <- function(x,...) {
    mdc_say(x$organism," / ",x$antibiotic,": MICs in ",x$comparison," compared with ",x$reference)
    mdc_say(x$statement)
    mdc_say(mdc_family_note(x$conf.level,x$n_thresholds,1L,x$n_intervals,x$both))
    cat("\n1. Percentage of isolates\n")
    b <- x$intervals
    if (nrow_or_zero(b)>1L && any(b$adjacent)) b <- b[b$adjacent,,drop=FALSE]
    show <- rbind(review_display(x$thresholds,x$reference,x$comparison),review_display(b,x$reference,x$comparison))
    # a row with a shown change is printed wherever it stands
    keep <- show$change %in% c("higher","lower")
    i <- sort(utils::head(c(which(keep),which(!keep)),max(16L,sum(keep))))
    print(show[i,,drop=FALSE],row.names=FALSE,...)
    if (nrow(show)>length(i)) mdc_say(nrow(show)-length(i)," of the ",nrow(show)," rows are not printed; none of them shows a change.")
    if (nrow_or_zero(b)<nrow_or_zero(x$intervals)) mdc_say(nrow(x$intervals)-nrow(b),if (nrow(x$intervals)-nrow(b)==1L) " interval that overlaps these is not printed." else " intervals that overlap these are not printed.")
    mdc_heads_note(x$reference,x$comparison)
    heads <- mdc_heads(x$reference,x$comparison)
    mdc_say("change_pp: ",heads[2L]," minus ",heads[1L]," in percentage points; limits_pp: its limits.")
    if (!is.null(x$unavailable$intervals)) mdc_say(x$unavailable$intervals)
    cat("\n2. MIC50 and MIC90. ")
    mdc_print_mic(x$sample)
    m <- x$model
    cat("\n3. What the model calculates\n")
    if (m$status=="unavailable") mdc_say("The model gives no ratio of MIC50.")
    else {
        report_print_model("ok","",m$table[1L,c("ratio","conf.low","conf.high","method","status")],m$ratio_note,m$isolates,x$reference,x$comparison,x$conf.level)
        if (!is.null(m$scales)) {
            med <- m$scales[m$scales$prob==.5,]
            mdc_say("With the same spread in both groups the ratio is ",format(signif(med$ratio[1L],3),scientific=FALSE,big.mark=","),
                ", with a spread for each group ",format(signif(med$ratio[2L],3),scientific=FALSE,big.mark=","),".")
        }
        mdc_say(if (m$reportable) "The checks found nothing against reporting this ratio together with the name of the model." else
            "Report the percentages above each concentration; the checks do not support this ratio.")
    }
    cat("\n4. The isolates\n")
    mdc_say(x$n_reference," isolates in ",x$reference," and ",x$n_comparison," in ",x$comparison,".",
        if (x$n_excluded>0) paste0(" Left out: ",mdc_count(x$n_excluded)," without a counterpart in the other group."),
        if (x$n_outside_groups>0) paste0(" Isolates of other groups, not compared here: ",x$n_outside_groups,"."))
    if (!is.null(x$cluster)) mdc_say(mdc_unit_text(x$n_clusters,x$n_shared_clusters,x$cluster))
    if (!is.null(x$one_unit)) mdc_say(one_unit_words(x$one_unit))
    cat("\n5. What to keep in mind\n")
    for (note in x$notes) mdc_say("- ",note)
    invisible(x)
}
