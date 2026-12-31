review_distribution <- function(q,conf.level,inference) {
    panels <- q$z$panels[unique(as.character(q$data[[q$z$panel]]))]
    distribution_contrast(q$data,q$group,q$raw_levels[1],q$raw_levels[2],
        sort(unique(unlist(panels,use.names=FALSE))),strata=setdiff(q$z$predictors,q$group),
        cluster=q$z$cluster,count=q$z$count,inference=inference,conf.level=conf.level,
        population_quantiles=TRUE,keep_unit=TRUE)
}

mic_resolution_report <- function(report,conf.level=.95,inference=c("hoeffding","adaptive","pinelis","count")) {
    q <- review_inputs(report)
    x <- q$distribution
    d <- q$data
    n <- q$n
    if (is.null(x)) {
        x <- review_distribution(q,conf.level,match.arg(inference))
        d <- d[x$rows,,drop=FALSE]
        n <- n[x$rows]
    } else if (!missing(conf.level) || !missing(inference)) {
        stop("Choose confidence and inference when constructing the distribution report.")
    }
    b <- d$bounds
    panels <- q$z$panels[unique(as.character(d[[q$z$panel]]))]
    shared <- sort(Reduce(intersect,unname(panels)))
    low <- c(0,shared)[1L+findInterval(b$left,shared)]
    high <- c(shared,Inf)[1L+findInterval(b$right,shared,left.open=TRUE)]
    wide <- low<b$left | high>b$right
    lost <- low==0 & is.infinite(high)
    groups <- do.call(rbind,lapply(1:2,function(a) {
        i <- x$group_index==a
        data.frame(group=q$levels[a],n=sum(n[i]),left_pct=100*sum(n[i & b$left==0])/sum(n[i]),
            right_pct=100*sum(n[i & is.infinite(b$right)])/sum(n[i]),
            widened=sum(n[i & wide]),uninformative=sum(n[i & lost]),
            left_count=sum(n[i & b$left==0]),right_count=sum(n[i & is.infinite(b$right)]),
            weighted_left=sum(x$row_weights[i & b$left==0]),
            weighted_right=sum(x$row_weights[i & is.infinite(b$right)]))
    }))
    shown <- x$quantiles
    # MIC50 and MIC90 as a laboratory writes them
    shown$mic <- NA_character_
    for (a in 1:2) {
        i <- x$group_index==a & n>0
        k <- which(shown$group==q$levels[a])
        shown$mic[k] <- pw_mic(shown$lower[k],shown$upper[k],
                               pw_seen(b$left[i],b$right[i],shown$lower[k],shown$upper[k]))
    }
    # The report can weight the isolates, for example to the same laboratories in
    # both groups. The percentages above are counted, so are these values.
    counted <- do.call(rbind,lapply(1:2,function(a) {
        i <- which(x$group_index==a & n>0)
        v <- mdc_intervals(b,i)
        v <- mdc_quantiles(v,n[i],unique(shown$prob),sum(n[i]))
        data.frame(group=q$levels[a],prob=v$prob,lower=v$lower,upper=v$upper,
                   mic=pw_mic(v$lower,v$upper,pw_seen(b$left[i],b$right[i],v$lower,v$upper)))
    }))
    shown$reported <- ifelse(is.infinite(shown$upper),
        paste0("> ",shown$lower),ifelse(shown$lower==0,paste0("<= ",shown$upper),
        paste0("(",shown$lower,", ",shown$upper,"]")))
    tab <- x$table
    tab$shared <- tab$threshold %in% shared
    structure(list(groups=groups,shared=shared,widened=sum(n[wide]),uninformative=sum(n[lost]),
        audit=data.frame(row=d$.mic_row,n=n,left=b$left,right=b$right,
                         shared_left=low,shared_right=high,widened=wide),
        sample=shown,population=x$population_quantiles,ratios=x$population_ratios,
        thresholds=tab,conf.level=x$conf.level,weighting=x$weighting,
        standardize=x$standardize,adjustment=x$adjustment,panels=panels,counted=counted,
        adjusted_for=as.character(if (!is.null(q$distribution)) q$z$strata else setdiff(q$z$predictors,q$group))),
        class=c("mic_resolution_report","list"))
}

# Which concentrations do the plates share?
shared_sentence <- function(panels,shared) {
    k <- length(panels)
    if (length(unique(lapply(unname(panels),sort)))==1L)
        return(paste0("All isolates were tested at the same concentration",if (length(shared)>1L) "s",": ",
                      pw_list(pw_number(shared))," mg/L."))
    if (!length(shared)) return(sprintf("The %d plates have no concentration in common.",k))
    if (length(shared)==1L) return(sprintf("Only one concentration, %s mg/L, is on %s plates.",pw_number(shared),
        if (k==2L) "both" else paste("all",k)))
    sprintf("The %d plates have %s mg/L in common.",k,pw_list(pw_number(shared)))
}

# MIC50 and MIC90 with the weights of the report, if these change them
pw_adjusted <- function(x) {
    s <- x$sample
    k <- match(paste(s$group,s$prob),paste(x$counted$group,x$counted$prob))
    if (!any(s$mic!=x$counted$mic[k])) return(NULL)
    paste0(" ",if (length(x$adjusted_for)) paste("Adjusted for",pw_list(x$adjusted_for)) else "Weighted",
        ", as in the report, they are: ",paste(vapply(unique(s$group),function(a) paste(pw_list(paste(pw_quantile(s$prob[s$group==a]),
            s$mic[s$group==a])),"mg/L in",a),character(1)),collapse=", "),".")
}

print.mic_resolution_report <- function(x, ...) {
    g <- x$groups
    pw_say(shared_sentence(x$panels,x$shared))
    outside <- vapply(seq_len(nrow(g)),function(i) sprintf("%s of %s in %s",
        pw_percent(g$left_pct[i]+g$right_pct[i]),pw_isolates(g$n[i]),g$group[i]),character(1))
    if (sum(g$left_count+g$right_count)>0) pw_say("The MIC lies outside the tested range of the plate in ",pw_list(outside),
        ". For these isolates only a limit is known (<= or >), not the MIC itself.")
    else pw_say("The MIC of every isolate (",pw_list(paste(pw_number(g$n),"in",g$group)),") lies inside the tested range of the plate.")
    total <- sum(g$n)
    if (!length(x$shared)) pw_say("The MICs cannot be recoded to common concentrations.")
    else if (x$widened>0) pw_say("Recoded to the shared concentration",if (length(x$shared)>1L) "s",", ",pw_number(x$widened)," of ",
        pw_isolates(total)," (",pw_percent(100*x$widened/total),") would lose detail",
        if (x$uninformative>0) paste0(", and for ",pw_number(x$uninformative),
            " of them nothing would remain of the MIC"),".")
    cat("\n")
    wide <- function(p) vapply(g$group,function(a) {
        v <- x$counted$mic[x$counted$group==a & x$counted$prob==p]
        if (length(v)) v[1L] else "-"
    },character(1))
    share <- function(k) vapply(seq_len(nrow(g)),function(i) pw_share(k[i],g$n[i]),character(1))
    tab <- data.frame(group=g$group,isolates=pw_number(g$n),low=share(g$left_count),high=share(g$right_count),
                      lose=share(g$widened),MIC50=wide(.5),MIC90=wide(.9))
    adjusted <- pw_adjusted(x)
    names(tab)[3:5] <- c("at or below lowest","above highest","lose detail")
    pw_table(tab,...)
    pw_say("Lowest and highest: the ends of the tested range of the plate. MIC50 and MIC90 in mg/L, from the ",
        "MICs alone.",adjusted)
    for (s in pw_mic_notes(c(tab$MIC50,tab$MIC90))) pw_say(s)
    invisible(x)
}
