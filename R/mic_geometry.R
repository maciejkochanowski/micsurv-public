# A fixed ordered partition and a fixed target population for the whole series.
# No imputation, model fitting or inference from a fitted MIC curve.
geo_grids <- function(panels, grid) {
    if (!length(panels) || any(!vapply(panels,function(p)
        is_numeric_vector(p) && length(p)>0L && all(is.finite(p) & p>0) &&
            !is.unsorted(p,strictly=TRUE),logical(1))))
        stop("Document each retained panel with increasing positive concentrations.")
    if (is_numeric_vector(grid)) {
        if (!length(grid) || any(!is.finite(grid) | grid<=0) || is.unsorted(grid,strictly=TRUE))
            stop("Supply strictly increasing positive finite thresholds in mg/L.")
        return(list(custom=unname(grid)))
    }
    if (!is.character(grid) || length(grid)!=1L || !grid %in% c("shared","union","both"))
        stop("Choose shared, union, both or an increasing numeric grid.")
    common <- sort(Reduce(intersect,panels))
    full <- sort(unique(unlist(panels,use.names=FALSE)))
    if (!length(common) && grid!="union")
        stop("No shared threshold. Available concentrations: ",paste(full,collapse=", "),
             " mg/L. Use grid='union' for partially resolved comparisons.",call.=FALSE)
    if (grid=="union") return(list(union=full))
    if (grid=="shared" || identical(as.numeric(common),as.numeric(full)))
        return(list(shared=common))
    list(shared=common,union=full)
}

geo_weights <- function(d, g, n, id, strata, weighting, standardize, support) {
    # Encoding raw values separately prevents collisions in printed numeric labels.
    keys <- lapply(strata,function(v) {
        z <- mdc_column(d,v,"stratum")
        mdc_codes(z,"stratum")
        match(z,sort(unique(z)))
    })
    key <- if (length(keys)) do.call(paste,c(unname(keys),sep="/")) else rep("all",length(g))
    s <- match(key,sort(unique(key),method="radix"))
    cell <- (s-1L)*max(g)+g
    totals <- function(z,k) as.vector(rowsum(z,k,reorder=FALSE))[match(k,unique(k))]
    unit <- if (weighting=="cluster") n/totals(n,paste(cell,id,sep="/")) else n
    common <- tabulate(s[!duplicated(cell)],nbins=max(s))==max(g)
    if (!any(common)) stop("No common stratum support across periods.",call.=FALSE)
    if (support=="strict" && any(!common))
        stop("Incomplete stratum support across periods. Use support='overlap' to restrict every period.",call.=FALSE)
    sw <- if (standardize=="pooled") as.vector(rowsum(unit,s)) else rep(1,max(s))
    sw[!common] <- 0
    sw <- sw/sum(sw)
    first <- match(seq_along(sw),s)
    target <- data.frame(stratum_id=seq_along(sw),supported=common,weight=sw)
    if (length(strata)) {
        labels <- d[first,strata,drop=FALSE]
        names(labels) <- paste0("stratum_",strata)
        target <- cbind(target,labels)
    }
    list(w=sw[s]*unit/totals(unit,cell),strata=target)
}

geo_pair <- function(b,w,n,g,id,cuts,alpha,stored=NULL,log_scale=FALSE) {
    mg <- cuts
    if (log_scale) {
        cuts <- log2(cuts)
        if (anyDuplicated(cuts)) stop("Indistinguishable thresholds on the log scale.")
    }
    J <- length(cuts)
    # (L,U] can meet exactly the ranks from #{c <= L} through #{c < U}.
    ranks <- data.frame(lo=findInterval(b$left,cuts),
                        hi=findInterval(b$right,cuts,left.open=TRUE),mass=w)
    z <- geo_bounds(ranks[g==1L,,drop=FALSE],ranks[g==2L,,drop=FALSE],J)
    above <- function(k,x) vapply(seq_len(J),function(j) sum(w[g==k & x>=j]),numeric(1))
    al <- above(1L,ranks$lo)
    au <- above(1L,ranks$hi)
    bl <- above(2L,ranks$lo)
    bu <- above(2L,ranks$hi)
    dl <- bl-au
    du <- bu-al
    if (is.null(stored)) {
        band <- mdc_infer_bands(b,w,n,g,id,cuts,rep(1/J,J),1-alpha,
                                "hoeffding",population_quantiles=FALSE)
        ci <- band$table
        budget <- band$budget
        budget$threshold <- mg
    } else {
        tab <- stored$table
        at <- match(mg,tab$threshold)
        use <- !is.na(at)
        if (any(abs(dl[use]-tab$delta_lower[at[use]])>1e-10 |
                abs(du[use]-tab$delta_upper[at[use]])>1e-10))
            stop("Reviewed bounds and stored threshold estimates disagree.")
        ci <- tab[at,c("ci_lower","ci_upper"),drop=FALSE]
        budget <- stored$confidence_budget
    }
    low <- ci$ci_lower
    high <- ci$ci_upper
    direct <- all(ranks$lo==ranks$hi)
    W1 <- D <- NA_real_
    if (direct) {
        # Only remove machine-level residuals from equivalent representations.
        diff <- abs(dl)
        diff[diff<8*.Machine$double.eps] <- 0
        W1 <- sum(diff)
        D <- max(diff)
    }
    result <- data.frame(threshold=mg,reference_lower=al,reference_upper=au,
        comparison_lower=bl,comparison_upper=bu,delta_lower=dl,delta_upper=du,
        ci_lower=low,ci_upper=high,
        direction=ifelse(is.na(low)|is.na(high),"unavailable",
            ifelse(low>0,"increase",ifelse(high<0,"decrease","unresolved"))),
        contribution=if (direct && W1>0) diff/W1 else NA_real_)
    # Population limits project the *original* simultaneous bands, never the
    # empirical extrema. Missing protected cuts make this projection unavailable.
    dist <- data.frame(J=J,W1=W1,D=D,lower=z$lower,upper=z$upper,
        outer_lower=z$outer_lower,outer_upper=z$outer_upper,
        lower_status=z$lower_status,upper_status=z$upper_status,
        ci_lower=sum(pmax(0,low,-high)),ci_upper=sum(pmax(abs(low),abs(high))))
    list(distances=dist,thresholds=result,witnesses=z$witnesses,
         diagnostics=z$diagnostics,budget=budget)
}

# Can a difference between the plates be part of the change? Not when the groups are
# compared within strata that each keep to one plate.
geo_plate_note <- function(d,pp,strata) {
    by <- sub("^stratum_","",setdiff(grep("^stratum_",names(strata),value=TRUE),"stratum_id"))
    if (length(by) && all(by %in% names(d))) {
        block <- do.call(paste,c(lapply(d[by],function(v) match(v,unique(v))),sep="/"))
        if (all(tapply(pp,block,function(v) length(unique(v)))==1L))
            return(paste0("The isolates were tested on different plates, but the groups are compared only within the same ",mdc_each(by),
                ", which used one plate, so a difference between the plates is not part of the change."))
    }
    "The isolates were tested on different plates. The MICs alone cannot separate a change in the isolates from a difference between the plates."
}

geo_assemble <- function(d, panel, panels, labels, g, w, n, id, excluded, grid, pairs,
                         organism, antibiotic, weighting, standardize, support, conf.level,
                         details, stored=NULL, pair_weights=NULL, standard=NULL) {
    pp <- as.character(d[[panel]])
    if (anyNA(pp) || !all(pp %in% names(panels))) stop("A retained panel lacks a dictionary.")
    grids <- geo_grids(panels[unique(pp)],grid)
    design <- do.call(rbind,lapply(seq_along(labels),function(j) {
        i <- g==j
        if (!any(i) || abs(sum(w[i])-1)>1e-10) stop("Invalid period weights.")
        data.frame(period=labels[j],n=sum(n[i]),units=if (is.null(id)) sum(n[i]) else length(unique(id[i])),
                   panel=paste(sort(unique(pp[i])),collapse=" + "),excluded=unname(excluded[j]))
    }))
    note <- character()
    if (length(unique(pp))>1L) note <- c(note,geo_plate_note(d,pp,
        if (is.null(stored) || stored$adjustment!="overlap") details$strata))
    if (anyNA(excluded) || any(excluded>0)) note <- c(note,"Isolates were left out; the table of the groups shows how many are compared.")
    if (!is.null(stored) && stored$adjustment=="overlap")
        note <- c(note,"The percentages are weighted to make the two groups alike in the other columns (overlap weights).")
    P <- if (pairs=="all") utils::combn(seq_along(labels),2) else
        rbind(seq_len(length(labels)-1L),seq_along(labels)[-1L])
    alpha <- (1-conf.level)/(length(grids)*ncol(P))
    if (is.null(stored) && 1-alpha==1) stop("The allocated error is too small to represent.")
    b <- mdc_intervals(d$bounds,seq_len(nrow(d)))
    log_scale <- identical(attr(d$bounds,"scale",exact=TRUE),"log2")
    if (log_scale) b <- d$bounds[c("left","right")]
    tabs <- distances <- witnesses <- checks <- budgets <- list()
    for (name in names(grids)) for (k in seq_len(ncol(P))) {
        arm <- P[,k]
        take <- g %in% arm
        # standard = "pair": the two periods are standardised to their own pooled
        # strata, so the pair agrees with a review of those two periods alone.
        wk <- if (is.null(pair_weights)) w[take] else pair_weights(take,arm)
        out <- geo_pair(b[take,,drop=FALSE],wk,n[take],match(g[take],arm),
                        if (!is.null(id)) id[take],grids[[name]],alpha,stored,log_scale)
        key <- data.frame(reference=labels[arm[1L]],comparison=labels[arm[2L]],grid=name)
        j <- length(tabs)+1L
        tabs[[j]] <- cbind(key[rep(1L,nrow(out$thresholds)),,drop=FALSE],out$thresholds)
        distances[[j]] <- cbind(key,out$distances)
        witnesses[j] <- list(out$witnesses)
        checks[j] <- list(out$diagnostics)
        budgets[[j]] <- out$budget
    }
    t <- do.call(rbind,tabs)
    rownames(t) <- NULL
    dst <- do.call(rbind,distances)
    if (any(is.na(dst$ci_lower))) note <- c(note,
        "There are no limits for the mean number of steps, because a concentration compared here was not among those of the review. Repeat the review with all the concentrations.")
    if (any(dst$lower_status=="outer" | dst$upper_status=="outer"))
        note <- c(note,"One end of a range of the mean number of steps was found by an approximation that can only make the range wider.")
    details$grids <- grids
    # every concentration that some plate tests, to say what a shared grid leaves out
    details$tested <- sort(unique(unlist(panels[unique(pp)],use.names=FALSE)))
    details$checks <- checks
    details$budgets <- budgets
    details$family <- if (is.null(stored)) "Thresholds across all requested pairs and grids" else
        "Original review family (unchanged)"
    details$rows <- data.frame(row=d$.mic_row,period=labels[g],weight=w)
    details$panel_counts <- stats::xtabs(n ~ period + panel,
        data=data.frame(n=n,period=factor(labels[g],levels=labels),panel=pp))
    structure(list(organism=organism,antibiotic=antibiotic,conf.level=conf.level,
        weighting=weighting,standardize=standardize,support=support,standard=standard,warnings=note,
        design=design,thresholds=t,distances=dst,diagnostics=details,witnesses=witnesses),
        class=if (is.null(stored)) c("mic_trajectory","mic_geometry") else "mic_geometry")
}

mic_geometry <- function(review,grid="shared") {
    if (!inherits(review,"mic_review")) stop("Supply a mic_review object.",call.=FALSE)
    q <- review_inputs(review)
    x <- q$distribution
    d <- q$data
    z <- q$z
    r <- review$report
    if (is.null(x) || !length(z$panels) || !length(z$panel))
        stop("The stored review lacks its design. Repeat the audited import and review.")
    id <- if (!is.null(z$cluster)) match(d[[z$cluster]],unique(d[[z$cluster]]))
    # Preserve the reviewed population even for fitted overlap weights.
    excluded <- numeric(2L)
    audit <- r$row_audit
    # The review retains row-level exclusions but may not retain the group
    # for dropped records. Do not assign those to an invented period.
    if (x$n_excluded>0) excluded[] <- NA_real_
    geo_assemble(d,z$panel,z$panels,q$levels,x$group_index,x$row_weights,q$n,id,
        excluded,grid,"all",r$organism,r$antibiotic,x$weighting,x$standardize,
        x$support,x$conf.level,list(audit=audit,strata=x$strata,
        excluded_total=x$n_excluded,method=x$method,comparability=review$comparability,
        cluster=z$cluster,one_unit=z$one_unit,n_intervals=nrow_or_zero(x$intervals),both=!is.null(x$population_ratios)),x)
}

mic_trajectory <- function(imported,time,periods,organism,antibiotic,strata=NULL,
        grid="shared",pairs=c("adjacent","all"),cluster=NULL,count=imported$count_column,
        weighting=c("isolate","cluster"),standardize=c("pooled","equal"),
        support=c("strict","overlap"),conf.level=.95,organism_col=NULL,
        antibiotic_col=NULL,single_pair=FALSE,exclude=NULL,standard=c("pair","series")) {
    pairs <- match.arg(pairs)
    standard <- match.arg(standard)
    weighting <- match.arg(weighting)
    standardize <- match.arg(standardize)
    support <- match.arg(support)
    check_conf_level(conf.level)
    data <- imported$data
    if (!is.data.frame(data) || !is.data.frame(imported$problems) ||
        !all(c("bounds",".mic_row") %in% names(data)) || anyDuplicated(data$.mic_row))
        stop("Supply a result from import_mic_table().")
    for (name in list(organism,antibiotic))
        if (!is.character(name) || length(name)!=1L || is.na(name) || !nzchar(trimws(name)))
            stop("Name the organism and antibiotic.")
    if (!identical(count,imported$count_column))
        stop("The frequency column must match the audited import.")
    if (!is.null(strata) && (!is.character(strata) || anyNA(strata) || anyDuplicated(strata)))
        stop("Supply distinct stratum column names.")
    mdc_column(data,time,"time")
    if (!is.null(cluster)) mdc_column(data,cluster,"cluster")
    if (is.null(cluster) && weighting=="cluster") stop("Cluster weighting requires cluster IDs.")
    if (anyDuplicated(c(time,strata,cluster,count)) || !all(strata %in% names(data)) ||
        length(intersect(c(time,strata,count,cluster),c("bounds",".mic_row",imported$outcome_fields))))
        stop("Use distinct design columns, excluding MIC outcomes and source row numbers.")
    if (!is.atomic(periods) || !is.null(dim(periods)) || length(periods)<2L || anyDuplicated(periods))
        stop("Supply at least two distinct periods in the intended order.")
    mdc_codes(periods,"period")
    if (is.null(antibiotic_col)) antibiotic_col <- imported$antibiotic_col
    reviewed <- review_mic_cohort(imported,organism,antibiotic,organism_col,antibiotic_col,
        single_pair,count,exclude,c(time,strata),cluster,model_based=FALSE)
    d <- reviewed$data
    audit <- reviewed$audit
    time_values <- d[[time]]
    mdc_codes(time_values,"time")
    if (is.numeric(time_values) && is.numeric(periods)) {
        g <- match(time_values,periods)
    } else {
        for (u in list(time_values,periods))
            if (is.numeric(u) && anyDuplicated(as.character(unique(u))))
                stop("Ambiguous period labels. Use raw numeric values.")
        g <- match(as.character(time_values),as.character(periods))
    }
    if (!all(seq_along(periods) %in% g)) stop("Every requested period needs eligible observations.")
    idx <- match(d$.mic_row,audit$row)
    audit$stage[idx[is.na(g)]] <- "outside_periods"
    d <- d[!is.na(g),,drop=FALSE]
    g <- g[!is.na(g)]
    n <- frequency_counts(if (!is.null(count)) d[[count]],nrow(d))
    id <- one <- NULL
    if (!is.null(cluster)) {
        cl <- d[[cluster]]
        mdc_codes(cl,"cluster")
        id <- match(cl,unique(cl))
        # one laboratory is no unit: its isolates are, unless one was tested more than once
        if (one_unit(reviewed$data[[cluster]]) && weighting!="cluster" && !reviewed$paired) {
            one <- cluster
            id <- cluster <- NULL
        }
    }
    labs <- mdc_display(periods)
    pp <- as.character(d[[imported$panel_column]])
    for (j in seq_along(labs)) {
        i <- g==j
        if (length(unique(pp[i]))>1L) {
            totals <- rowsum(n[i],pp[i])
            stop("Multiple panels in period ",labs[j],": ",
                 paste(rownames(totals),totals[,1],sep=" n=",collapse=", "),
                 ". Select a single version or define separate period-by-panel labels.",call.=FALSE)
        }
    }
    target <- geo_weights(d,g,n,id,strata,weighting,standardize,support)
    keep <- target$w>0
    idx <- match(d$.mic_row,audit$row)
    audit$stage[idx] <- ifelse(keep,"retained","unsupported_stratum")
    excluded <- vapply(seq_along(labs),function(j) sum(n[!keep & g==j]),numeric(1))
    dk <- d[keep,,drop=FALSE]; gk <- g[keep]; nk <- n[keep]
    idk <- if (!is.null(id)) id[keep]
    # With standard = "pair" each pair of periods uses the strata weights pooled over
    # those two periods; with "series" all periods share the weights of the whole series,
    # so that changes between periods add up along the series.
    pair_weights <- if (standard=="pair" && length(labs)>2L) function(take,arm)
        geo_weights(dk[take,,drop=FALSE],match(gk[take],arm),nk[take],
                    if (!is.null(idk)) idk[take],strata,weighting,standardize,support)$w
    geo_assemble(dk,imported$panel_column,imported$panels,labs,
        gk,target$w[keep],nk,idk,excluded,grid,pairs,
        organism,antibiotic,weighting,standardize,support,conf.level,
        list(audit=audit,strata=target$strata,method="Simultaneous Hoeffding bounds",
             excluded_total=sum(excluded),time=time,periods=periods,cluster=cluster,one_unit=one),
        pair_weights=pair_weights,standard=standard)
}
