# The edges describe co-occurrence, not paired calibration observations.
panel_network <- function(g,p,n) {
    edges <- stats::aggregate(list(n=n),list(group=g,panel=p),sum)
    a <- match(edges$group,unique(g))
    b <- length(unique(g))+match(edges$panel,unique(p))
    component <- seq_len(max(b))
    for (i in seq_along(a)) {
        u <- component[a[i]]
        v <- component[b[i]]
        if (u!=v) component[component==v] <- u
    }
    edges$component <- match(component[a],unique(component[a]))
    edges
}

# A group contrast is estimable in the additive measurement design iff
# its coefficient vector belongs to the row space, even with aliased terms.
measurement_rank <- function(design,levels) {
    d <- unique(design)
    size <- vapply(d,function(x) length(unique(x)),integer(1))
    if (nrow(d)*sum(as.double(size))>1e7)
        return(list(rank=NA_integer_,columns=sum(size),estimable=NA,
                    reason="Measurement design too large for a dense rank check."))
    X <- do.call(cbind,lapply(d,function(x) {
        k <- match(x,unique(x))
        outer(k,seq_len(max(k)),"==")*1
    }))
    rank <- qr(X)$rank
    h <- numeric(ncol(X))
    id <- match(levels,unique(d$group))
    if (anyNA(id))
        return(list(rank=rank,columns=ncol(X),estimable=FALSE,reason="Missing group."))
    h[id] <- c(-1,1)
    list(rank=rank,columns=ncol(X),estimable=qr(rbind(X,h))$rank==rank,
         reason="Additive effects of recorded measurement factors only.")
}

review_inputs <- function(report) {
    if (inherits(report,"mic_review")) report <- report$report
    if (inherits(report,"mic_distribution_report") && !is.null(report$design)) {
        d <- report$analysis_data
        z <- report$design
        x <- report$distribution
        if (!identical(x$source_rows,d$.mic_row) || nrow(d)!=length(x$row_weights))
            stop("Reviewed rows do not match the distribution report.")
        return(list(data=d,z=z,n=frequency_counts(if (!is.null(z$count)) d[[z$count]],nrow(d)),
            group=x$group,levels=c(x$reference,x$comparison),distribution=x,
            raw_levels=if (!is.null(x$raw_levels)) x$raw_levels else
                d[[x$group]][match(1:2,x$group_index)]))
    }
    q <- panel_inputs(report)
    group <- q$z$different
    if (length(group)!=1L) stop("The profiles must differ in one group column.")
    raw <- report$comparison$profiles[[group]]
    list(data=q$data,z=q$z,n=q$w,group=group,raw_levels=raw,
         levels=mdc_display(raw))
}

# Offsets change the second threshold only. They are hypothetical, on the
# reported scale. Intervals spanning a threshold remain unresolved.
panel_offsets <- function(d,x,offsets) {
    b <- d$bounds
    g <- x$group_index
    w <- x$row_weights
    arm <- function(a,t) {
        i <- g==a
        c(sum(w[i]*(b$left[i]>=t)),sum(w[i]*(b$right[i]>t)))
    }
    do.call(rbind,lapply(x$table$threshold,function(t) {
        base <- arm(1,t)
        cuts <- t*2^offsets
        if (any(!is.finite(cuts) | cuts<=0)) stop("Unrepresentable offset.")
        val <- vapply(cuts,function(v) arm(2,v),numeric(2))
        lo <- val[1,]-base[2]
        hi <- val[2,]-base[1]
        sign <- ifelse(lo>1e-12,1,ifelse(hi< -1e-12,-1,0))
        reversal <- sign*sign[offsets==0]<0
        data.frame(reference=t,comparison=cuts,offset_log2=offsets,
            lower_pp=100*lo,upper_pp=100*hi,
            direction=ifelse(sign>0,"increase",ifelse(sign<0,"decrease","unresolved")),
            reversal=reversal,min_abs_reversal=if(any(reversal)) min(abs(offsets[reversal])) else NA_real_)
    }))
}

# The same inputs taken from an import: the plate, laboratory, method and count
# columns are those named there, so only the group column has to be given.
import_inputs <- function(x,group,reference,comparison) {
    d <- x$data
    meta <- x$measurement
    fixed <- c(".mic_row","bounds",x$panel_column,x$count_column,x$outcome_fields,meta$lab,meta$method)
    if (!is.character(group) || length(group)!=1L || is.na(group) || !group %in% setdiff(names(d),fixed))
        stop("group must name one column of the imported table that holds the groups to compare, ",
             "for example group = \"year\".",call.=FALSE)
    v <- d[[group]]
    if (!is.atomic(v) || !is.null(dim(v))) stop("group must name a column with one value per row.",call.=FALSE)
    # One bacterium and one antibiotic, as in every other comparison
    drug <- x$antibiotic_col
    if (is.null(drug)) drug <- antibiotic_column(d,NULL,TRUE)
    species <- cohort_column(d,NULL,c("organism","organism_code","organism_source"),"organism",TRUE)
    for (k in setdiff(c(antibiotic=drug,organism=species),group))
        if (length(unique(stats::na.omit(trimws(as.character(d[[k]])))))>1L)
            stop("The imported table holds more than one ",if (identical(k,species)) "organism" else "antibiotic",
                 " (column ",k,"). Import one at a time.",call.=FALSE)
    n <- frequency_counts(if (!is.null(x$count_column)) d[[x$count_column]],nrow(d))
    unread <- is.na(d$bounds$left) | is.na(d$bounds$right)
    unnamed <- !unread & is.na(v)
    keep <- !unread & !unnamed & n>0
    if (!any(keep)) stop("No isolate has both a readable MIC and a value in column ",group,".",call.=FALSE)
    values <- if (is.factor(v)) factor(levels(v),levels(v))[levels(v) %in% v[keep]] else sort(unique(v[keep]))
    shown <- mdc_display(values)
    pick <- function(k,argument) {
        at <- if (length(k)==1L && !is.na(k)) which(shown==as.character(k)) else integer()
        if (length(at)!=1L) stop(argument," must be one value of column ",group," (",paste(shown,collapse=", "),
                                 "), not ",paste(k,collapse=", "),".",call.=FALSE)
        at
    }
    if (is.null(reference) && is.null(comparison) && length(values)==2L) at <- 1:2
    else if (is.null(reference) || is.null(comparison))
        stop("Two groups are compared, and column ",group," holds ",length(values)," values (",paste(shown,collapse=", "),
             "). Name them with reference and comparison.",call.=FALSE)
    else at <- c(pick(reference,"reference"),pick(comparison,"comparison"))
    if (at[1L]==at[2L]) stop("reference and comparison must differ.",call.=FALSE)
    list(data=d[keep,,drop=FALSE],n=n[keep],group=group,raw_levels=values[at],levels=shown[at],
         z=list(panels=x$panels,panel=x$panel_column,predictors=group,different=group,cluster=NULL,
                count=x$count_column,lab=meta$lab,method=meta$method),
         left_out=c(unreadable=sum(n[unread]),no_group=sum(n[unnamed])))
}

mic_panel_comparability <- function(report,offsets=c(-1,0,1),group=NULL,reference=NULL,comparison=NULL) {
    if (!is_numeric_vector(offsets) || any(!is.finite(offsets)) ||
        anyDuplicated(offsets) || !0 %in% offsets)
        stop("Supply distinct finite log2 offsets including zero.")
    imported <- is.list(report) && !inherits(report,c("mic_review","mic_distribution_report","mic_contrast_report")) &&
        all(c("data","problems","panels","panel_column","measurement") %in% names(report))
    if (!imported && !(is.null(group) && is.null(reference) && is.null(comparison)))
        stop("group, reference and comparison are used with a result of import_mic_table(); ",
             "a report already holds its two groups.",call.=FALSE)
    q <- if (imported) import_inputs(report,group,reference,comparison) else review_inputs(report)
    d <- q$data
    panel <- as.character(d[[q$z$panel]])
    # Match raw IDs once. Use integer codes for all graph and rank operations.
    v <- d[[q$group]]
    keys <- unique(v)
    g <- match(v,keys)
    ids <- match(q$raw_levels,keys)
    labels <- mdc_display(keys)
    design <- data.frame(group=g,panel=panel)
    missing <- partly <- character()
    for (name in c("lab","method")) {
        field <- q$z[[name]]
        v <- if (!is.null(field)) as.character(d[[field]])
        absent <- is.na(v) | !nzchar(trimws(v))
        if (!length(v) || any(absent)) {
            missing <- c(missing,name)
            if (!all(absent)) partly <- c(partly,name)
        } else design[[name]] <- v
    }
    edges <- panel_network(g,panel,q$n)
    edges$group <- labels[edges$group]
    joint <- measurement_rank(design,ids)
    by_factor <- do.call(rbind,lapply(setdiff(names(design),"group"),function(k) {
        z <- measurement_rank(design[c("group",k)],ids)
        data.frame(factor=k,rank=z$rank,columns=z$columns,estimable=z$estimable)
    }))
    x <- q$distribution
    issue <- NULL
    if (is.null(x)) {
        # The graph uses every eligible period. Offset calculations compare
        # only the requested pair, with the original adjustment variables.
        x <- tryCatch(review_distribution(q,.95,"hoeffding"),error=identity)
        if (inherits(x,"error")) {
            issue <- conditionMessage(x)
            x <- NULL
        } else d <- d[x$rows,,drop=FALSE]
    }
    cells <- stats::aggregate(list(n=q$n),design,sum)
    cells$group <- labels[cells$group]
    structure(list(edges=edges,measurement_cells=cells,
         components=length(unique(edges$component)),rank=joint$rank,columns=joint$columns,
         estimable=joint$estimable,rank_note=joint$reason,by_factor=by_factor,
         missing=missing,levels=q$levels,group=q$group,
         offsets=if (!is.null(x)) panel_offsets(d,x,sort(offsets)),offset_issue=issue,
         panels=q$z$panels[unique(panel)],left_out=q$left_out,partly_missing=partly,
         adjusted_for=as.character(if (!is.null(q$distribution)) q$z$strata else setdiff(q$z$predictors,q$group))),
         class=c("mic_panel_comparability","list"))
}

# Isolates of the two groups at each plate, laboratory or method
shared_use <- function(x,k) {
    count <- function(a) {
        i <- x$measurement_cells$group==x$levels[a]
        tapply(x$measurement_cells$n[i],as.character(x$measurement_cells[[k]][i]),sum)
    }
    a <- count(1L)
    b <- count(2L)
    both <- intersect(names(a),names(b))
    list(first=a,second=b,both=both,all=union(names(a),names(b)))
}

# Groups that join the two compared ones through a plate or laboratory of both
linking_groups <- function(x,k) {
    e <- panel_network(x$measurement_cells$group,as.character(x$measurement_cells[[k]]),x$measurement_cells$n)
    setdiff(unique(e$group[e$component==e$component[match(x$levels[1L],e$group)]]),x$levels)
}

comparability_sentences <- function(x) {
    a <- x$levels[1L]
    b <- x$levels[2L]
    word <- c(panel="plate",lab="laboratory",method="test method")
    many <- c(panel="plates",lab="laboratories",method="test methods")
    use <- lapply(stats::setNames(nm=x$by_factor$factor),function(k) shared_use(x,k))
    p <- use$panel
    on_plates <- function(v) paste0(if (length(v)==1L) "plate " else "plates ",pw_list(names(v)))
    same_plate <- length(p$all)==1L
    part <- function(v) if (all(names(v) %in% p$both)) paste("all",pw_isolates(sum(v))) else
        paste(pw_number(sum(v[p$both])),"of",pw_isolates(sum(v)))
    apart <- x$by_factor$factor[!x$by_factor$estimable %in% c(TRUE,NA)]
    subject <- sprintf("The difference between %s and %s",a,b)
    if (is.na(x$estimable)) {
        first <- paste0("Whether ",sub("^The","the",subject)," can be separated from the change of plate was not checked: ",
                        "the table of plates and laboratories is too large.")
    } else if (!x$estimable) {
        reason <- if ("panel" %in% apart) paste0("all ",pw_isolates(sum(p$first))," of ",a," were tested on ",
            on_plates(p$first)," and all ",pw_isolates(sum(p$second))," of ",b," on ",on_plates(p$second))
        other <- setdiff(apart,"panel")
        if (length(other)) reason <- c(reason,paste0("no ",pw_list(word[other]," and no ")," holds isolates of both"))
        first <- if (length(apart)) paste0(subject," cannot be separated from the change of ",pw_list(word[apart]),
                                           ": ",paste(reason,collapse="; "),".")
        else paste0(subject," cannot be separated from the changes of ",pw_list(word[x$by_factor$factor]),
                    " taken together, although each of them alone would allow it.")
    } else if (same_plate) {
        first <- sprintf(paste("All isolates of %s and %s were tested on the same plate (%s), so a change of plate",
                               "cannot explain a difference between them."),a,b,p$all)
    } else if (length(p$both)) {
        first <- paste0(subject," can be separated from the change of plate: ",part(p$first)," of ",a," and ",part(p$second)," of ",b,
            " were tested on ",if (length(p$both)==length(p$all)) paste("the same",length(p$all),"plates") else
            paste0("plates used for both (",length(p$both)," of ",length(p$all)," plates)"),". This holds if a plate raises or lowers the MICs equally in both.")
    } else {
        first <- sprintf(paste("%s and %s have no plate in common. Their difference can be separated from the change of",
            "plate only through other groups (%s) that were tested on both kinds of plate, and only if a plate raises",
            "or lowers the MICs equally in all groups."),a,b,pw_list(linking_groups(x,"panel")))
    }
    more <- character()
    # Same concentration on both plates: the numbers can be set side by side,
    # but their difference still holds the change of plate.
    if (identical(x$estimable,FALSE) && "panel" %in% apart) {
        shared <- sort(Reduce(intersect,unname(x$panels[p$all])))
        more <- c(more,if (length(shared)) paste0("All these plates tested ",pw_list(pw_number(shared)),
                " mg/L. The percentages of isolates above ",if (length(shared)==1L) "this concentration" else "these concentrations",
                " can be set side by side, but a plate that gives higher or lower MICs would show the same difference.")
            else "These plates have no concentration in common.")
    }
    for (k in setdiff(names(use),c("panel",apart))) {
        both <- length(use[[k]]$both)
        joined <- isTRUE(x$by_factor$estimable[x$by_factor$factor==k])
        more <- c(more,if (length(use[[k]]$all)==1L) sprintf(if (k=="method") "All isolates were tested with one %s." else "All isolates come from one %s.",word[[k]])
            else if (both || !joined) sprintf("%d of %d %s %s isolates of both.",both,length(use[[k]]$all),many[[k]],
                                         if (both==1L) "holds" else "hold")
            else sprintf(paste("%s and %s have no %s in common. Their difference can be separated from the change of %s only through",
                               "other groups (%s), and only if a %s raises or lowers the MICs equally in all groups."),
                         a,b,word[[k]],word[[k]],pw_list(linking_groups(x,k)),word[[k]]))
    }
    for (k in x$partly_missing) more <- c(more,paste0("The ",word[[k]]," is missing for some isolates, so its change was not checked."))
    none <- setdiff(x$missing,x$partly_missing)
    if (length(none)) more <- c(more,paste0("The ",pw_list(word[none]," and the ")," ",
        if (length(none)==1L) "was" else "were"," not given, so ",
        if (length(none)==1L) "its change was" else "their change was"," not checked."))
    out <- x$left_out
    if (sum(out["unreadable"])>0) more <- c(more,paste0(pw_isolates(out[["unreadable"]]),
        if (out[["unreadable"]]==1) " was" else " were"," left out: the MIC is missing or could not be read."))
    if (sum(out["no_group"])>0) more <- c(more,paste0(pw_isolates(out[["no_group"]]),
        if (out[["no_group"]]==1) " was" else " were"," left out: no value in column ",x$group,"."))
    c(first,more)
}

print.mic_panel_comparability <- function(x, ...) {
    for (s in comparability_sentences(x)) pw_say(s)
    p <- shared_use(x,"panel")
    cat("\n")
    count <- function(v) ifelse(p$all %in% names(v),pw_number(v[p$all]),"0")
    tab <- data.frame(p$all,vapply(x$panels[p$all],function(v) paste(pw_number(sort(v)),collapse=" "),character(1)),
                      count(p$first),count(p$second))
    names(tab) <- c("plate","tested concentrations (mg/L)",paste("isolates",x$levels))
    pw_table(tab,...)
    if (length(p$all)>1L) print_offsets(x,Reduce(intersect,unname(x$panels[p$all])),...)
    invisible(x)
}

# What would the difference be if the plates of the second group gave MICs that
# are too high or too low? Only for concentrations that every plate tested.
print_offsets <- function(x,shared,...) {
    if (!is.null(x$offset_issue)) {
        pw_say("The effect of a plate that gives higher or lower MICs was not calculated: ",x$offset_issue)
        return(invisible())
    }
    o <- x$offsets[x$offsets$reference %in% shared,,drop=FALSE]
    steps <- unique(o$offset_log2)
    if (!nrow(o) || length(steps)<2L) return(invisible())
    steps <- c(0,sort(steps[steps>0]),rev(sort(steps[steps<0])))
    b <- x$levels[2L]
    cat("\n")
    pw_say("Difference (",b," minus ",x$levels[1L],", percentage points) in the percentage of isolates with an MIC above a ",
        "concentration",if (length(x$adjusted_for)) paste0(", compared within the same ",pw_list(x$adjusted_for)),", as measured and if the plates of ",b," gave MICs that are too high or too low by this number of ",
        "twofold dilutions. A range is given when the MICs do not fix the value.")
    tab <- data.frame(pw_number(unique(o$reference)))
    names(tab) <- "above (mg/L)"
    for (s in steps) {
        i <- o$offset_log2==s
        tab[[if (s==0) "as measured" else paste(if (s>0) "too high by" else "too low by",pw_number(abs(s)))]] <-
            pw_points(o$lower_pp[i],o$upper_pp[i])
    }
    pw_table(tab,...)
}
