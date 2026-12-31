# Two-group tools deliberately reject adjustment/cluster designs. Dropping
# strata from an existing report would change the question.
two_panel_counts <- function(report) {
    q <- panel_inputs(report)
    group <- q$z$different
    tt <- stats::delete.response(q$z$terms)
    if (!is.null(q$z$cluster))
        stop("These checks require independent observations. Use mic_shift_bounds for clusters.")
    if (length(group)!=1L || !identical(group, q$z$predictors) ||
        length(attr(tt,"offset")) || !identical(attr(tt,"intercept"),1L) ||
        !identical(attr(tt,"term.labels"),group))
        stop("Use a single unadjusted group column. Keep adjusted contrasts in mic_shift_bounds.")
    raw <- report$comparison$profiles[[group]]
    arm <- match(q$data[[group]],raw)
    labels <- mdc_display(raw)
    if (anyNA(arm) || length(unique(arm)) != 2L)
        stop("Use exactly the two observed groups in profile order.")
    ans <- lapply(1:2, function(j) {
        i <- which(arm==j)
        panel <- unique(q$id[i])
        if (length(panel)!=1L) stop("Use one documented panel per group.")
        grid <- q$grids[[panel]]
        k <- match(q$b$right[i], c(grid,Inf))
        if (anyNA(k) || any(c(0,grid)[k]!=q$b$left[i]))
            stop("Each reading must identify one panel category. Use mic_shift_bounds for wider intervals.")
        counts <- vapply(seq_len(length(grid)+1L), function(h) sum(q$w[i][k==h]), numeric(1))
        if (sum(counts) > .Machine$integer.max) stop("Group total exceeds the integer limit.")
        list(grid=grid, counts=counts)
    })
    names(ans) <- labels
    ans
}

mic_well_report <- function(report, conf.level=.95, method=c("separate","direct")) {
    method <- match.arg(method)
    check_conf_level(conf.level)
    arms <- two_panel_counts(report)
    wells <- sort(intersect(arms[[1]]$grid,arms[[2]]$grid))
    if (!length(wells)) stop("No shared concentration.")
    totals <- vapply(arms, function(x) sum(x$counts), numeric(1))
    above <- vapply(arms, function(x)
        sum(x$counts)-cumsum(x$counts)[match(wells,x$grid)],numeric(length(wells)))
    above <- matrix(above,ncol=2L)
    limits <- panel_limits(rep(totals,each=length(wells)),c(above),c(above),conf.level)
    lo <- matrix(limits$lower,ncol=2L)
    hi <- matrix(limits$upper,ncol=2L)
    p <- apply(above,1L,function(z) stats::fisher.test(rbind(z,totals-z))$p.value)
    frac <- sweep(above,2L,totals,"/")
    tab <- data.frame(mg_L=wells, above_ref=above[,1], n_ref=unname(totals[1]),
        above_cmp=above[,2], n_cmp=unname(totals[2]), pct_ref=100*frac[,1],
        pct_cmp=100*frac[,2], difference_pp=100*(frac[,2]-frac[,1]),
        low_pp=100*(lo[,2]-hi[,1]), high_pp=100*(hi[,2]-lo[,1]),
        p_fisher=p, p_holm=stats::p.adjust(p,method="holm"),row.names=NULL)
    if (method=="direct") {
        tail <- (1-conf.level)/(2*length(wells))
        endpoint <- function(i,j) vapply(seq_along(wells),function(k)
            direct_well_lower(above[k,i],totals[i],above[k,j],totals[j],tail),numeric(1))
        tab$low_pp <- 100*endpoint(1,2)
        tab$high_pp <- -100*endpoint(2,1)
    }
    structure(list(groups=names(arms),conf.level=conf.level,method=method,wells=tab,
        tested=sort(union(arms[[1]]$grid,arms[[2]]$grid))),class="mic_well_report")
}

print.mic_well_report <- function(x, ...) {
    d <- x$wells
    level <- 1-x$conf.level
    share <- function(j) sprintf("%s%% in %s against %s%% in %s",mdc_value(d$pct_cmp[j]),x$groups[2],mdc_value(d$pct_ref[j]),x$groups[1])
    j <- which.min(d$p_holm)
    shown <- which(d$p_holm<=level)
    if (!length(shown))
        mdc_say("At no concentration does p show a difference between ",x$groups[2]," and ",x$groups[1],
            " in the percentage of isolates above it. The smallest p is above ",mdc_list(d$mg_L[j])," mg/L: ",share(j)," (",mdc_p(d$p_holm[j]),").")
    else mdc_say("The percentage of isolates above ",mdc_list(d$mg_L[shown])," mg/L differs between ",x$groups[2]," and ",x$groups[1],
        if (length(shown)>1L) paste0("; the smallest p is above ",mdc_list(d$mg_L[j])," mg/L"),": ",share(j)," (",mdc_p(d$p_holm[j]),").")
    mdc_say("p says whether the percentages differ (Fisher's exact test, adjusted for the ",nrow(d),
        if (nrow(d)==1L) " concentration)." else " concentrations)."," The limits say how large the change can be; they ",
        if (nrow(d)>1L) "hold for all concentrations together and ","are wide, ",        "so they can include no change where p shows a difference.")
    cat("Isolates above each concentration that both plates test\n")
    cell <- function(k,n,pct) sprintf("%s/%s (%s%%)",k,n,mdc_value(pct))
    out <- data.frame(above_mg_L=d$mg_L,a=cell(d$above_ref,d$n_ref,d$pct_ref),b=cell(d$above_cmp,d$n_cmp,d$pct_cmp),
        change_pp=mdc_value(d$difference_pp,TRUE),limits_pp=mdc_ends(d$low_pp,d$high_pp),p=sub("^p (= )?","",mdc_p(d$p_holm)))
    heads <- mdc_heads(x$groups[1],x$groups[2])
    names(out)[2:3] <- heads
    print(out,row.names=FALSE,...)
    mdc_heads_note(x$groups[1],x$groups[2])
    left <- setdiff(x$tested,d$mg_L)
    if (length(left)) mdc_say("Not compared, because only one of the two plates tests ",if (length(left)==1L) "it: " else "them: ",mdc_list(left)," mg/L.")
    mdc_say("change_pp: ",heads[2]," minus ",heads[1],if (heads[1]!="reference") " (the reference)"," in percentage points; limits_pp: its ",
        format(100*x$conf.level),"% limits",if (x$method=="direct") " (method \"direct\")" else "",".")
    mdc_say("Every isolate counts as independent; that isolates from one farm or laboratory can be alike is not taken into account.")
    invisible(x)
}
