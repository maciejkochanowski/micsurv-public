# Endpoints are fixed by the design. Keep finite raw values for display and
# work on the original measurement scale when deciding containment.
mic_bands <- function(grid, extra=NULL) {
    grid <- sort(unique(grid))
    out <- data.frame(left=numeric(),right=numeric())
    if (length(grid)>1L) {
        edges <- utils::combn(grid,2L)
        out <- data.frame(left=edges[1,],right=edges[2,])
    }
    if (!is.null(extra)) {
        if (!is.data.frame(extra) || !all(c("left","right") %in% names(extra)) ||
            !is_numeric_vector(extra$left) || !is_numeric_vector(extra$right) ||
            any(!is.finite(extra$left) | !is.finite(extra$right) | extra$left<=0 |
                extra$left>=extra$right))
            stop("Specify finite positive interval endpoints left < right in mg/L.")
        out <- unique(rbind(out,extra[c("left","right")]))
    }
    out <- out[order(out$left,out$right),,drop=FALSE]
    rownames(out) <- NULL
    out
}

# One bounded score per unit, including a farm shared between the two arms.
# Lower membership means (L,U] is contained in (a,b]. Upper means intersection.
mdc_band_table <- function(b,w,n,g,id,bands,alpha,inference,log_scale=FALSE) {
    if (!nrow(bands)) return(bands)
    if (!is.finite(alpha) || alpha/2<=0) stop("Insufficient interval error budget.")
    unit <- mdc_units(w,n,g,id)
    ref <- g==1L
    cmp <- g==2L
    edges <- if (log_scale) log2(bands) else bands
    if (any(edges$left>=edges$right)) stop("Interval boundaries coincide on the log scale.")
    agg <- unit$aggregate
    rows <- lapply(seq_len(nrow(bands)),function(i) {
        lo <- b$left>=edges$left[i] & b$right<=edges$right[i]
        hi <- b$right>edges$left[i] & b$left<edges$right[i]
        p <- pmin(1,pmax(0,c(sum(w[ref & lo]),sum(w[ref & hi]),
                              sum(w[cmp & lo]),sum(w[cmp & hi]))))
        l <- mdc_lower_bound(agg(cmp*lo-ref*hi),unit$A,unit$C,unit$mult,alpha/2,inference)
        u <- -mdc_lower_bound(agg(ref*lo-cmp*hi),unit$C,unit$A,unit$mult,alpha/2,inference)
        if (l>u) {l <- -1;u <- 1}
        c(reference_lower=p[1],reference_upper=p[2],comparison_lower=p[3],
          comparison_upper=p[4],delta_lower=p[3]-p[2],delta_upper=p[4]-p[1],
          ambiguous=sum(n[hi & !lo]),ci_lower=max(-1,l),ci_upper=min(1,u))
    })
    ans <- cbind(bands,as.data.frame(do.call(rbind,rows)))
    ans$identified <- ans$ambiguous==0
    ans$direction <- ifelse(ans$ci_lower>0,"increase",ifelse(ans$ci_upper<0,"decrease","unresolved"))
    ans
}

review_add_bands <- function(r,extra) {
    q <- review_inputs(r)
    x <- q$distribution
    d <- q$data
    panels <- q$z$panels[unique(as.character(d[[q$z$panel]]))]
    grid <- if (length(panels)) Reduce(intersect,unname(panels)) else numeric()
    bands <- mic_bands(grid,extra)
    if (!nrow(bands)) {
        r$distribution$intervals <- bands
        return(r)
    }
    b <- d$bounds
    log_scale <- identical(attr(b,"scale",exact=TRUE),"log2")
    cuts <- x$table$threshold
    id <- if (!is.null(q$z$cluster)) d[[q$z$cluster]]
    z <- mdc_infer_bands(b,x$row_weights,q$n,x$group_index,id,
        if (log_scale) log2(cuts) else cuts,x$confidence_budget$allocation,
        x$conf.level,x$inference,TRUE,bands,log_scale,isTRUE(x$cdf_intersection),
        count_design=mdc_count_design(x$strata,x$adjustment,x$standardize,id))
    z$budget$threshold <- cuts
    x$confidence_budget <- z$budget
    x$intervals <- z$intervals
    x$intersection <- z$intersection
    x$inference_used <- z$inference_used
    x$margin <- x$hoeffding_margin <- z$margin
    x$table$ci_lower <- z$table$ci_lower
    x$table$ci_upper <- z$table$ci_upper
    x$table$direction <- ifelse(x$table$ci_lower>0,"increase",
                            ifelse(x$table$ci_upper<0,"decrease","unresolved"))
    x$method <- paste(x$method,"including interval contrasts")
    r$distribution <- x
    r
}
