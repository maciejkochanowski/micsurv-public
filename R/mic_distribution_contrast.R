# Measurement-compatible quantiles and standardized distribution contrasts.
# All intervals are (L,U] in mg/L, with zero and infinity as open limits.
mdc_intervals <- function(bounds, rows) {
    if (!is.data.frame(bounds) || !all(c("left","right") %in% names(bounds)) ||
        !is_numeric_vector(bounds$left) || !is_numeric_vector(bounds$right))
        stop("Supply numeric left and right MIC bounds.", call.=FALSE)
    scale <- attr(bounds,"scale",exact=TRUE)
    unit <- attr(bounds,"unit",exact=TRUE)
    if ((!is.null(scale) && !scale %in% c("raw","log2")) ||
        (!is.null(unit) && !identical(unit,"mg/L")))
        stop("MIC bounds must use mg/L on the raw or log2 scale.", call.=FALSE)
    l <- bounds$left[rows]
    u <- bounds$right[rows]
    if (identical(scale,"log2")) {
        lost <- function(x,y) is.finite(x) & (!is.finite(y) | y==0)
        ll <- 2^l
        uu <- 2^u
        if (any(lost(l,ll) | lost(u,uu),na.rm=TRUE))
            stop("Finite log2 MIC bounds cannot be represented in mg/L.",call.=FALSE)
        l <- ll
        u <- uu
    }
    valid <- is.finite(l) & l>=0 & !is.na(u) & u>l
    if ("issue" %in% names(bounds)) valid <- valid & is.na(bounds$issue[rows])
    if ("censoring" %in% names(bounds)) {
        kind <- bounds$censoring[rows]
        valid <- valid & ((kind=="left" & l==0 & is.finite(u)) |
                         (kind=="right" & l>0 & u==Inf) |
                         (kind=="interval" & l>0 & is.finite(u)))
    }
    if (!isTRUE(all(valid)))
        stop("Invalid or missing MIC bounds in a positive-frequency analysis row.",call.=FALSE)
    data.frame(left=l,right=u)
}

mdc_probs <- function(probs) {
    if (!is_numeric_vector(probs) || !length(probs) ||
        any(!is.finite(probs) | probs<=0 | probs>=1) || anyDuplicated(probs))
        stop("Supply distinct quantile probabilities strictly between zero and one.",call.=FALSE)
}

# Invert the normalized empirical CDF. Multiplying p by a sample size
# can round just above an integer jump. An epsilon would also merge the
# next representable probability with the jump.
mdc_weighted_quantile <- function(x, w, probs, design=NULL) {
    o <- order(x,w)
    mass <- cumsum(as.double(w[o]))
    cdf <- mass/mass[length(mass)]
    pos <- findInterval(probs,cdf,left.open=TRUE)+1L
    if (is.null(design)) return(x[o[pos]])
    # Rebuild a nearby jump from integer stratum counts. This tolerance
    # only triggers recomputation and never shifts the probability.
    ends <- which(!duplicated(x[o],fromLast=TRUE))
    close <- unique(unlist(lapply(probs,function(p)
        ends[abs(cdf[ends]-p)<64*.Machine$double.eps])))
    if (!length(close)) return(x[o[pos]])
    freq <- design$freq
    k <- design$stratum
    n <- as.vector(rowsum(freq,k,reorder=FALSE))
    sw <- design$sw[unique(k)]
    for (j in close) {
        f <- as.vector(rowsum(freq*(x<=x[o[j]]),k,reorder=FALSE))/n
        # Identical proportions in all strata reproduce the same jump
        # exactly, even if the stratum masses do not sum to exactly one.
        cdf[j] <- if (all(f==f[1L])) f[1L] else sum(sw*f)/sum(sw)
    }
    x[o[ends[findInterval(probs,cdf[ends],left.open=TRUE)+1L]]]
}

# For numeric groups these labels are for display only. In particular,
# two distinct raw doubles may share the same default print format.
mdc_display <- function(x) {
    label <- as.character(x)
    if (is.numeric(x) && anyDuplicated(label[!duplicated(x)]))
        label <- sprintf("%.17g",x)
    label
}

mdc_quantiles <- function(b,w,probs,n,design=NULL) {
    lower <- mdc_weighted_quantile(b$left,w,probs,design)
    upper <- mdc_weighted_quantile(b$right,w,probs,design)
    data.frame(prob=probs,lower=lower,upper=upper,lower_open=TRUE,
               upper_closed=is.finite(upper),n=n)
}

mic_quantile_bounds <- function(bounds, probs=c(.5,.9), count=NULL) {
    mdc_probs(probs)
    if (!is.data.frame(bounds)) stop("Supply a data frame of MIC bounds.",call.=FALSE)
    w <- frequency_counts(count,nrow(bounds))
    at <- which(w>0)
    if (!length(at)) stop("Require positive frequency for quantile bounds.",call.=FALSE)
    b <- mdc_intervals(bounds,at)
    out <- mdc_quantiles(b,w[at],probs,sum(w[at]))
    out$mic <- pw_mic(out$lower,out$upper,pw_seen(b$left,b$right,out$lower,out$upper))
    structure(out,class=c("mic_quantile_bounds","data.frame"))
}

print.mic_quantile_bounds <- function(x, ..., row.names=FALSE) {
    # Columns or rows chosen by the user are shown as a plain table
    if (!all(c("prob","mic","n") %in% names(x)) || !nrow(x)) {
        print(as.data.frame(x),...,row.names=row.names)
        return(invisible(x))
    }
    pw_say(pw_list(paste(pw_quantile(x$prob),"is",pw_unit(x$mic)))," in ",pw_isolates(x$n[1L]),
           ", from the MICs alone.")
    for (v in pw_mic_notes(x$mic)) pw_say(v)
    cat("\n")
    tab <- data.frame(quantile=pw_quantile(x$prob),mic=x$mic,isolates=pw_number(x$n))
    names(tab)[2L] <- "MIC (mg/L)"
    pw_table(tab,...)
    invisible(x)
}

mdc_column <- function(data,name,role) {
    if (!is.character(name) || length(name)!=1L || is.na(name) ||
        !name %in% names(data))
        stop("Invalid ",role," column.",call.=FALSE)
    x <- data[[name]]
    if (!is.atomic(x) || !is.null(dim(x)))
        stop("Require one scalar ",role," value per row.",call.=FALSE)
    x
}

mdc_codes <- function(x,role) {
    v <- as.character(x)
    if (anyNA(v) || any(!nzchar(trimws(v))) ||
        (is.numeric(x) && any(!is.finite(x))))
        stop("Missing or non-finite ",role," in a positive-frequency analysis row.",call.=FALSE)
    v
}

# These weights condition on the observed group/stratum/cluster design.
# In cluster weighting the unit within a stratum is a cluster membership;
# each membership is weighted equally and its observations equally within it.
# A cluster shared across arms/strata is one independent unit for inference.
mic_distribution_contrast <- function(data, group, reference, comparison,
        thresholds, strata=NULL, cluster=NULL, count=NULL,
        weighting=c("isolate","cluster"), standardize=c("pooled","equal"),
        support=c("strict","overlap"), conf.level=.95, probs=c(.5,.9),
        adjustment=c("strata","overlap"), adjustment_formula=NULL,
        inference=c("hoeffding","adaptive","pinelis","count","cluster_bootstrap"),
        population_quantiles=NULL, n_boot=999L, seed=NULL,
        threshold_weights=NULL, intervals=NULL, cdf_intersection=FALSE)
    distribution_contrast(data,group,reference,comparison,thresholds,strata,cluster,count,
        weighting,standardize,support,conf.level,probs,adjustment,adjustment_formula,inference,
        population_quantiles,n_boot,seed,threshold_weights,intervals,cdf_intersection)

# keep_unit: a report has settled what the unit is, so one laboratory that is still named stays one,
# for example because its isolates were tested twice
distribution_contrast <- function(data, group, reference, comparison,
        thresholds, strata=NULL, cluster=NULL, count=NULL,
        weighting=c("isolate","cluster"), standardize=c("pooled","equal"),
        support=c("strict","overlap"), conf.level=.95, probs=c(.5,.9),
        adjustment=c("strata","overlap"), adjustment_formula=NULL,
        inference=c("hoeffding","adaptive","pinelis","count","cluster_bootstrap"),
        population_quantiles=NULL, n_boot=999L, seed=NULL,
        threshold_weights=NULL, intervals=NULL, cdf_intersection=FALSE, keep_unit=FALSE) {
    check_conf_level(conf.level)
    mdc_probs(probs)
    weighting <- match.arg(weighting)
    standardize <- match.arg(standardize)
    support <- match.arg(support)
    adjustment <- match.arg(adjustment)
    inference <- match.arg(inference)
    if (is.null(population_quantiles))
        population_quantiles <- !inference %in% c("hoeffding","cluster_bootstrap")
    if (inference=="cluster_bootstrap") {
        # The band covers the exceedance contrasts. Keeping the CDF family and
        # interval contrasts out of it means one documented error budget.
        if (is.null(cluster))
            stop("Cluster bootstrap bands require a cluster column.",call.=FALSE)
        if (isTRUE(population_quantiles) || isTRUE(cdf_intersection) || !is.null(intervals))
            stop("Cluster bootstrap bands cover the exceedance contrasts only: use population_quantiles=FALSE, cdf_intersection=FALSE and no interval contrasts.",
                 call.=FALSE)
    }
    if (!is.logical(cdf_intersection) || length(cdf_intersection)!=1L || is.na(cdf_intersection))
        stop("cdf_intersection must be TRUE or FALSE.")
    if (cdf_intersection && !isTRUE(population_quantiles))
        stop("CDF intersection requires population_quantiles=TRUE.")
    if (!is.logical(population_quantiles) || length(population_quantiles)!=1L || is.na(population_quantiles))
        stop("population_quantiles must be TRUE or FALSE.",call.=FALSE)
    if (adjustment=="strata" && !is.null(adjustment_formula))
        stop("adjustment_formula requires overlap adjustment.",call.=FALSE)
    if (adjustment=="overlap" && standardize!="pooled")
        stop("Overlap adjustment defines its own target; use standardize=\"pooled\".",call.=FALSE)
    if (adjustment=="overlap" && !is.null(adjustment_formula) && is.null(strata)) {
        if (!inherits(adjustment_formula,"formula")) stop("Invalid adjustment formula.",call.=FALSE)
        strata <- all.vars(adjustment_formula)
    }
    if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
        !is.data.frame(data$bounds) || nrow(data$bounds)!=nrow(data))
        stop("Supply a nonempty data frame with one bounds row per measurement.",call.=FALSE)
    if (!is_numeric_vector(thresholds) || !length(thresholds) ||
        any(!is.finite(thresholds) | thresholds<=0) || anyDuplicated(thresholds))
        stop("Supply distinct finite positive thresholds in mg/L.",call.=FALSE)
    ord_threshold <- order(thresholds)
    threshold_weights <- mdc_threshold_weights(thresholds,threshold_weights)[ord_threshold]
    thresholds <- thresholds[ord_threshold]
    valid_label <- function(x) is.atomic(x) && is.null(dim(x)) && length(x)==1L &&
        !is.na(x) && nzchar(trimws(as.character(x))) &&
        (!is.numeric(x) || is.finite(x))
    if (!valid_label(reference) || !valid_label(comparison) ||
        (if (is.numeric(reference) && is.numeric(comparison)) reference==comparison else
            identical(as.character(reference),as.character(comparison))))
        stop("Specify two distinct group labels, reference and comparison.",call.=FALSE)
    outcome <- c("bounds",".mic_row",attr(data,"mic_outcome_fields",exact=TRUE))
    if (length(intersect(c(group,strata,cluster,count),outcome)))
        stop("The MIC outcome, operator and source row cannot define the design.",call.=FALSE)
    gv <- mdc_column(data,group,"group")
    raw_levels <- if (is.numeric(gv) && is.numeric(reference) && is.numeric(comparison))
        unname(c(reference,comparison)) else c(as.character(reference),as.character(comparison))
    labels <- mdc_display(raw_levels)
    if (!is.null(strata) && (!is.character(strata) || anyNA(strata) ||
        anyDuplicated(strata) || group %in% strata))
        stop("strata must name distinct adjustment columns other than group.",call.=FALSE)
    if (length(intersect(count,c(group,strata,cluster))))
        stop("The frequency column cannot define groups, strata or clusters.",call.=FALSE)
    if (adjustment=="overlap" && length(intersect(strata,cluster)))
        stop("Use epidemiological covariates, not group, cluster, count or MIC, in adjustment.",call.=FALSE)
    if (weighting=="cluster" && is.null(cluster))
        stop("Cluster weighting requires a cluster column.",call.=FALSE)
    if (!is.null(cluster) && identical(cluster,group))
        stop("The cluster column cannot be the comparison group.",call.=FALSE)
    w0 <- frequency_counts(if (!is.null(count)) mdc_column(data,count,"count"),nrow(data))
    positive <- which(w0>0)
    if (!length(positive)) stop("Require positive frequency.",call.=FALSE)
    code <- mdc_codes(gv[positive],"group")
    if (is.numeric(gv) && is.character(raw_levels) &&
        anyDuplicated(as.character(unique(gv[positive]))))
        stop("Ambiguous numeric labels. Use raw numeric group values.",call.=FALSE)
    g0 <- match(if (is.numeric(raw_levels)) gv[positive] else code,raw_levels)
    chosen <- positive[!is.na(g0)]
    g <- g0[!is.na(g0)]
    if (!all(1:2 %in% g)) stop("Both comparison groups need positive frequency.",call.=FALSE)
    # Check all chosen rows before overlap restriction; no outcome-based exclusions.
    b <- mdc_intervals(data$bounds,chosen)
    n <- w0[chosen]
    id <- one <- NULL
    if (!is.null(cluster)) {
        every <- mdc_column(data,cluster,"cluster")
        cl <- every[chosen]
        mdc_codes(cl,"cluster")
        id <- match(cl,unique(cl))
        # one laboratory in the whole column is no unit: its isolates are
        if (!keep_unit && one_unit(every[positive]) && weighting!="cluster" && inference!="cluster_bootstrap") {
            one <- cluster
            id <- cluster <- NULL
        }
    }
    diagnostics <- NULL
    if (adjustment=="overlap") {
        design <- mdc_overlap_design(data[chosen,,drop=FALSE],g,n,id,strata,weighting,support,
                                     adjustment_formula)
        keep <- design$keep
        w <- design$w
        st <- design$strata
        diagnostics <- design$diagnostics
        single_stratum <- !length(strata)
    } else {
        if (length(strata)) {
            values <- lapply(strata,function(v) {
                x <- mdc_column(data,v,"stratum")[chosen]
                mdc_codes(x,"stratum")
                x
            })
            # Encode components separately; delimiters in labels cannot collide.
            keys <- lapply(values,function(x) match(x,sort(unique(x))))
            key <- do.call(paste,c(unname(keys),sep="/"))
        } else key <- rep("all",length(chosen))
        levels <- sort(unique(key),method="radix")
        s <- match(key,levels)
        cells <- lapply(seq_along(levels),function(j) lapply(1:2,function(a) which(s==j & g==a)))
        ns <- t(vapply(cells,function(pair) vapply(pair,function(i) sum(n[i]),numeric(1)),numeric(2)))
        units <- if (weighting=="isolate") ns else
            t(vapply(cells,function(pair) vapply(pair,function(i)
                as.numeric(length(unique(id[i]))),numeric(1)),numeric(2)))
        common <- rowSums(ns>0)==2L
        if (!any(common)) stop("No common stratum support between groups.",call.=FALSE)
        if (support=="strict" && any(!common))
            stop("Incomplete common stratum support. Choose an explicit overlap target or revise the strata.",call.=FALSE)
        sw <- numeric(length(levels))
        mass <- if (standardize=="pooled") rowSums(units)[common] else rep(1,sum(common))
        sw[common] <- mass/sum(mass)
        w <- numeric(length(chosen))
        for (j in which(common)) for (a in 1:2) {
            i <- cells[[j]][[a]]
            if (weighting=="isolate") {
                w[i] <- sw[j]*n[i]/ns[j,a]
            } else {
                k <- match(id[i],unique(id[i]))
                totals <- as.vector(rowsum(n[i],k,reorder=FALSE))
                w[i] <- sw[j]/units[j,a]*n[i]/totals[k]
            }
        }
        st <- data.frame(stratum_id=seq_along(levels),n_reference=ns[,1L],
            n_comparison=ns[,2L],units_reference=units[,1L],units_comparison=units[,2L],
            supported=common,weight=sw)
        if (length(strata)) {
            first <- chosen[match(levels,key)]
            covariates <- data[first,strata,drop=FALSE]
            names(covariates) <- paste0("stratum_",names(covariates))
            rownames(covariates) <- NULL
            st <- cbind(st,covariates)
        }
        keep <- common[s]
        single_stratum <- sum(common)==1L
    }
    row_status <- rep("zero_frequency",nrow(data))
    row_status[positive] <- "outside_groups"
    row_status[chosen] <- "outside_common_support"
    row_status[chosen[keep]] <- "mdc"
    n_excluded <- sum(n[!keep])
    rows <- chosen[keep]
    b <- b[keep,,drop=FALSE]
    n <- n[keep]
    w <- w[keep]
    g <- g[keep]
    if (!is.null(id)) id <- id[keep]
    # The same design weights apply to every measurement contrast and
    # every CDF endpoint. No outcome-dependent choice of method or weights.
    # Compare in the recorded scale. Exponentiation can move a decimal
    # panel endpoint across its own threshold by a rounding error.
    score_bounds <- b
    cutoffs <- thresholds
    if (identical(attr(data$bounds,"scale",exact=TRUE),"log2")) {
        score_bounds <- data$bounds[rows,c("left","right"),drop=FALSE]
        cutoffs <- log2(thresholds)
        if (anyDuplicated(cutoffs))
            stop("Thresholds coincide on the log2 scale.",call.=FALSE)
    }
    bands <- if (!is.null(intervals)) mic_bands(numeric(),intervals)
    # The distribution-free bound serves the bootstrap as its fallback and keeps
    # the design record (weight mass, Bonferroni budget) identical either way.
    band_inference <- if (inference=="cluster_bootstrap") "pinelis" else inference
    band <- mdc_infer_bands(score_bounds,w,n,g,id,cutoffs,threshold_weights,conf.level,
                            band_inference,population_quantiles,bands,
                            identical(attr(data$bounds,"scale",exact=TRUE),"log2"),cdf_intersection,
                            count_design=mdc_count_design(st,adjustment,standardize,id))
    band$budget$threshold <- thresholds
    range_square_sum <- band$range_square_sum
    margin <- band$margin
    a <- g==1L
    z <- g==2L
    clamp <- function(x) pmax(0,pmin(1,x))
    curve <- t(vapply(cutoffs,function(t) {
        lo <- score_bounds$left>=t
        hi <- score_bounds$right>t
        c(sum(w[a]*lo[a]),sum(w[a]*hi[a]),sum(w[z]*lo[z]),sum(w[z]*hi[z]))
    },numeric(4)))
    curve[] <- clamp(curve)
    dl <- curve[,3L]-curve[,2L]
    du <- curve[,4L]-curve[,1L]
    identified <- vapply(cutoffs,function(t)
        !any(score_bounds$left<t & score_bounds$right>t),logical(1))
    ci_lower <- band$table$ci_lower
    ci_upper <- band$table$ci_upper
    boot <- NULL
    if (inference=="cluster_bootstrap") {
        key <- as.character(mdc_column(data,cluster,"cluster"))
        at <- which(!is.na(key))
        groups <- split(at,factor(key[at],levels=unique(key[at])))
        arguments <- list(group=group,reference=reference,comparison=comparison,
            thresholds=thresholds,strata=strata,cluster=cluster,count=count,
            weighting=weighting,standardize=standardize,support=support,
            conf.level=conf.level,probs=probs,adjustment=adjustment,
            adjustment_formula=adjustment_formula,inference="hoeffding",
            population_quantiles=FALSE)
        refit <- function(resampled,label) {
            d <- data[resampled,,drop=FALSE]
            d[[cluster]] <- label
            out <- do.call(mic_distribution_contrast,c(list(data=d),arguments))$table
            as.matrix(out[,c("delta_lower","delta_upper")])
        }
        unit <- mdc_units(w,n,g,id)
        fallback <- function(i,alpha_i) {
            lo <- score_bounds$left>=cutoffs[i]
            hi <- score_bounds$right>cutoffs[i]
            c(max(-1,mdc_lower_bound(unit$aggregate(z*lo-a*hi),unit$A,unit$C,unit$mult,alpha_i/2,"pinelis")),
              min(1,-mdc_lower_bound(unit$aggregate(a*lo-z*hi),unit$C,unit$A,unit$mult,alpha_i/2,"pinelis")))
        }
        boot <- mdc_cluster_band(refit,groups,cbind(dl,du),conf.level,threshold_weights,
                                 fallback,n_boot,seed)
        ci_lower <- boot$table$ci_lower
        ci_upper <- boot$table$ci_upper
        band$inference_used <- "cluster_bootstrap"
        band$budget$contrast <- (1-conf.level)*boot$bootstrap_share
        band$budget$fallback <- (1-conf.level)*(1-boot$bootstrap_share)*threshold_weights
    }
    tab <- data.frame(threshold=thresholds,reference_lower=curve[,1L],
        reference_upper=curve[,2L],comparison_lower=curve[,3L],
        comparison_upper=curve[,4L],delta_lower=dl,delta_upper=du,
        identified=identified,ci_lower=ci_lower,ci_upper=ci_upper,
        direction=ifelse(ci_lower>0,"increase",ifelse(ci_upper<0,"decrease","unresolved")))
    if (!is.null(boot)) tab$band_source <- boot$source
    # These are descriptive weighted sample quantile bounds, not population CIs.
    qs <- do.call(rbind,lapply(1:2,function(a) {
        i <- g==a
        # Preserve exact counts also when splitting the sample into
        # strata has left each observation with the same design weight.
        uniform <- adjustment=="strata" && weighting=="isolate" &&
            (single_stratum || all(sw[common]==ns[common,a]/sum(ns[common,a])))
        qw <- if (uniform) n[i] else w[i]
        design <- if (!uniform && adjustment=="strata" && weighting=="isolate")
            list(freq=n[i],stratum=s[keep][i],sw=sw)
        data.frame(group=labels[a],mdc_quantiles(b[i,,drop=FALSE],qw,probs,sum(n[i]),design))
    }))
    rownames(qs) <- NULL
    cl_count <- function(i) if (is.null(id)) NA_integer_ else length(unique(id[i]))
    pop <- if (population_quantiles) mdc_population_result(tab,band$table,labels,probs,conf.level) else NULL
    # Aggregate shared identifiers separately within each arm for ESS.
    units <- mdc_units(w,n,g,id)
    ess <- data.frame(reference=1/sum(units$mult*units$A^2),
        comparison=1/sum(units$mult*units$C^2),
        max_reference_weight=max(units$A),max_comparison_weight=max(units$C))
    ans <- structure(list(table=tab,effective_units=ess,quantiles=qs,cdf=pop$cdf,population_quantiles=pop$quantiles,
        population_ratios=pop$ratios,strata=st,group=group,reference=labels[1L],
        comparison=labels[2L],weighting=weighting,standardize=standardize,support=support,
        adjustment=adjustment,adjustment_diagnostics=diagnostics,inference=inference,cluster=cluster,one_unit=one,
        conf.level=conf.level,margin=margin,hoeffding_margin=margin,
        range_square_sum=range_square_sum,confidence_budget=band$budget,bootstrap=boot,
        raw_levels=raw_levels,cdf_intersection=cdf_intersection,intersection=band$intersection,
        inference_used=band$inference_used,
        method=mdc_method(inference,band$inference_used,cdf_intersection),
        target=if(adjustment=="overlap")
            "Difference of arm-specific overlap-weighted expected MIC exceedance probabilities, conditional on observed design"
            else "Fixed-design standardized expected MIC exceedance difference (comparison minus reference)",
        n=sum(n),n_reference=sum(n[a]),n_comparison=sum(n[z]),
        n_input=sum(w0),n_outside_groups=sum(w0[positive[is.na(g0)]]),n_excluded=n_excluded,
        n_clusters=cl_count(rep(TRUE,length(g))),n_reference_clusters=cl_count(a),
        n_comparison_clusters=cl_count(z),n_shared_clusters=if (is.null(id)) NA_integer_ else
            length(intersect(id[a],id[z])),rows=rows,row_weights=w,group_index=g,row_status=row_status),
        class="mic_distribution_contrast")
    if (!is.null(bands)) {
        ans$intervals <- if (nrow(bands)) band$intervals else bands
        if (nrow(bands)) ans$method <- paste(ans$method,"including interval contrasts")
    }
    ans
}

# Words and numbers shared by the printed results of the comparisons with limits
# for all concentrations together. They read stored results only.
mdc_say <- function(...) writeLines(strwrap(paste0(...),width=getOption("width",80L),exdent=2L))

mdc_list <- function(v) {
    v <- vapply(v,function(u) if (is.numeric(u)) format(u,digits=10L,scientific=FALSE) else as.character(u),character(1),USE.NAMES=FALSE)
    if (length(v)<2L) v else paste(paste(v[-length(v)],collapse=", "),"and",v[length(v)])
}

mdc_value <- function(v,sign=FALSE) {
    # adding zero turns a rounded -0 into 0
    v <- round(v,1)+0
    ifelse(is.na(v),"-",sprintf(if (sign) "%+.1f" else "%.1f",v))
}

# One value, or the range that the plates leave open
mdc_span <- function(lo,hi,sign=FALSE) {
    a <- mdc_value(lo,sign)
    b <- mdc_value(hi,sign)
    ifelse(a==b,a,paste(a,"to",b))
}

# Limits: one so close to zero that it rounds to it keeps its side of zero
mdc_ends <- function(lo,hi) {
    one <- function(v) {
        near <- !is.na(v) & abs(v)<.05 & abs(v)>1e-6
        out <- mdc_value(v,TRUE)
        out[near] <- vapply(v[near],function(u) sprintf("%+.*f",as.integer(-floor(log10(abs(u)))),u),character(1))
        out
    }
    a <- one(lo)
    b <- one(hi)
    ifelse(a==b,a,paste(a,"to",b))
}

mdc_share <- function(lo,hi) {
    a <- mdc_value(100*lo)
    b <- mdc_value(100*hi)
    ifelse(a==b,paste0(a,"%"),paste0("between ",a,"% and ",b,"%"))
}

mdc_p <- function(p) ifelse(is.na(p),"p not available",ifelse(p<1e-4,"p < 0.0001",
    paste("p =",vapply(p,function(u) format(signif(u,2),scientific=FALSE),character(1)))))

# An MIC50 as a laboratory writes it: the upper end of one twofold step, or the open side
mdc_mic <- function(lower,upper) {
    fmt <- function(v) vapply(v,function(u) format(u,digits=10L,scientific=FALSE),character(1))
    step <- lower>0 & is.finite(upper) & upper/lower<2.2
    ifelse(is.na(lower) | is.na(upper),"-",ifelse(lower==0 & is.infinite(upper),"not known",
        ifelse(is.infinite(upper),paste0(">",fmt(lower)),
        ifelse(lower==0,paste0("<=",fmt(upper)),
        ifelse(step,fmt(upper),paste0(">",fmt(lower)," to ",fmt(upper)))))))
}

# A number with its noun
mdc_count <- function(n,one="isolate",more=paste0(one,"s")) paste(n,if (n==1) one else more)

# Headings of a table: the names of the groups, or their roles when long names would break it
mdc_heads <- function(reference,comparison)
    if (max(nchar(c(reference,comparison)))<=22L) c(reference,comparison) else c("reference","comparison")

mdc_heads_note <- function(reference,comparison)
    if (!identical(mdc_heads(reference,comparison),c(reference,comparison)))
        mdc_say("reference: ",reference,"; comparison: ",comparison,".")

# Which units are independent when the user named a column for them
mdc_unit_text <- function(n,shared,unit) {
    if (n==1L) return(paste0("All isolates have one value of the column ",unit,
        ", the independent unit, so the limits cannot say what other values would give."))
    paste0("The independent units are the ",n," values of the column ",unit,", not the isolates; ",
        if (shared==1L) "1 of them has" else paste(if (shared==n) "all" else if (shared==0L) "none" else shared,"of them have"),
        " isolates in both groups.")
}

# What the groups are compared within: one column, or each combination of several
mdc_each <- function(by) if (length(by)>1L) paste("combination of",mdc_list(by)) else by

# The tested concentrations that take no part in a comparison, or NULL. by: the columns
# within which the plates have to agree.
mdc_left_out <- function(tested,compared,by=NULL) {
    left <- setdiff(tested,compared)
    if (!length(left)) return(NULL)
    paste0("Only ",length(compared)," of the ",length(tested)," tested concentrations (",mdc_list(compared)," mg/L) ",
        if (length(by)) paste("can be compared within one",mdc_each(by)) else
            paste(if (length(compared)==1L) "is" else "are","on every plate and compared here"),
        ". Left out: ",mdc_list(left)," mg/L; a change there does not appear below.")
}

mdc_result <- function(direction) unname(c(increase="higher",decrease="lower",unresolved="not shown",
    unavailable="no limits")[direction])

# The answer in words: every change that the limits show, one sentence for each pair of
# groups and direction, or the largest measured change when they show none.
mdc_answer <- function(t,reference=t$reference,comparison=t$comparison,most=6L) {
    t$from <- as.character(reference)
    t$to <- as.character(comparison)
    middle <- abs(t$delta_lower+t$delta_upper)/2
    widest <- pmax(abs(t$delta_lower),abs(t$delta_upper))
    surest <- pmax(0,t$delta_lower,-t$delta_upper)
    # the plates can leave a range, so the largest change is not always certain
    largest <- function(i) {
        j <- i[which.max(middle[i])]
        list(row=j,sure=all(surest[j]>=widest[setdiff(i,j)]-1e-9))
    }
    figures <- function(j) sprintf("%s percentage points, limits %s",
        mdc_span(100*t$delta_lower[j],100*t$delta_upper[j],TRUE),mdc_ends(100*t$ci_lower[j],100*t$ci_upper[j]))
    limited <- which(t$direction!="unavailable")
    if (!length(limited)) return("No limits are available for these concentrations, because they are not among the concentrations of the review.")
    shown <- limited[t$direction[limited]!="unresolved"]
    # the same concentration can stand on two grids
    shown <- shown[!duplicated(t[shown,c("from","to","threshold","direction")])]
    if (!length(shown)) {
        z <- largest(limited)
        j <- z$row
        pairs <- nrow(unique(t[limited,c("from","to")]))
        # the same percentages in every row: there is no largest change to name
        if (all(widest[limited]<1e-12)) return(paste0("The percentage of isolates above ",if (length(limited)==1L)
            paste(mdc_list(t$threshold[j]),"mg/L") else "each concentration"," is the same in ",
            if (pairs>1L) "all groups" else paste(t$to[j],"and",t$from[j]),"."))
        numbers <- sprintf("%s of the isolates in %s and %s in %s (%s).",mdc_share(t$comparison_lower[j],t$comparison_upper[j]),
            t$to[j],mdc_share(t$reference_lower[j],t$reference_upper[j]),t$from[j],figures(j))
        if (length(limited)==1L) return(paste0("The limits of the change above ",mdc_list(t$threshold[j])," mg/L include no change: ",numbers))
        return(sprintf("%s The largest change %s above %s mg/L: %s",
            paste0("At every concentration",if (pairs>1L) " and for every pair of groups"," the limits include no change."),
            if (z$sure) "is" else "may be",mdc_list(t$threshold[j]),numbers))
    }
    parts <- split(shown,factor(paste(match(t$from[shown],unique(t$from)),match(t$to[shown],unique(t$to)),t$direction[shown]),
        unique(paste(match(t$from[shown],unique(t$from)),match(t$to[shown],unique(t$to)),t$direction[shown]))))
    lines <- vapply(parts,function(i) {
        z <- largest(i)
        j <- z$row
        sprintf("The percentage of isolates above %s mg/L is %s in %s than in %s%s (%s against %s, %s).",
            mdc_list(t$threshold[i]),mdc_result(t$direction[j]),t$to[j],t$from[j],
            if (length(i)>1L) sprintf("; the largest change %s above %s mg/L",if (z$sure) "is" else "may be",mdc_list(t$threshold[j])) else "",
            mdc_share(t$comparison_lower[j],t$comparison_upper[j]),mdc_share(t$reference_lower[j],t$reference_upper[j]),figures(j))
    },character(1),USE.NAMES=FALSE)
    if (length(lines)>most) lines <- c(lines[seq_len(most)],"The other changes that the limits show are in the table.")
    rest <- sum(!duplicated(t[limited,c("from","to","threshold")]))-nrow(unique(t[shown,c("from","to","threshold")]))
    c(lines,if (rest>0L) sprintf("The limits of the other %s include no change.",
        if (rest==1L) "comparison" else paste(rest,"comparisons")))
}

# Why a change can be missing here and present in the scan
mdc_family_note <- function(conf.level,thresholds,pairs=1L,intervals=0L,both=FALSE,drawn=FALSE) {
    every <- function(n,one,more) if (n==1L) paste("the",one) else paste(if (n==2L) "both" else paste("all",n),more)
    what <- c(if (thresholds>1L) every(thresholds,"concentration","concentrations"),
              if (intervals>0L) every(intervals,"interval of MICs","intervals of MICs"),
              if (pairs>1L) every(pairs,"pair of groups","pairs of groups"),if (both) "the MIC50 and MIC90 of each group")
    # limits from drawn clusters for one concentration are neither joint nor free of assumptions
    if (!length(what) && drawn) return(paste0("The ",format(100*conf.level),"% limits hold for this one concentration; ",
        "mic_cutoff_scan() is the test of whether the groups differ over the whole plate."))
    sprintf(paste("The %s%% limits %s and are therefore wide, so a change can be real although its limits include no change;",
        "mic_cutoff_scan() is the test of whether the groups differ."),format(100*conf.level),
        if (length(what)) paste("hold for",mdc_list(what),"together") else "assume nothing about the distribution of the MICs")
}

# Which percentages are compared: those of the isolates, or weighted ones
mdc_weight_note <- function(strata,weighting="isolate",adjustment="strata",cluster=NULL,balanced=NULL) {
    unit <- if (is.null(cluster)) "cluster" else cluster
    by <- sub("^stratum_","",setdiff(grep("^stratum_",names(strata),value=TRUE),"stratum_id"))
    one <- if (length(by)>1L) paste("combination of",mdc_list(by)) else by
    note <- if (identical(adjustment,"overlap"))
        paste0("The percentages are weighted to make the two groups alike in ",
            if (length(balanced)) mdc_list(balanced) else "the other columns"," (overlap weights)")
    else if (length(by) && nrow(strata)>1L) sprintf("The percentages are weighted: each %s has the same weight in both groups",one)
    if (identical(weighting,"cluster")) note <- paste0(if (is.null(note)) "The percentages are weighted: " else paste0(note,", and "),
        "each ",unit," counts the same within its group, whatever its number of isolates")
    if (!is.null(note)) paste0(note,". They can differ from the percentages of all isolates taken together.")
}

mdc_show <- function(t,reference,comparison) {
    out <- data.frame(above_mg_L=t$threshold,a=paste0(mdc_span(100*t$reference_lower,100*t$reference_upper),"%"),
        b=paste0(mdc_span(100*t$comparison_lower,100*t$comparison_upper),"%"),
        change_pp=mdc_span(100*t$delta_lower,100*t$delta_upper,TRUE),
        limits_pp=mdc_ends(100*t$ci_lower,100*t$ci_upper),change=mdc_result(t$direction))
    names(out)[2:3] <- mdc_heads(reference,comparison)
    out
}

mdc_print_table <- function(t,reference,comparison,...) {
    cat("Percentage of isolates above each concentration\n")
    print(mdc_show(t,reference,comparison),row.names=FALSE,...)
    mdc_heads_note(reference,comparison)
    heads <- mdc_heads(reference,comparison)
    mdc_say("change_pp: ",heads[2L]," minus ",heads[1L]," in percentage points; limits_pp: its limits.",
        if (any(t$delta_lower!=t$delta_upper)) " A range stands where the plates do not decide on which side of the concentration an isolate lies.")
}

mdc_print_mic <- function(q) {
    cat("From the MICs alone (mg/L)\n")
    v <- lapply(unique(q$prob),function(p) {
        i <- q[q$prob==p,]
        mdc_mic(i$lower,i$upper)
    })
    names(v) <- paste0("MIC",format(100*unique(q$prob),trim=TRUE))
    groups <- as.character(unique(q$group))
    if (length(groups)==2L) groups <- mdc_heads(groups[1L],groups[2L])
    print(data.frame(group=groups,v,check.names=FALSE),row.names=FALSE)
}

# Limits of MIC50, MIC90 and of their ratio, from the limits of both distributions
mdc_print_quantiles <- function(q,ratios,conf.level) {
    cat("Limits (",format(100*conf.level),"%) of the MIC50 and MIC90 of each group and of their ratio\n",sep="")
    groups <- unique(q$group)
    side <- function(g) {
        i <- q[q$group==g,]
        ifelse(i$lower==0 & is.infinite(i$upper),"none",ifelse(i$lower==0,paste("up to",i$upper),
            ifelse(is.infinite(i$upper),paste("above",i$lower),paste("above",i$lower,"to",i$upper))))
    }
    times <- ifelse(ratios$ratio_lower==0 & is.infinite(ratios$ratio_upper),"none",
        ifelse(ratios$ratio_lower==0,paste("below",signif(ratios$ratio_upper,3)),
        ifelse(is.infinite(ratios$ratio_upper),paste("above",signif(ratios$ratio_lower,3)),
            paste(signif(ratios$ratio_lower,3),"to",signif(ratios$ratio_upper,3)))))
    out <- data.frame(paste0("MIC",format(100*ratios$prob,trim=TRUE)),side(groups[1L]),side(groups[2L]),times)
    names(out) <- c("",mdc_heads(as.character(groups[1L]),as.character(groups[2L])),"ratio")
    print(out,row.names=FALSE)
    if (any(times=="none")) cat("none: the MICs set no limit.\n")
}

print.mic_distribution_contrast <- function(x,...) {
    mdc_say("MICs in ",x$comparison," compared with ",x$reference)
    for (s in mdc_answer(x$table,x$reference,x$comparison)) mdc_say(s)
    mdc_say(mdc_family_note(x$conf.level,nrow(x$table),1L,nrow_or_zero(x$intervals),!is.null(x$population_ratios),
        identical(x$inference,"cluster_bootstrap")))
    mdc_print_table(x$table,x$reference,x$comparison,...)
    mdc_print_mic(x$quantiles)
    if (!is.null(x$population_ratios)) mdc_print_quantiles(x$population_quantiles,x$population_ratios,x$conf.level)
    mdc_print_design(x)
    invisible(x)
}

plot.mic_distribution_contrast <- function(x,...) {
    t <- x$table
    shown <- c("delta_lower","delta_upper","ci_lower","ci_upper")
    t[shown] <- lapply(t[shown],function(v) 100*v)
    span <- max(1,abs(unlist(t[shown])),na.rm=TRUE)
    given <- list(...)
    base <- list(t$threshold,t$delta_lower,type="n",log="x",ylim=c(-span,span),xaxt="n",xlab="MIC (mg/L)",
        ylab=sprintf("%s minus %s: isolates with a higher MIC (percentage points)",x$comparison,x$reference))
    do.call(graphics::plot,c(base[!names(base) %in% names(given) | names(base)==""],given))
    if (is.null(given$xaxt)) graphics::axis(1,at=t$threshold,labels=format(t$threshold,trim=TRUE,drop0trailing=TRUE))
    graphics::abline(h=0,lty=2)
    graphics::segments(t$threshold,t$ci_lower,t$threshold,t$ci_upper,col="grey50",lwd=1)
    graphics::segments(t$threshold,t$delta_lower,t$threshold,t$delta_upper,lwd=3)
    i <- t$identified
    graphics::points(t$threshold[i],t$delta_lower[i],pch=19)
    invisible(x)
}

# How the limits are calculated, for the methods part of a report
mdc_limits_word <- function(used,requested=used,unit="cluster") {
    word <- switch(used,hoeffding="Hoeffding's inequality",adaptive="e-values",
        pinelis="the inequalities of Hoeffding and Pinelis",count="the numbers of isolates (Hoeffding 1956)",
        cluster_bootstrap=sprintf("drawing the values of %s again, each with all its isolates",unit),used)
    paste0("The limits come from ",word,if (used!="cluster_bootstrap") " and assume nothing about the distribution of the MICs",".",
        if (identical(requested,"count") && used!="count") " The method for numbers of isolates needs two groups of equal size without clusters, so it was not used.")
}

mdc_print_design <- function(x) {
    unit <- if (is.null(x$cluster)) "cluster" else x$cluster
    mdc_say(x$n," isolates: ",x$n_reference," in ",x$reference," and ",x$n_comparison," in ",x$comparison,".",
        if (x$n_excluded>0) paste0(" Left out: ",mdc_count(x$n_excluded)," without a counterpart in the other group."),
        if (x$n_outside_groups>0) paste0(" Isolates of other groups, not compared here: ",x$n_outside_groups,"."))
    if (!is.null(note <- mdc_weight_note(x$strata,x$weighting,x$adjustment,x$cluster,
        mdc_balanced_columns(x$adjustment_diagnostics)))) mdc_say(note)
    if (!is.null(x$one_unit)) mdc_say(one_unit_words(x$one_unit))
    else if (is.na(x$n_clusters)) mdc_say("Every isolate counts as independent.")
    else mdc_say(mdc_unit_text(x$n_clusters,x$n_shared_clusters,unit))
    # unequal weights leave less information than the number of isolates suggests
    size <- if (is.na(x$n_clusters)) c(x$n_reference,x$n_comparison) else c(x$n_reference_clusters,x$n_comparison_clusters)
    ess <- c(x$effective_units$reference,x$effective_units$comparison)
    if (length(size)==2L && any(ess<.95*size)) mdc_say("With these weights the groups carry as much information as ",
        round(ess[1L])," and ",round(ess[2L])," equally weighted ",if (is.na(x$n_clusters)) "isolates" else paste("values of",unit),".")
    if (!is.null(x$bootstrap)) {
        b <- x$bootstrap
        if (b$successful<b$requested) mdc_say(b$successful," of ",b$requested," draws could be calculated.")
        if (any(b$source!="cluster_bootstrap")) mdc_say("At ",sum(b$source!="cluster_bootstrap")," of ",length(b$source),
            " concentrations the draws did not differ; the limits there assume nothing about the distribution of the MICs.")
    }
    used <- if (is.null(x$inference_used)) x$inference else x$inference_used
    mdc_say(mdc_limits_word(used,x$inference,unit))
    mdc_print_balance(x$adjustment_diagnostics)
}
