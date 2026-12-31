# Use the same organism-drug and measurement identity review as the AFT report.
# The two estimands are deliberately separate: AFT is conditional on a profile;
# MDC standardizes over common observed strata, with explicit design weights.
mic_distribution_report <- function(imported, formula, profiles, organism, antibiotic,
        strata=NULL, thresholds=NULL, cluster=NULL, count=imported$count_column,
        weighting=c("isolate","cluster"), standardize=c("pooled","equal"),
        support=c("strict","overlap"), conf.level=.95, probs=c(.5,.9),
        aft=TRUE, dist=c("loglogistic","lognormal","weibull"),
        uncertainty=if (is.null(cluster)) "model" else "cluster_jackknife_t",
        n_boot=0L, seed=NULL, exclude=NULL, organism_col=NULL, antibiotic_col=NULL,
        single_pair=FALSE, median_breaks_log2=NULL,
        adjustment=c("strata","overlap"), adjustment_formula=NULL,
        inference=c("hoeffding","adaptive","pinelis","count"), population_quantiles=NULL,
        threshold_weights=NULL, cdf_intersection=FALSE) {
    adjustment <- match.arg(adjustment)
    inference <- match.arg(inference)
    if (is.null(population_quantiles)) population_quantiles <- inference!="hoeffding"
    if (!inherits(formula,"formula") || length(formula)!=3L ||
        !identical(formula[[2L]],as.name("bounds")) || "." %in% all.names(formula))
        stop("Use bounds as the response and name the predictors explicitly.",call.=FALSE)
    variables <- all.vars(formula[[3L]])
    if (!is.data.frame(profiles) || nrow(profiles)!=2L || anyDuplicated(names(profiles)) ||
        !setequal(names(profiles),variables) || anyNA(profiles))
        stop("Provide two complete rows with the formula predictors.",call.=FALSE)
    different <- variables[vapply(profiles[variables],function(v)
        if (is.numeric(v)) v[1L]!=v[2L] else
            !identical(as.character(v[1L]),as.character(v[2L])),logical(1))]
    if (length(different)!=1L)
        stop("MDC requires profiles differing in exactly one comparison variable.",call.=FALSE)
    group <- different
    if (is.null(strata)) strata <- setdiff(variables,group)
    if (!is.character(strata) || anyNA(strata) || anyDuplicated(strata) || group %in% strata)
        stop("strata must name distinct adjustment columns other than group.")
    if (!is.logical(aft) || length(aft)!=1L || is.na(aft))
        stop("aft must be TRUE or FALSE.",call.=FALSE)
    label <- function(x) is.character(x) && length(x)==1L && !is.na(x) && nzchar(trimws(x))
    if (!label(organism) || !label(antibiotic)) stop("Name the organism and antibiotic.")
    data <- imported$data
    if (!is.data.frame(data) || !all(c("bounds",".mic_row") %in% names(data)) ||
        !is.data.frame(imported$problems) || anyDuplicated(data$.mic_row))
        stop("Supply the result of import_mic_table().",call.=FALSE)
    if (!all(c(variables,strata) %in% names(data))) stop("Unknown predictor or stratum column.")
    for (column in list(count,cluster)) if (!is.null(column))
        mdc_column(data,column,"count or cluster")
    # Older imports only stored the value field as the first input.
    outcomes <- imported$outcome_fields
    if (is.null(outcomes)) outcomes <- imported$input_fields[1L]
    if (length(intersect(c(variables,strata,cluster,count),c(outcomes,"bounds",".mic_row"))))
        stop("Do not use the MIC outcome, its operator or source row as a design variable.",call.=FALSE)
    if (is.null(antibiotic_col)) antibiotic_col <- imported$antibiotic_col
    reviewed <- review_mic_cohort(imported,organism,antibiotic,organism_col,antibiotic_col,
        single_pair,count,exclude,unique(c(variables,strata)),cluster,model_based=FALSE)
    data <- reviewed$data
    # One laboratory is no unit: its isolates are, unless one was tested more than once or a
    # method that counts laboratories is asked for.
    one <- NULL
    if (!is.null(cluster) && !reviewed$paired && one_unit(data[[cluster]]) && !identical(weighting[1L],"cluster") &&
        isTRUE(n_boot==0) && (missing(uncertainty) || identical(uncertainty,"model"))) {
        one <- cluster
        cluster <- NULL
    }
    chosen <- if(is.numeric(data[[group]]) && is.numeric(profiles[[group]]))
        data[[group]] %in% profiles[[group]] else
        as.character(data[[group]]) %in% as.character(profiles[[group]])
    panels <- unique(as.character(data[[imported$panel_column]][chosen]))
    grids <- imported$panels[panels]
    if (is.null(thresholds)) {
        thresholds <- sort(unique(unlist(grids,use.names=FALSE)))
        if (!length(thresholds)) stop("Supply prespecified thresholds or documented panels.")
    }
    # Optional fixed 80/20 allocation based on documentation, never MIC outcomes.
    if (identical(threshold_weights,"panel")) {
        if (!length(grids) || any(lengths(grids)==0L))
            stop("Document every comparison panel for panel-based threshold weights.")
        shared <- thresholds %in% Reduce(intersect,grids)
        threshold_weights <- if (any(shared) && any(!shared))
            ifelse(shared,.8/sum(shared),.2/sum(!shared)) else rep(1,length(thresholds))
    }
    distribution <- distribution_contrast(data,group,profiles[[group]][1L],
        profiles[[group]][2L],thresholds,strata,cluster,count,weighting,
        standardize,support,conf.level,probs,adjustment=adjustment,
        adjustment_formula=adjustment_formula,inference=inference,
        population_quantiles=population_quantiles,threshold_weights=threshold_weights,
        cdf_intersection=cdf_intersection,keep_unit=TRUE)
    audit <- reviewed$audit
    eligible <- which(audit$stage=="eligible")
    audit$stage[eligible] <- distribution$row_status
    audit$reason[eligible] <- ifelse(distribution$row_status=="mdc","",
        ifelse(distribution$row_status=="outside_groups","Not a requested comparison group.",
               "Outside common stratum support."))
    distribution$source_rows <- data$.mic_row[distribution$rows]
    distribution$one_unit <- one
    if (!is.null(distribution$adjustment_diagnostics))
        distribution$adjustment_diagnostics$source_rows <- distribution$source_rows
    retained <- data[distribution$rows,,drop=FALSE]
    aligned <- adjustment=="overlap" || population_quantiles || inference!="hoeffding"
    # Keep the original API/cohort for legacy calls. New analysis modes use
    # the same reviewed cohort and weighted target for the marginal AFT output.
    aft_exclude <- exclude
    if (aligned) {
        omitted <- setdiff(data$.mic_row,retained$.mic_row)
        if (length(omitted)) aft_exclude <- c(exclude,stats::setNames(
            rep("Outside retained MDC comparison design",length(omitted)),as.character(omitted)))
    }
    dist <- match.arg(dist)
    fit <- NULL
    status <- "not_requested"
    message <- ""
    marginal <- NULL
    marginal_status <- "not_requested"
    marginal_message <- ""
    if (aft) {
        fit <- tryCatch(mic_contrast_report(imported,formula,profiles,organism,antibiotic,
            dist=dist,uncertainty=uncertainty,cluster=cluster,count=count,n_boot=n_boot,
            seed=seed,conf.level=conf.level,exclude=aft_exclude,organism_col=organism_col,
            antibiotic_col=antibiotic_col,single_pair=single_pair,
            median_breaks_log2=median_breaks_log2),error=identity)
        if (inherits(fit,"error")) {
            message <- conditionMessage(fit)
            status <- "error"
            fit <- NULL
        } else if (any(is.finite(fit$table$ratio))) {
            status <- "ok"
        } else {
            status <- "unavailable"
            message <- paste(unique(fit$table$reason),collapse="; ")
        }
    }
    if (aft && aligned) {
        marginal_status <- "unavailable"
        marginal_message <- message
        if (!is.null(fit) && !is.null(fit$comparison$models[[dist]])) {
            marginal <- tryCatch(mdc_aft_marginal(fit,retained,distribution,dist,conf.level),error=identity)
            if (inherits(marginal,"error")) {
                marginal_message <- conditionMessage(marginal)
                marginal <- NULL
            } else {
                marginal_status <- if(all(marginal$status=="ok")) "ok" else "uncertainty_unavailable"
                marginal_message <- paste(unique(marginal$reason[nzchar(marginal$reason)]),collapse="; ")
            }
        }
    }
    # Freeze the requested formula even without an AFT fit. Predictor names
    # alone do not distinguish interactions, offsets and transformations.
    coding <- prediction_coding(retained[variables])
    structure(list(organism=organism,antibiotic=antibiotic,distribution=distribution,
        aft=fit,aft_status=status,aft_message=message,aft_marginal=marginal,
        aft_marginal_status=marginal_status,aft_marginal_message=marginal_message,row_audit=audit,
        analysis_data=retained,
        design=list(panels=imported$panels,panel=imported$panel_column,
                    predictors=variables,strata=strata,cluster=cluster,one_unit=one,count=count,
                    terms=stats::terms(formula),contrasts=coding$contrasts,xlevels=coding$xlevels,
                    lab=imported$measurement$lab,method=imported$measurement$method),
        note=if(aligned) paste("MDC and marginal AFT use the same fixed arm-specific design weights.",
            "Conditional AFT profile ratios are separate. AFT intervals are model-based or approximate cluster intervals, not part of the MDC simultaneous family.")
            else "MDC is standardized over common strata; AFT compares the supplied conditional profiles. Targets and analysis cohorts may differ."),
        class="mic_distribution_report")
}

# The ratio of MIC50 that the model calculates and the isolates it was fitted to
report_model_isolates <- function(x) {
    d <- x$aft$analysis_data
    z <- x$distribution
    if (is.null(d)) return(NULL)
    n <- frequency_counts(if (!is.null(x$design$count)) d[[x$design$count]],nrow(d))
    other <- if (z$group %in% names(d)) sum(n[!as.character(d[[z$group]]) %in% as.character(z$raw_levels)]) else 0
    paste0("The model was fitted to ",sum(n)," isolates",if (other>0) paste0(", ",other," of them outside the two groups"),".")
}

# Why the model gives no ratio, for a reader who did not fit it
report_reason <- function(message) {
    if (length(message)!=1L || !nzchar(message)) return(NULL)
    if (grepl("No finite joint AFT location|do not identify a finite AFT scale",message))
        return("The calculation has no finite solution, as happens when all MICs of a group lie outside the tested range or at one concentration.")
    if (grepl("^Binomial panel checks require independent",message))
        return("The check of the model counts every isolate as independent, so it is not made when a column names the independent units.")
    gsub("AFT ","",message,fixed=TRUE)
}

report_print_model <- function(status,message,table,note,isolates,reference,comparison,conf.level) {
    if (identical(status,"not_requested")) return(invisible(NULL))
    if (is.null(table) || !identical(status,"ok")) return(mdc_say("The model gives no ratio of MIC50. ",report_reason(message)))
    num <- function(v) format(signif(v,4),scientific=FALSE,trim=TRUE,big.mark=",")
    for (i in seq_len(nrow(table))) {
        t <- table[i,]
        if (!is.finite(t$ratio)) mdc_say("The model gives no ratio of MIC50. ",report_reason(message))
        else mdc_say("Ratio of the MIC50 calculated by the model, ",comparison," to ",reference,": ",num(t$ratio),
            if (is.finite(t$conf.low) && is.finite(t$conf.high)) paste0(" (",format(100*conf.level),"% limits ",num(t$conf.low)," to ",num(t$conf.high),")") else " (no limits)",
            if (nrow(table)>1L) paste0(", limits by the method \"",t$method,"\""),". ",
            if (!identical(t$status,"ok")) paste0("The calculation ended with the status \"",t$status,"\". "),if (i==nrow(table)) isolates)
    }
    if (!is.null(note)) mdc_say(note)
}

# MIC50 and MIC90 of the model for the weighted groups. A value outside the tested range
# is a property of the model, so only the side is printed; the numbers stay in the object.
report_print_marginal <- function(m,status,message,reference,comparison,tested) {
    if (is.null(m)) {
        if (!identical(status,"not_requested")) mdc_say("The model gives no MIC50 and MIC90 for the weighted groups. ",report_reason(message))
        return(invisible(NULL))
    }
    cat("MIC50 and MIC90 calculated by the model for the weighted groups (mg/L), and their ratio\n")
    num <- function(v) format(signif(v,3),scientific=FALSE,trim=TRUE,big.mark=",")
    one <- function(v,lo,hi) vapply(seq_along(v),function(i) if (!is.finite(v[i])) "-" else
        paste0(num(v[i]),if (is.finite(lo[i]) && is.finite(hi[i])) paste0(" (",num(lo[i])," to ",num(hi[i]),")")),character(1))
    mic <- function(pre) {
        v <- m[[paste0(pre,"_estimate")]]
        ifelse(is.finite(v) & v>max(tested),paste0(">",num(max(tested))),ifelse(is.finite(v) & v<min(tested),
            paste0("<",num(min(tested))),one(v,m[[paste0(pre,"_ci_lower")]],m[[paste0(pre,"_ci_upper")]])))
    }
    out <- data.frame(paste0("MIC",format(100*m$prob,trim=TRUE)),mic("reference"),mic("comparison"),one(m$ratio,m$ratio_ci_lower,m$ratio_ci_upper))
    names(out) <- c("",mdc_heads(reference,comparison),"ratio")
    print(out,row.names=FALSE)
    if (any(m$extrapolated,na.rm=TRUE))
        mdc_say("At least one of them is extrapolated beyond the tested range of a plate, so it and its ratio rest on the shape assumed for the model.")
    if (anyNA(m$extrapolated)) mdc_say("For some of them the tested range is not known.")
}

print.mic_distribution_report <- function(x,...) {
    z <- x$distribution
    mdc_say(x$organism," / ",x$antibiotic)
    print(z,...)
    report_print_model(x$aft_status,x$aft_message,if (!is.null(x$aft)) x$aft$table[c("ratio","conf.low","conf.high","method","status")],
        plate_ratio_note(x$aft$plate_bounds),if (!is.null(x$aft)) report_model_isolates(x),z$reference,z$comparison,z$conf.level)
    report_print_marginal(x$aft_marginal,x$aft_marginal_status,x$aft_marginal_message,z$reference,z$comparison,z$table$threshold)
    invisible(x)
}

summary.mic_distribution_report <- function(object,...) {
    x <- object
    z <- x$distribution
    structure(list(organism=x$organism,antibiotic=x$antibiotic,target=z$target,n=z$n,
        n_reference=z$n_reference,n_comparison=z$n_comparison,n_clusters=z$n_clusters,
        reference=z$reference,comparison=z$comparison,weighting=z$weighting,
        n_shared_clusters=z$n_shared_clusters,n_outside_groups=z$n_outside_groups,
        confidence_budget=z$confidence_budget,conf.level=z$conf.level,
        effective_units=z$effective_units,aft_message=x$aft_message,
        n_excluded=z$n_excluded,adjustment=z$adjustment,inference=z$method,
        adjustment_diagnostics=z$adjustment_diagnostics,contrast=z$table,
        sample_quantiles=z$quantiles,population_quantiles=z$population_quantiles,
        population_ratios=z$population_ratios,aft_conditional=if(!is.null(x$aft))
            x$aft$table[c("ratio","conf.low","conf.high","method","status")] else NULL,
        aft_note=plate_ratio_note(x$aft$plate_bounds),
        aft_isolates=if (!is.null(x$aft)) report_model_isolates(x),
        inference_used=z$inference_used,inference_requested=z$inference,strata=z$strata,cluster=z$cluster,one_unit=z$one_unit,
        n_reference_clusters=z$n_reference_clusters,n_comparison_clusters=z$n_comparison_clusters,bootstrap=z$bootstrap,
        aft_status=x$aft_status,aft_marginal=x$aft_marginal,aft_marginal_status=x$aft_marginal_status,
        aft_marginal_message=x$aft_marginal_message,note=x$note),class="summary.mic_distribution_report")
}

print.summary.mic_distribution_report <- function(x,...) {
    mdc_say(x$organism," / ",x$antibiotic,": MICs in ",x$comparison," compared with ",x$reference)
    for (s in mdc_answer(x$contrast,x$reference,x$comparison)) mdc_say(s)
    mdc_say(mdc_family_note(x$conf.level,nrow(x$contrast),both=!is.null(x$population_ratios)))
    mdc_print_table(x$contrast,x$reference,x$comparison,...)
    mdc_print_mic(x$sample_quantiles)
    if (!is.null(x$population_ratios)) mdc_print_quantiles(x$population_quantiles,x$population_ratios,x$conf.level)
    report_print_model(x$aft_status,x$aft_message,x$aft_conditional,x$aft_note,x$aft_isolates,x$reference,x$comparison,x$conf.level)
    report_print_marginal(x$aft_marginal,x$aft_marginal_status,x$aft_marginal_message,x$reference,x$comparison,x$contrast$threshold)
    x$inference <- x$inference_requested
    mdc_print_design(x)
    invisible(x)
}

mdc_plot_band <- function(t,pre,type) {
    lo <- t[[paste0(pre,"_cdf_lower")]]
    hi <- t[[paste0(pre,"_cdf_upper")]]
    l <- t[[paste0(pre,"_sample_cdf_lower")]]
    u <- t[[paste0(pre,"_sample_cdf_upper")]]
    if (type=="cdf") list(lo=lo,hi=hi,l=l,u=u)
    else list(lo=1-hi,hi=1-lo,l=1-u,u=1-l)
}

plot.mic_distribution_report <- function(x,type=c("contrast","cdf","exceedance"),...) {
    type <- match.arg(type)
    if (type=="contrast") return(graphics::plot(x$distribution,...))
    t <- x$distribution$cdf
    if (is.null(t)) stop("Request population_quantiles=TRUE for a joint CDF band plot.")
    graphics::plot(t$threshold,t$reference_cdf_lower,type="n",log="x",ylim=c(0,1),
        xlab="MIC (mg/L)",ylab=if(type=="cdf") "Proportion of isolates with this MIC or a lower one" else "Proportion of isolates with a higher MIC",...)
    colors <- c("steelblue4","firebrick3")
    for (i in 1:2) {
        b <- mdc_plot_band(t,c("reference","comparison")[i],type)
        graphics::segments(t$threshold,b$lo,t$threshold,b$hi,col=colors[i],lwd=1,lty=i)
        graphics::segments(t$threshold,b$l,t$threshold,b$u,col=colors[i],lwd=3)
        ok <- b$l==b$u
        graphics::points(t$threshold[ok],b$l[ok],pch=14+i,col=colors[i])
    }
    graphics::legend("topright",legend=c(x$distribution$reference,x$distribution$comparison),
                     col=colors,lty=1:2,pch=15:16,bty="n")
    invisible(x)
}
