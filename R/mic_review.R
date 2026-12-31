# Sensitivity calculations have no role in the choice of the primary estimate.
# Repeat deletions on the retained cohort and record non-estimable comparisons.
review_omissions <- function(r,omit,adjustment_formula) {
    d <- r$analysis_data
    z <- r$design
    x <- r$distribution
    if (is.null(omit)) omit <- z$strata[vapply(d[z$strata],function(a)
        (is.factor(a) || is.character(a)) && length(unique(a))>1,logical(1))]
    if (!is.character(omit) || anyNA(omit) || anyDuplicated(omit) ||
        !all(omit %in% c(z$strata,z$cluster)))
        stop("Omit only specified adjustment or cluster columns.")
    if (!length(omit)) return(data.frame())
    out <- list()
    for (field in omit) for (j in seq_along(unique(d[[field]]))) {
        values <- unique(d[[field]])
        value <- mdc_display(values)[j]
        keep <- !d[[field]] %in% values[j]
        m <- tryCatch(mic_distribution_contrast(d[keep,,drop=FALSE],x$group,x$raw_levels[1],
            x$raw_levels[2],x$table$threshold,strata=z$strata,count=z$count,cluster=z$cluster,
            weighting=x$weighting,standardize=x$standardize,support=x$support,
            adjustment=x$adjustment,adjustment_formula=adjustment_formula,
            population_quantiles=FALSE),error=identity)
        failed <- inherits(m,"error")
        out[[length(out)+1L]] <- data.frame(variable=field,omitted=value,
            threshold=x$table$threshold,n=if(failed) NA_real_ else m$n,
            lower_pp=if(failed) NA_real_ else 100*m$table$delta_lower,
            upper_pp=if(failed) NA_real_ else 100*m$table$delta_upper,
            reason=if(failed) conditionMessage(m) else "")
    }
    do.call(rbind,out)
}

review_scale_change <- function(sensitivity) {
    if (!identical(sensitivity$status,"ok")) return(FALSE)
    med <- sensitivity$table
    ratios <- med$ratio[med$prob==.5]
    length(ratios)==2L && all(is.finite(ratios)) && min(ratios)<=1 &&
        max(ratios)>=1 && diff(range(ratios))>1e-8
}

review_advice <- function(r,panel,resolution,audit,warning,alpha,required=FALSE,
                          sensitivity=NULL) {
    x <- r$distribution
    excluded <- FALSE
    if (!is.null(audit)) {
        family <- r$primary
        excluded <- any(audit$summary$family==family & audit$summary$status=="excluded")
    }
    limited <- required && (is.null(warning) || !isTRUE(warning$reachable))
    signal <- !limited && !is.null(warning) && is.finite(warning$p.warning) && warning$p.warning<=alpha
    outside <- !is.null(r$aft) && any(r$aft$quantiles$extrapolated %in% TRUE)
    unmatched <- !is.null(r$aft) && any(r$aft$quantiles$n_matched==0)
    direction <- any(x$table$direction!="unresolved") || any(x$intervals$direction!="unresolved")
    confounded <- !isTRUE(panel$estimable)
    diagnostics <- x$adjustment_diagnostics
    poor_balance <- !is.null(diagnostics) && !isTRUE(diagnostics$balance_ok)
    sensitive <- review_scale_change(sensitivity)
    fit_supported <- !sensitive && !limited && !poor_balance && !is.null(audit) && !excluded && !signal && !outside && !unmatched &&
        identical(r$aft_status,"ok") && !confounded
    status <- if (!direction && !fit_supported) "unresolved" else if (confounded)
        "recorded_scale" else if (excluded || signal) "measured_contrasts" else if (outside)
        "quantile_bounds" else if (fit_supported) "conditional_ratio" else "measured_contrasts"
    notes <- character()
    if (poor_balance) notes <- c(notes,
        "The groups are not alike in the other columns even after weighting. Check the weighting before the difference is interpreted.")
    if (confounded) notes <- c(notes,
        "The groups differ in plate, laboratory or method throughout. The difference is one of the recorded MICs and need not be one of the isolates.")
    if (length(panel$missing)) notes <- c(notes,paste0("Not recorded: ",
        mdc_list(c(lab="laboratory",method="method")[panel$missing]),". A difference between groups can come from there without a sign of it here."))
    if (excluded) notes <- c(notes,"The MICs rule out the model behind the calculated ratio. Report the percentages above each concentration.")
    else if (is.null(audit)) notes <- c(notes,"Whether the model describes the MICs was not checked.")
    # one statement when the two checks of the model disagree
    else if (signal) notes <- c(notes,"The check of the shape of the model does not rule it out, but the simulated check says that the model behind the calculated ratio does not describe the MICs. Compare the observed and expected numbers of isolates before a single ratio is reported.")
    else notes <- c(notes,"The MICs do not rule out the model behind the calculated ratio, which does not prove that it describes them.")
    if (limited) notes <- c(notes,if (is.null(warning))
        "The simulated check of the model failed. Report the percentages above each concentration, not the calculated ratio." else
        "With so few draws (B) the simulated check of the model cannot give a p below the chosen level. Report the percentages above each concentration, not the calculated ratio.")
    if (!is.null(warning$mc) && warning$mc$alarms>0L &&
        warning$mc$alarms<warning$mc$series-warning$mc$failed)
        notes <- c(notes,"Repeats of the simulated check of the model did not all give the same answer.")
    if (signal && (excluded || is.null(audit))) notes <- c(notes,"The simulated check says that the model does not describe the MICs. Compare the observed and expected numbers of isolates before a single ratio is reported.")
    if (unmatched) notes <- c(notes,"No isolate has one of the two requested profiles, so what the model calculates for it is extrapolated.")
    if (outside || any(!is.finite(resolution$sample$upper) | resolution$sample$lower==0))
        notes <- c(notes,"An MIC50 or MIC90 lies outside the tested range. Report it as <= the lowest or > the highest concentration; a calculated value there is extrapolated.")
    if (sensitive) notes <- c(notes,"The direction of the calculated ratio depends on whether both groups are given the same spread of MICs.")
    if (fit_supported) notes <- c(notes,"The calculated ratio holds for the chosen model and profiles only.")
    if (!direction) notes <- c(notes,"All limits include no change. This does not show that the groups are equal.")
    if (any(panel$offsets$reversal))
        notes <- c(notes,sprintf("If the MICs of one group were read %s twofold dilution too high or too low, at least one difference would change its direction. Whether the plates read alike is not known.",
            format(min(panel$offsets$min_abs_reversal,na.rm=TRUE))))
    if (!is.null(diagnostics) && diagnostics$joint_support$shared_cells<diagnostics$joint_support$cells)
        notes <- c(notes,"Some combinations of the other columns hold isolates of one group only.")
    if (x$n_excluded>0) notes <- c(notes,"The comparison is restricted to isolates that have a counterpart in the other group.")
    if (is.null(r$design$cluster) && is.null(r$design$one_unit)) notes <- c(notes,"Isolates from one farm or laboratory can be alike; without a cluster column this is not taken into account.")
    else if (!is.null(r$design$cluster) && x$n_shared_clusters<2) notes <- c(notes,
        "Fewer than two clusters hold isolates of both groups, so nothing is known about a change within a cluster.")
    list(status=status,primary_excluded=if(is.null(audit)) NA else excluded,
         warning=if(limited || is.null(warning)) NA else signal,notes=notes)
}

mic_review <- function(imported,formula,profiles,organism,antibiotic,...,
        weighting=c("isolate","cluster"),standardize=c("pooled","equal"),
        support=c("strict","overlap"),adjustment=c("strata","overlap"),
        adjustment_formula=NULL,inference=c("hoeffding","adaptive","pinelis","count"),
        dist=c("loglogistic","lognormal","weibull"),conf.level=.95,
        offsets=c(-1,0,1),omit=NULL,B=999L,seed=1L,n_boot=0L,
        extended=FALSE,cv_folds=5L,cv_repeats=10L,extra_intervals=NULL,
        scale_sensitivity=FALSE,smoothing=FALSE,order_index=FALSE,
        cdf_intersection=FALSE,mc_series=0L,intervals=FALSE) {
    if (!is.logical(extended) || length(extended)!=1L || is.na(extended))
        stop("extended must be TRUE or FALSE.")
    if (!is.logical(intervals) || length(intervals)!=1L || is.na(intervals))
        stop("intervals must be TRUE or FALSE.")
    intervals <- intervals || extended
    extras <- list(scale_sensitivity,smoothing,order_index)
    if (!all(vapply(extras,function(x) is.logical(x) && length(x)==1L && !is.na(x),logical(1))))
        stop("Specify TRUE or FALSE for scale_sensitivity, smoothing and order_index.")
    if (!extended && any(unlist(extras)))
        stop("Extra sensitivity and prediction analyses require extended=TRUE.")
    if (!is_count(mc_series) || (mc_series>0L && (!is_count(B) || !B)))
        stop("Use a nonnegative mc_series and a positive B for additional series.")
    if (!intervals && !is.null(extra_intervals))
        stop("Specify intervals=TRUE or extended=TRUE to include extra_intervals.")
    if (extended && (!is_count(cv_folds) || cv_folds<2 || !is_count(cv_repeats) || cv_repeats<1))
        stop("Require at least two folds and one repeat.")
    dist <- match.arg(dist)
    if (!is_count(B) || (B!=0 && B<99L)) stop("Choose zero or at least 99 bootstrap draws.")
    if (!is.null(seed) && !is_count(seed)) stop("Supply a nonnegative seed.")
    check_conf_level(conf.level)
    # Restore a rank boundary only when the exact same subtraction
    # produced the supplied confidence level. No epsilon near jumps.
    alpha <- 1-conf.level
    if (B>0) {
        rank_alpha <- round(alpha*(B+1))/(B+1)
        if (rank_alpha>0 && rank_alpha<1 && 1-rank_alpha==conf.level) alpha <- rank_alpha
    }
    r <- mic_distribution_report(imported,formula,profiles,organism,antibiotic,...,
        weighting=match.arg(weighting),standardize=match.arg(standardize),
        support=match.arg(support),adjustment=match.arg(adjustment),
        adjustment_formula=adjustment_formula,inference=match.arg(inference),
        population_quantiles=TRUE,cdf_intersection=cdf_intersection,dist=dist,conf.level=conf.level,n_boot=n_boot,
        seed=if (is_count(n_boot) && n_boot>0) seed else NULL)
    r$primary <- dist
    if (intervals) r <- review_add_bands(r,extra_intervals)
    x <- r$distribution
    panel <- mic_panel_comparability(r,offsets)
    resolution <- mic_resolution_report(r)
    omissions <- review_omissions(r,omit,adjustment_formula)
    raw <- mic_distribution_contrast(r$analysis_data,x$group,x$raw_levels[1],x$raw_levels[2],
        x$table$threshold,count=r$design$count,cluster=r$design$cluster,
        weighting=x$weighting,population_quantiles=FALSE)
    result <- x$table
    result$raw_lower <- raw$table$delta_lower
    result$raw_upper <- raw$table$delta_upper
    reason <- list(audit="The check of the model needs the calculated ratio, which is not available.",warning="The simulated check of the model is made only for two groups of independent isolates without other columns.")
    audit <- warning <- NULL
    required <- FALSE
    if (B==0L) reason$warning <- "The simulated check of the model is disabled (B = 0)."
    if (!is.null(r$aft)) {
        if (!identical(r$analysis_data$.mic_row,r$aft$analysis_data$.mic_row))
            stop("The AFT and measured comparisons require the same eligible cohort.")
        a <- tryCatch(mic_panel_audit(r$aft,conf.level),error=identity)
        if (inherits(a,"error")) reason$audit <- conditionMessage(a)
        else { audit <- a; reason$audit <- NULL }
        if (dist=="loglogistic" && B>0 && is.null(r$design$cluster) && !length(r$design$strata)) {
            required <- panel_alarm_eligible(r$aft)
            fit <- tryCatch(mic_panel_bootstrap(r$aft,B,seed,rule="recommended",
                alpha=alpha,mc_series=mc_series),error=identity)
            if (inherits(fit,"error")) reason$warning <- conditionMessage(fit)
            else if (!is.finite(fit$p.warning)) reason$warning <- "The simulated check of the model needs at least two concentrations in each group."
            else { warning <- fit; reason$warning <- NULL }
        }
    }
    ans <- structure(list(result=result,report=r,comparability=panel,resolution=resolution,
        omissions=omissions,audit=audit,warning=warning,unavailable=reason,
        advice=NULL,
        settings=list(version=as.character(utils::packageVersion("micsurv")),
            extended=extended,conf.level=conf.level,seed=seed,B=B,mc_series=mc_series,
            scale_sensitivity=scale_sensitivity,smoothing=smoothing,order_index=order_index,
            cdf_intersection=cdf_intersection,cv_folds=cv_folds,cv_repeats=cv_repeats,
            bootstrap_eligible=required,method=x$method,
            error_family="Thresholds, requested intervals and both CDFs. Other analyses are separate."),
        population=list(group=x$group,levels=x$raw_levels,weighting=x$weighting,
            standardize=x$standardize,adjustment=x$adjustment,target=x$target,
            strata=x$strata,rows=x$source_rows,weights=x$row_weights,
            n_excluded=x$n_excluded,n_outside_groups=x$n_outside_groups),
        ge_audit=imported$ge_audit),class="mic_review")
    if (intervals) {
        ans$intervals <- x$intervals
        if (!nrow(ans$intervals)) ans$unavailable$intervals <- "No two common concentrations, so there are no intervals to compare. Give other ends in extra_intervals."
    }
    extra_notes <- NULL
    if (extended) {
        ans["diagnostics"] <- list(NULL)
        if (!is.null(audit)) {
            a <- tryCatch(mic_panel_audit(r$aft,conf.level,decompose=TRUE),error=identity)
            if (inherits(a,"error")) ans$unavailable$diagnostics <- conditionMessage(a)
            else ans$diagnostics <- a$diagnostics
        } else ans$unavailable$diagnostics <- reason$audit
        p <- tryCatch(mic_prediction_check(r,cv_folds,cv_repeats,seed,smoothing=smoothing),error=identity)
        if (inherits(p,"error")) {
            ans$unavailable$prediction <- conditionMessage(p)
            ans["prediction"] <- list(NULL)
        } else {
            ans$prediction <- p
            if (nzchar(p$unavailable)) ans$unavailable$prediction <- p$unavailable
        }
        if (smoothing && isTRUE(nzchar(ans$prediction$smoothing$unavailable)))
            ans$unavailable$smoothing <- ans$prediction$smoothing$unavailable
        if (!is.null(ans$prediction$fold_diagnostics)) {
            fd <- ans$prediction$fold_diagnostics
            if (any(fd$boundary,na.rm=TRUE)) extra_notes <-
                "One model of the prediction check reached a limit of the calculation; use only what it predicts."
        }
        if (order_index) {
            o <- tryCatch(mic_order_index(r,conf.level,
                if (x$inference=="pinelis") "pinelis" else "hoeffding"),error=identity)
            if (inherits(o,"error")) ans$unavailable$order_index <- conditionMessage(o)
            else ans$order_index <- o
        }
        if (scale_sensitivity) {
            sc <- tryCatch({
                if (is.null(r$aft)) stop("Scale sensitivity requires an available AFT fit.")
                mic_scale_sensitivity(r$aft,conf.level=conf.level,weights=x$row_weights,
                                      thresholds=x$table$threshold)
            },error=identity)
            if (inherits(sc,"error")) ans$unavailable$scale_sensitivity <- conditionMessage(sc)
            else {
                ans$scale_sensitivity <- sc
                if (!identical(sc$status,"ok")) ans$unavailable$scale_sensitivity <- sc$reason
            }
        }
    }
    # Finalize advice once after the optional sensitivity analysis. Changes
    # to the conditional interpretation never remove a measured contrast.
    ans$advice <- review_advice(r,panel,resolution,audit,warning,alpha,required,ans$scale_sensitivity)
    if (intervals) {
        ans$advice$notes <- c(ans$advice$notes,extra_notes)
        if (any(ans$intervals$direction!="unresolved"))
            ans$advice$notes <- c(ans$advice$notes,"At least one interval of MICs shows a change. Intervals that overlap hold the same isolates.")
        if (!is.null(ans$diagnostics)) {
            i <- match(dist,ans$diagnostics$advice$family)
            said <- review_diagnosis(ans$diagnostics$advice$interpretation[i])
            # the notes already hold the outcome of both checks when the simulated one gives a warning
            if (isTRUE(ans$advice$warning) && !isTRUE(ans$advice$primary_excluded) &&
                identical(said,review_diagnosis("The base model remains possible"))) said <- NULL
            ans$advice$notes <- unique(c(ans$advice$notes,said))
        }
    }
    ans
}

# Can the design tell the groups from the plates, laboratories and methods it records?
review_comparable <- function(estimable,missing=character()) {
    # only what the data record can be told apart
    known <- c("plates",c(lab="laboratories",method="methods")[setdiff(c("lab","method"),missing)])
    if (isTRUE(estimable)) paste0("The ",mdc_list(known)," are not tied to the groups, so a constant difference between the ",mdc_list(known),
        " can be told apart from a difference between the groups.",
        if (length(missing)) paste0(" This cannot be said of the ",mdc_list(c(lab="laboratory",method="method")[missing]),if (length(missing)==1L) ", which is not recorded." else ", which are not recorded."))
    else if (isFALSE(estimable)) "The groups differ in plate, laboratory or method throughout, so a difference between the isolates cannot be separated from one between the measurements."
    else "Whether the groups can be told apart from the plates, laboratories and methods could not be checked."
}

# What the check of the parts of the model says, for a reader who did not fit it
review_diagnosis <- function(text) {
    own <- "The model agrees with the MICs when"
    plain <- c("The MICs do not rule out the model behind the calculated ratio, which does not prove that it describes them.",
        "The shape of the model disagrees with the MICs even within one combination of the columns. Look at the numbers of isolates for each MIC and at how the MICs were recorded.",
        "The calculation could not decide which part of the model disagrees with the MICs.",
        "Some checks of the parts of the model could not be completed.",
        paste(own,"each group has its own spread, and also when each combination of the columns has its own MIC50. The MICs do not say which is right."),
        paste(own,"each group has its own spread. Compare the spread of the MICs in the two groups."),
        paste(own,"the difference between the groups may change with the other columns. Compare the groups for each value of those columns."),
        paste(own,"each combination of the columns has its own MIC50. Look at these combinations and at their plates."),
        paste(own,"each combination of the columns has its own MIC50 and each group its own spread."))
    known <- c("The base model remains possible","Incompatibility persists","Numerical uncertainty","Some relaxations",
        "Group scales and separate","Separate group scales","Pairwise interactions","Separate cell locations remove",
        "Separate cell locations with")
    i <- vapply(text,function(s) match(TRUE,startsWith(s,known)),integer(1),USE.NAMES=FALSE)
    ifelse(is.na(i),text,plain[i])
}

review_families <- function(audit) {
    if (is.null(audit)) return(NULL)
    word <- function(status) audit$family[audit$status==status]
    out <- c(if (length(word("excluded"))) paste0("The MICs rule out: ",mdc_list(word("excluded")),"."),
        if (length(word("not_excluded"))) paste0("The MICs do not rule out: ",mdc_list(word("not_excluded")),"."),
        if (any(!audit$status %in% c("excluded","not_excluded"))) paste0("Not decided: ",
            mdc_list(audit$family[!audit$status %in% c("excluded","not_excluded")]),"."))
    paste("Check of the shape of the model.",paste(out,collapse=" "))
}

print.mic_review <- function(x,...) {
    r <- x$report
    z <- r$distribution
    mdc_say(r$organism," / ",r$antibiotic,": MICs in ",z$comparison," compared with ",z$reference)
    for (s in mdc_answer(x$result,z$reference,z$comparison)) mdc_say(s)
    mdc_say(mdc_family_note(z$conf.level,nrow(x$result),1L,nrow_or_zero(x$intervals),!is.null(z$population_ratios)))
    cat("\n1. ")
    mdc_print_table(x$result,z$reference,z$comparison,...)
    cat("\n2. MIC50 and MIC90. ")
    mdc_print_mic(z$quantiles)
    if (!is.null(z$population_ratios)) mdc_print_quantiles(z$population_quantiles,z$population_ratios,z$conf.level)
    if (!identical(r$aft_status,"not_requested")) {
        cat("\n3. What the model calculates\n")
        report_print_model(r$aft_status,r$aft_message,if (!is.null(r$aft)) r$aft$table[c("ratio","conf.low","conf.high","method","status")],
            plate_ratio_note(r$aft$plate_bounds),if (!is.null(r$aft)) report_model_isolates(r),z$reference,z$comparison,z$conf.level)
        if (!is.null(x$audit)) mdc_say(review_families(x$audit$summary))
    }
    if (!is.null(x$warning)) {
        mdc_say("Simulated check whether the model describes the MICs of both groups: ",mdc_p(x$warning$p.warning),
            if (isTRUE(x$warning$reachable)) (if (isTRUE(x$advice$warning)) ", so it does not." else
                    ". It finds no disagreement, which does not prove that the model is right.") else
                paste0(". With ",x$warning$B," draws p cannot fall below ",signif(x$warning$resolution,2),", so this check cannot decide."))
        if (!is.null(m <- x$warning$mc)) mdc_say("Repeats of this check: ",m$alarms," of ",m$series," gave a warning (95% limits ",
            mdc_value(100*m$low),"% to ",mdc_value(100*m$high),"%)",if (m$failed>0L) paste0("; ",m$failed," failed"),".")
    }
    for (reason in x$unavailable) mdc_say(report_reason(reason))
    part <- if (identical(r$aft_status,"not_requested")) 3L else 4L
    cat("\n",part,". The isolates and plates\n",sep="")
    mdc_print_design(z)
    g <- x$resolution$groups
    mdc_say("MIC not above the lowest concentration: ",mdc_value(g$left_pct[1L]),"% of the isolates in ",g$group[1L]," and ",
        mdc_value(g$left_pct[2L]),"% in ",g$group[2L],"; above the highest: ",mdc_value(g$right_pct[1L]),"% and ",mdc_value(g$right_pct[2L]),"%.")
    if (x$resolution$widened>0) mdc_say("On the concentrations that all plates share, ",x$resolution$widened,
        " MICs are known less exactly than on their own plate.")
    mdc_say(review_comparable(x$comparability$estimable,x$comparability$missing))
    if (!is.null(x$intervals)) print_extended_review(x,...)
    if (!is.null(x$order_index)) {
        cat("\n")
        print(x$order_index,...)
    }
    if (!is.null(x$scale_sensitivity)) print(x$scale_sensitivity,...)
    if (!is.null(x$prediction$smoothing$summary) && nrow(x$prediction$smoothing$summary)) {
        cat("Prediction with smoothed percentages\n")
        print(x$prediction$smoothing$summary,row.names=FALSE,...)
    }
    cat("\n",part+1L,". What to keep in mind\n",sep="")
    for (s in x$advice$notes) mdc_say("- ",s)
    invisible(x)
}

plot.mic_review <- function(x,...,view=NULL) {
    if (is.null(view)) view <- if (nrow_or_zero(x$intervals)>0L) "intervals" else "thresholds"
    view <- match.arg(view,c("thresholds","intervals","prediction","diagnostics","scales","decision"))
    if (view=="decision") return(plot_review_decision(x,...))
    if (view=="scales") {
        if (is.null(x$scale_sensitivity)) stop("No scale sensitivity result available.")
        return(plot(x$scale_sensitivity,...))
    }
    if (view=="thresholds") return(plot(x$report$distribution,...))
    plot_extended_review(x,view,...)
}
