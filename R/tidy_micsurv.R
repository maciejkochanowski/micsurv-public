coefficient_report <- function(model,conf.level,method,include_all=FALSE,only=NULL) {
    terms <- names(stats::coef(model))
    p <- length(terms)
    keep <- if (include_all) seq_len(p+1L) else which(terms!="(Intercept)")
    # the print of a fit shows a few rows and need not calculate the others
    if (!is.null(only)) keep <- only
    x <- rbind(diag(p),rep(0,p))[keep,,drop=FALSE]
    n <- length(keep)
    r <- target_uncertainty(model,x,numeric(n),numeric(n),as.numeric(keep>p),
                            conf.level,method,"wald")
    pv <- rep(NA_real_,n)
    valid <- r$method=="wald" & r$std.error>0
    pv[valid] <- 2*stats::pnorm(-abs(r$estimate[valid]/r$std.error[valid]))
    plates <- model_plates(model)[keep,,drop=FALSE]
    named <- function(level) ifelse(plates$compares=="two groups",paste(plates$variable,level),NA_character_)
    data.frame(term=c(terms,"Log(scale)")[keep],estimate=r$estimate,std.error=r$std.error,
               fold_change=exp(r$estimate),log2_shift=r$estimate/log(2),conf.low=exp(r$low),
               conf.high=exp(r$high),log2.low=r$low/log(2),log2.high=r$high/log(2),p.value=pv,
               r[,setdiff(names(r),c("estimate","std.error","low","high")),drop=FALSE],
               compares=plates$compares,variable=plates$variable,
               reference_label=named(plates$reference),comparison_label=named(plates$level),
               fixed_by_plate=plates$fixed_by_plate,plate_note=plates$plate_note,
               stringsAsFactors=FALSE)
}

# The table keeps the name of the units and the distribution for its print
effects_table <- function(d,model) structure(d,class=c("micsurv_effects","data.frame"),dist=model$dist,
    unit=if (is.null(model$bootstrap)) NULL else unit_name(model$call$cluster))

tidy_micsurv <- function(model, conf.level=0.95, uncertainty="auto") {
    if (inherits(model,"mic_scale_sensitivity")) {
        if (!identical(uncertainty,"auto") ||
            (!missing(conf.level) && !identical(conf.level,model$conf.level)))
            stop("Use the confidence level and automatic uncertainty from mic_scale_sensitivity().")
        return(model$table)
    }
    check_mic_model(model)
    check_conf_level(conf.level)
    methods <- uncertainty_methods(model,default_uncertainty(model,uncertainty))
    effects_table(do.call(rbind,lapply(methods,function(m) coefficient_report(model,conf.level,m))),model)
}

print.micsurv_effects <- function(x, ...) {
    if (!nrow(x) && "fold_change" %in% names(x)) {
        cat("The table holds no ratio of MICs: a formula with one group compares nothing.\n")
        return(invisible(x))
    }
    # a selection of columns is an ordinary table
    if (!nrow(x) || !all(c("term","fold_change","log2_shift","conf.low","conf.high","conf.level","method","status",
        "reason","n_clusters","n_contributing","n_successful","compares","variable","reference_label","comparison_label","fixed_by_plate",
        "plate_note") %in% names(x))) {
        print(as.data.frame(x),...)
        return(invisible(x))
    }
    say_effects(x,attr(x,"unit"))
    invisible(x)
}

# The coefficients of a fit are natural logarithms; what is read is the ratio of MICs.
print.micsurv <- function(x, conf.level=0.95, ...) {
    n <- format(stats::nobs(x),big.mark=",")
    rows <- nrow(x$x)
    say(paste0("Model of the MICs of ",n," isolates",if (rows!=stats::nobs(x)) paste0(" (",format(rows,big.mark=","),
        " rows with their numbers of isolates)"),", ",x$dist," distribution"))
    cat("Formula: ",paste(deparse(x$formula),collapse=" "),"\n",sep="")
    at <- which(names(stats::coef(x))!="(Intercept)")
    if (length(at)) {
        # comparisons with few levels first: years before forty laboratories
        assign <- attr(x$x,"assign")
        if (length(assign)==length(stats::coef(x))) at <- at[order(table(assign)[as.character(assign[at])])]
        shown <- utils::head(at,10L)
        methods <- uncertainty_methods(x,default_uncertainty(x,"auto"))
        t <- effects_table(coefficient_report(x,conf.level,methods[1L],only=shown),x)
        say_effects(t,attr(t,"unit"),length(at)-length(shown))
    } else cat("One group: predict_mic_quantiles() gives its MIC50 and MIC90 calculated by the model.\n")
    cat("Scale ",format(x$scale,digits=4)," (natural logarithms of the MIC), log-likelihood ",
        format(as.numeric(stats::logLik(x)),nsmall=1,digits=6),"\n",sep="")
    invisible(x)
}

summary.micsurv <- function(object, correlation=FALSE, ..., conf.level=0.95, uncertainty="auto") {
    check_conf_level(conf.level)
    methods <- uncertainty_methods(object,default_uncertainty(object,uncertainty))
    full <- do.call(rbind,lapply(methods,function(m) coefficient_report(object,conf.level,m,TRUE)))
    effects <- full[!full$term %in% c("(Intercept)","Log(scale)"),,drop=FALSE]
    rownames(effects) <- NULL
    effects <- effects_table(effects,object)
    # Retain the conventional coefficient-scale table for existing consumers.
    tab <- cbind(Value=full$estimate,"Std. Error"=full$std.error,
                 z=ifelse(full$method=="wald",full$estimate/full$std.error,NA_real_),p=full$p.value)
    rownames(tab) <- if (length(methods)==1L) full$term else paste(full$term,full$method)
    out <- object[intersect(c("call","formula","terms","df","loglik","iter","na.action","idf","scale","coefficients"),
                            names(object))]
    out$cluster_status <- object$cluster_status
    out$frequency_table <- object$frequency_table
    out$dist <- object$dist
    out$n <- stats::nobs(object)
    out$chi <- 2*diff(object$loglik)
    out$conf.level <- conf.level
    out$table <- tab
    out$effects <- effects
    out$coefficients_report <- full
    covariances <- list()
    if ("model" %in% methods)
        covariances$model <- stats::vcov(object)
    if ("cluster_bootstrap" %in% methods) {
        b <- object$bootstrap$draws
        b <- b[stats::complete.cases(b),,drop=FALSE]
        available <- full$status[full$method=="cluster_bootstrap"] %in% c("ok","partial_refits")
        covariance <- matrix(NA_real_,ncol(b),ncol(b),dimnames=list(colnames(b),colnames(b)))
        if (any(available))
            covariance[available,available] <- stats::cov(b[,available,drop=FALSE])
        covariances$cluster_bootstrap <- covariance
    }
    for (m in intersect(methods,c("cluster_sandwich","cluster_cr2"))) {
        v <- mic_cluster_vcov(object,type=if (m=="cluster_cr2") "CR2" else "CR1")
        v <- matrix(v,nrow(v),dimnames=dimnames(v))
        # as for the resamples: no covariance where the table withholds the interval
        withheld <- full$status[full$method==m]!="ok"
        v[withheld,] <- v[,withheld] <- NA_real_
        covariances[[m]] <- v
    }
    out$var <- if (length(methods)==1L) covariances[[1L]] else covariances[methods]
    if (isTRUE(correlation)) {
        correlations <- lapply(covariances,function(v) {
            sd <- sqrt(diag(v))
            v/outer(sd,sd)
        })
        out$correlation <- if (length(methods)==1L) correlations[[1L]] else correlations[methods]
    }
    class(out) <- "summary.micsurv"
    out
}

print.summary.micsurv <- function(x, ...) {
    cat("Model of the MICs of ",format(x$n,big.mark=",")," isolates, ",x$dist," distribution, scale = ",
        format(x$scale),"\n",sep="")
    if (!is.null(x$formula))
        cat("Model: ", paste(deparse(x$formula), collapse = " "), "\n", sep = "")
    clustered <- any(x$coefficients_report$method != "wald")
    if (nrow(x$effects)) {
        t <- x$effects
        lead <- leading_row(t$method,t$conf.low,t$conf.high)
        if (!is.na(t$comparison_label[lead]))
            say(ratio_words(c(t$reference_label[lead],t$comparison_label[lead]),t$fold_change[lead],t$conf.low[lead],
                            t$conf.high[lead],t$conf.level[lead],t$reason[lead],note=t$plate_note[lead],unit=attr(t,"unit")))
        cat("\nMIC effects with ", format(100*x$conf.level),
            "% confidence intervals for fold_change (log2_shift in twofold dilutions)\n", sep = "")
        place <- unique(t$term[t$compares=="location"])
        if (length(place))
            say(paste0("The formula has no intercept: fold_change of ",paste(utils::head(place,4L),collapse=", "),
                if (length(place)>4L) " and others"," is no ratio but the MIC of the group in mg/L calculated by the model."))
        cols <- c("term","fold_change","conf.low","conf.high","log2_shift","method","status","fixed_by_plate")
        show <- as.data.frame(t)[,cols,drop=FALSE]
        show$method <- shown_method(show$method)
        print(show,row.names=FALSE,...)
        if (any(!is.na(t$fixed_by_plate) & !t$fixed_by_plate))
            say("Where fixed_by_plate is FALSE the ratio rests on the shape assumed for the model, not on the plate.")
        say_terms(t)
        say(unit_words(t$method[lead],attr(t,"unit"),t$n_clusters[lead],contributing=t$n_contributing[lead],
                       resamples=t$n_successful[lead],limits=any(is.finite(t$conf.low))))
    } else {
        cat("Use predict_mic_quantiles() for the fitted MIC50 and MIC90.\n")
    }
    if (isTRUE(x$frequency_table) && identical(x$cluster_status,"no_cluster_id"))
        say("The table of counts names no laboratory or herd, so no interval can count these as units.")
    cat("\nModel coefficients (natural logarithms)\n")
    cols <- c("term","estimate","std.error","method","status","reason")
    report <- x$coefficients_report[,cols,drop=FALSE]
    report$method <- shown_method(report$method)
    if (!any(nzchar(report$reason))) report$reason <- NULL
    if (clustered) {
        report$units <- x$coefficients_report$n_clusters
        report$used <- x$coefficients_report$n_contributing
        report$needed <- x$coefficients_report$n_essential
        if (any(x$coefficients_report$method=="cluster_bootstrap")) {
            report$refits <- x$coefficients_report$n_successful
            report$refits_requested <- x$coefficients_report$n_requested
        }
    }
    print(report,row.names=FALSE,...)
    if (clustered) say(paste("units: all of them; used: those that bear on the coefficient; needed: those without which",
                             "it cannot be calculated."))
    if (!is.null(x$correlation)) {
        cat("Parameter correlation (",paste(unique(x$coefficients_report$method),collapse=", "),")\n",sep="")
        print(x$correlation)
    }
    invisible(x)
}

# Use the full covariance of coefficients and log scales. A log scale
# derivative is sigma*Q_Z(p), including for a Weibull median.
scale_ratios <- function(out,d,profile) {
    dx <- unname(out$design$x[2L,]-out$design$x[1L,])
    shift <- unname(diff(out$design$offset))
    z <- mic_error_quantile(out$probs,d$dist)
    do.call(rbind,lapply(names(out$diagnostics),function(key) {
        info <- out$diagnostics[[key]]
        m <- out[[key]]
        theta <- unname(sum(dx*stats::coef(m)) + shift + diff(rep_len(m$scale,2L))*z)
        grad <- cbind(matrix(dx,length(z),length(dx),byrow=TRUE),
                      if (key=="separate") outer(z,c(-1,1)*m$scale) else 0)
        se <- sqrt(rowSums((grad%*%info$V)*grad))
        if (out$clustered) se[] <- NA_real_
        margin <- wald_critical(out$conf.level)*se
        q <- out$quantiles[out$quantiles$model==key,]
        extrapolated <- q$extrapolated[q$profile==1L] | q$extrapolated[q$profile==2L]
        t <- data.frame(model=key,prob=out$probs,ratio=exp(theta),std.error_log=se,
            conf.low=exp(theta-margin),conf.high=exp(theta+margin),conf.level=out$conf.level,
            profile.low=NA_real_,profile.high=NA_real_,
            profile_status=if (out$clustered) "clustered" else "not_requested",
            profile_reason="",extrapolated=extrapolated)
        if (profile && !out$clustered) for (i in seq_along(z)) {
            # Common-scale ratios and their likelihood constraints are
            # identical for every quantile.
            if (key=="separate" || i==1L)
                lim <- tryCatch(scale_profile(d,info,dx,shift,z[i],out$conf.level),error=identity)
            if (inherits(lim,"error")) {
                t$profile_status[i] <- "unresolved"
                t$profile_reason[i] <- conditionMessage(lim)
            } else {
                t$profile.low[i] <- lim[1L]
                t$profile.high[i] <- lim[2L]
                t$profile_status[i] <- "ok"
                if (lim[1L]==0 || !is.finite(lim[2L])) {
                    t$profile_status[i] <- "open"
                    t$profile_reason[i] <- "No crossing within the numerical profile search."
                }
            }
        }
        t
    }))
}
