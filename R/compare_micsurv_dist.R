# The two indices refer to rows of profiles: reference first, comparison second.
compare_micsurv_dist <- function(formula, data, profiles, contrast=c(1L,2L), count=NULL,
                                 by=NULL, cluster=NULL, n_boot=0L, seed=NULL,
                                 na.action=stats::na.fail, conf.level=.95) {
    check_conf_level(conf.level)
    if (!is.data.frame(profiles) || !nrow(profiles)) stop("Supply prediction profiles as a data frame.")
    if (!is_numeric_vector(contrast) || length(contrast)!=2L || any(!is.finite(contrast)) ||
        any(contrast!=floor(contrast) | contrast<1 | contrast>nrow(profiles)) || anyDuplicated(contrast))
        stop("contrast needs two distinct profile indices: reference, comparison.")
    input <- prepare_mic_fit(formula,data,na.action,
                             input_mapping(substitute(count),data,parent.frame()),
                             input_mapping(substitute(cluster),data,parent.frame()),n_boot)
    fit_call <- match.call()
    fit_call[[1L]] <- quote(fit_micsurv)
    fit_call$profiles <- fit_call$contrast <- fit_call$by <- fit_call$conf.level <- NULL
    if (n_boot>0L && is.null(seed)) seed <- sample.int(.Machine$integer.max,1L)
    families <- c("loglogistic","lognormal","weibull")
    # Validate the chosen profiles and make their design once, independently of fitting.
    prototype <- list(terms=input$terms,xlevels=stats::.getXlevels(input$terms,input$frame))
    train <- stats::model.matrix(input$terms,input$frame)
    prototype$contrasts <- attr(train,"contrasts")
    prototype$coefficients <- stats::setNames(numeric(ncol(train)),colnames(train))
    design <- prediction_design(prototype,profiles)
    labels <- profile_labels(profiles,seq_len(nrow(profiles)))
    selected <- profiles[contrast,,drop=FALSE]
    matched <- matched_design_rows(train, stats::model.offset(input$frame),
        list(x=design$x[contrast,,drop=FALSE],offset=design$offset[contrast]))
    support <- contrast_profile_support(matched, input$frequency, selected,
        all.vars(stats::delete.response(input$terms)))
    variables <- all.vars(stats::delete.response(input$terms))
    support <- cbind(support,contrast_ranges(input$raw_predictors,selected,variables))
    profile_ranges_table <- predictor_support(input$raw_predictors,profiles,variables)
    ref <- contrast[1L]
    cmp <- contrast[2L]
    dx <- design$x[cmp,,drop=FALSE]-design$x[ref,,drop=FALSE]
    of <- design$offset[cmp]-design$offset[ref]
    if (is.character(by) && length(by)==1L && by %in% names(data)) by <- data[[by]]
    if (!is.null(by) && length(by)==nrow(data)) by <- by[input$rows]
    cluster_status <- if (is.null(input$id)) "no_cluster_id" else "cluster_id_supplied"
    # What the plates fix of the ratio does not depend on the family
    input$plate_check <- tryCatch(coefficient_plates(train,input$terms,input$frame,input$raw_predictors,
                                                     input$frequency),error=function(e) NULL)
    plate_bounds <- tryCatch(identification_auto_bounds(list(raw_predictors=input$raw_predictors,
        model=input$frame,frequency=input$frequency),profiles,contrast),error=function(e) NULL)
    fits <- diagnostics <- stats::setNames(vector("list",length(families)),families)
    evaluated <- lapply(families,function(family) {
        tryCatch(fit_prepared_mic(input,family,n_boot,seed),error=identity)
    })
    tables <- vector("list",length(families))
    for (i in seq_along(families)) {
        family <- families[i]
        m <- evaluated[[i]]
        row <- data.frame(family=family,profile=seq_len(nrow(profiles)),profile_label=labels,
                          reference=ref,comparison=cmp,reference_label=labels[ref],comparison_label=labels[cmp],
                          n=sum(input$frequency),cells=length(input$rows),cluster_status=cluster_status,
                          fit_status="ok",reason="",AIC=NA_real_,BIC=NA_real_,ratio=NA_real_,
                          ratio_low=NA_real_,ratio_high=NA_real_,ratio_method=NA_character_,
                          ratio_status=NA_character_,ratio_reason=NA_character_,pivotal_clusters=NA_character_,
                          conf.level=conf.level,n_clusters=NA_integer_,
                          n_reference_clusters=NA_integer_,n_comparison_clusters=NA_integer_,
                          n_shared_clusters=NA_integer_,
                          ratio_n_contributing=NA_integer_,ratio_ci_note=NA_character_,
                          range_low=NA_real_,range_high=NA_real_,range_basis=NA_character_,range_scope=NA_character_,
                          turnbull_max_abs_difference=NA_real_,turnbull_converged=NA)
        for (prefix in c("MIC50","MIC90")) {
            for (suffix in c("","_low","_high","_panel_fraction"))
                row[[paste0(prefix,suffix)]] <- NA_real_
            for (suffix in c("_extrapolated","_ci_outside_range"))
                row[[paste0(prefix,suffix)]] <- NA
            for (suffix in c("_method","_status","_reason"))
                row[[paste0(prefix,suffix)]] <- NA_character_
        }
        row[c("fixed_by_plate","plate_note")] <- plate_columns(NULL)
        if (inherits(m,"error")) {
            row$fit_status <- "failed"
            row$reason <- conditionMessage(m)
            row$ratio_reason <- row$reason
            row$ratio_status <- location_ratio_status(m, dx)
            row$ratio_ci_note <- row$reason
        } else {
            fit_call$dist <- family
            fit_call$seed <- seed
            m$call <- fit_call
            fits[[i]] <- m
            row$AIC <- stats::AIC(m)
            row$BIC <- stats::BIC(m)
            method <- uncertainty_methods(m,default_uncertainty(m,"auto"))
            row[c("fixed_by_plate","plate_note")] <- plate_columns(plate_bounds)
            effect <- target_uncertainty(m,dx,of,0,0,conf.level,method,"wald")
            row$ratio <- exp(effect$estimate)
            row$ratio_low <- exp(effect$low)
            row$ratio_high <- exp(effect$high)
            row$ratio_method <- effect$method
            row$ratio_status <- effect$status
            row$ratio_reason <- effect$reason
            row$ratio_n_contributing <- effect$n_contributing
            row$pivotal_clusters <- effect$pivotal_clusters
            group <- infer_contrast_group(m,profiles,contrast)
            counts <- contrast_group_counts(m,profiles,contrast,group,m$bootstrap$cluster_id)
            row$n_clusters <- if (!is.null(input$id)) length(unique(input$id)) else NA_integer_
            row$n_reference_clusters <- unname(counts["reference"])
            row$n_comparison_clusters <- unname(counts["comparison"])
            row$n_shared_clusters <- unname(counts["shared"])
            row$ratio_ci_note <- ci_interpretation(method,effect$status,effect$reason,
                                                   effect$n_contributing,counts)
            q <- quantiles_with_design(m,design,c(.5,.9),conf.level,default_uncertainty(m,"auto"))
            ranges <- c("range_low","range_high","range_basis","range_scope")
            row[ranges] <- q[q$prob==.5,ranges,drop=FALSE]
            for (p in c(.5,.9)) {
                v <- q[q$prob==p,]
                prefix <- paste0("MIC",p*100)
                values <- v[c("estimate","conf.low","conf.high","panel_span_fraction","extrapolated",
                              "ci_outside_range","method","status","reason")]
                row[paste0(prefix,c("","_low","_high","_panel_fraction","_extrapolated",
                                    "_ci_outside_range","_method","_status","_reason"))] <- values
            }
            d <- turnbull_diagnostic(m,by=by)
            diagnostics[[i]] <- d
            row$turnbull_max_abs_difference <- max(d$summary$max_abs_difference)
            row$turnbull_converged <- all(d$summary$converged)
        }
        for (name in names(support)) row[[name]] <- support[[name]]
        tables[[i]] <- cbind(row,profile_ranges_table)
    }
    structure(list(table=do.call(rbind,tables),profiles=profiles,analysis_rows=input$rows,
         frequency=input$frequency,contrast_rows=matched,models=fits,diagnostics=diagnostics,
         plate_bounds=plate_bounds,words=profile_words(prototype,profiles,contrast),
         group_words=group_words(profiles,contrast,infer_contrast_group(list(model=input$frame),profiles,contrast)),
         unit=if (!is.null(input$id)) unit_name(fit_call$cluster)),class="micsurv_comparison")
}

print.micsurv_comparison <- function(x, ...) {
    all <- x$table
    t <- all[!duplicated(all$family),,drop=FALSE]
    ready <- is.finite(t$ratio) & t$ratio>0
    r <- t[c(which(ready),1L)[1L],,drop=FALSE]
    words <- if (is.null(x$words)) c(r$reference_label,r$comparison_label) else x$words
    say(ratio_words(words,r$ratio,r$ratio_low,r$ratio_high,r$conf.level,r$ratio_reason,r$held_fixed,r$plate_note,x$unit))
    if (!any(is.finite(all$AIC))) {
        say("None of the three distributions could be fitted, so there is no MIC50 or MIC90 calculated by the model either.")
        return(invisible(x))
    }
    if (sum(ready)>1L) say(sprintf("This is the %s distribution. Over the %d distributions the ratio runs from %s to %s.",
        r$family,sum(ready),plain_number(min(t$ratio[ready])),plain_number(max(t$ratio[ready]))))
    say(unit_words(r$ratio_method,x$unit,r$n_clusters,
        c(r$n_reference_clusters,r$n_comparison_clusters,r$n_shared_clusters),
        if (is.null(x$group_words)) words else x$group_words,
        r$ratio_n_contributing,NA,is.finite(r$ratio_low)))
    show <- data.frame(distribution=t$family,ratio=plain_number(t$ratio),low=plain_number(t$ratio_low),
        high=plain_number(t$ratio_high),dilutions=plain_dilutions(log2(t$ratio)),
        AIC=ifelse(is.na(t$AIC),"-",sprintf("%.1f",t$AIC)),status=ifelse(ready,t$ratio_status,t$fit_status),
        stringsAsFactors=FALSE)
    print_plain(show)
    cat("MIC50 and MIC90 in mg/L calculated by the model, with ",plain_level(r$conf.level)," intervals:\n",sep="")
    value <- function(p) with_limits(all[[p]],all[[paste0(p,"_low")]],all[[paste0(p,"_high")]])
    outside <- all$MIC50_extrapolated | all$MIC90_extrapolated
    show <- data.frame(distribution=all$family,group=all$profile_label,MIC50=value("MIC50"),
        MIC90=value("MIC90"),outside_plate=ifelse(is.na(outside),"-",ifelse(!outside,"no",
            ifelse(all$MIC50_extrapolated & all$MIC90_extrapolated,"both",
                   ifelse(all$MIC50_extrapolated,"MIC50","MIC90")))),
        stringsAsFactors=FALSE)
    print_plain(show)
    if (any(outside,na.rm=TRUE))
        say("Outside the plate: the value calculated by the model does not lie between two tested concentrations.")
    say("A lower AIC means that the distribution fits these MICs better; it does not show that it fits well.")
    invisible(x)
}

scale_comparison <- function(out) {
    tab <- do.call(rbind,lapply(names(out$diagnostics),function(key) {
        info <- out$diagnostics[[key]]
        sigma <- rep_len(unname(out[[key]]$scale),2L)
        k <- length(info$theta)
        data.frame(model=key,family=out$common$dist,n=stats::nobs(out$common),
            cells=nrow(out$common$x),parameters=k,logLik=info$loglik,AIC=2*(k-info$loglik),
            sigma_reference=sigma[1L],sigma_comparison=sigma[2L],unit="natural log MIC",
            score_norm=info$score_norm,min_correlation_eigenvalue=info$min_correlation_eigenvalue)
    }))
    tab$delta_AIC <- tab$AIC-tab$AIC[1L]
    tab
}
