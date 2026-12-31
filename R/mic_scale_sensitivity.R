# A sensitivity analysis of the *same* interval likelihood. This separate
# result never substitutes a vector of scales into an ordinary micsurv fit.
mic_scale_sensitivity <- function(model, group=NULL, profiles=NULL, probs=c(.5,.9),
        conf.level=.95, profile=TRUE, weights=NULL, thresholds=NULL) {
    unavailable <- function(status, reason) structure(list(status=status, reason=reason,
        table=data.frame(), comparison=data.frame(), standardized=data.frame(),
        cdf=data.frame(), diagnostics=NULL),class="mic_scale_sensitivity")
    source_rows <- model$analysis_rows
    if (inherits(model,"mic_contrast_report")) {
        if (is.null(profiles)) profiles <- model$comparison$profiles
        if (missing(conf.level)) conf.level <- model$table$conf.level[1L]
        m <- model$comparison$models[[model$table$family[1L]]]
        if (is.null(m)) return(unavailable("fit_unavailable",model$table$reason[1L]))
        model <- m
    }
    check_mic_model(model)
    check_conf_level(conf.level)
    mdc_probs(probs)
    if (!is.logical(profile) || length(profile)!=1L || is.na(profile))
        stop("profile must be TRUE or FALSE.")
    vars <- all.vars(stats::delete.response(model$terms))
    if (!is.data.frame(profiles) || nrow(profiles)!=2L || !all(vars %in% names(profiles)) ||
        anyDuplicated(names(profiles))) stop("Supply two complete predictor profiles, reference first.")
    if (!all(vars %in% names(model$raw_predictors)))
        return(unavailable("missing_predictors","Original predictor data are required."))
    profiles <- profiles[vars]
    changed <- vars[vapply(profiles,function(v) length(unique(v))==2L,logical(1))]
    if (is.null(group)) group <- changed
    if (!is.character(group) || length(group)!=1L || !identical(unname(group),unname(changed)))
        stop("The two profiles must differ only in the named group.")
    arm <- match(model$raw_predictors[[group]],profiles[[group]])
    if (anyNA(arm) || !all(1:2 %in% arm))
        return(unavailable("group_unavailable","Require exactly the two requested groups among fitted rows."))
    if (!is.null(weights) && (!is_numeric_vector(weights) || length(weights)!=length(arm) ||
        any(!is.finite(weights) | weights<0) || !is.finite(sum(weights)) ||
        !all(1:2 %in% arm[weights>0])))
        stop("Supply finite nonnegative row masses in fit order with a positive total in each group.")
    if (!is.null(thresholds) && (!is_numeric_vector(thresholds) || !length(thresholds) ||
        any(!is.finite(thresholds) | thresholds<=0) || anyDuplicated(thresholds)))
        stop("Use distinct positive finite thresholds in mg/L.")
    target <- tryCatch(prediction_design(model,profiles),error=identity)
    if (inherits(target,"error")) return(unavailable("profile_unavailable",conditionMessage(target)))
    d <- scale_problem(model,arm)
    if (is.null(thresholds)) {
        cuts <- unlist(mic_intervals(model$y),use.names=FALSE)
        thresholds <- sort(unique(cuts[is.finite(cuts) & cuts>0]))
    }
    checked <- tryCatch({
        separate <- scale_fit_separate(model,d)
        list(common=scale_fit_info(model,d),separate=scale_fit_info(separate,d))
    },error=identity)
    if (inherits(checked,"error")) {
        status <- if (inherits(checked,"micsurv_scale_boundary")) "scale_boundary" else
            if (inherits(checked,"micsurv_scale_unresolved")) "scale_unresolved" else "fit_unresolved"
        return(unavailable(status,conditionMessage(checked)))
    }
    support <- contrast_profile_support(matched_design_rows(d$x,d$offset,target),
        d$frequency,profiles,vars)
    support$reason <- if (support$profile_support=="both_observed") "" else
        "At least one conditional profile has no matching observations. Check predictor support."
    pop <- scale_population(model, group, d, weights)
    pop$excluded_rows <- source_rows[pop$row_weights==0]
    out <- structure(list(status="ok", reason="", common=model, separate=separate,
        group=group, profiles=profiles, arm=arm, design=target, conf.level=conf.level,
        probs=probs, support=support, population=pop, analysis_rows=source_rows,
        diagnostics=checked, clustered=isTRUE(model$bootstrap$n_clusters!=1L),
        one_unit=if (isTRUE(model$bootstrap$n_clusters==1L)) unit_name(model$call$cluster)),class="mic_scale_sensitivity")
    out$comparison <- scale_comparison(out)
    out$quantiles <- scale_predictions(out, profiles, probs, conf.level)
    out$table <- scale_ratios(out,d,profile)
    # One shift gives one ratio for every percentage, so the MIC50 decides about it. With a
    # spread for each group only the ratio of the two MIC50 has been looked at.
    out$plate_bounds <- tryCatch(identification_auto_bounds(model,profiles,1:2),error=function(e) NULL)
    looked_at <- out$table$model=="common" | abs(out$table$prob-.5)<1e-8
    out$table$fixed_by_plate <- ifelse(looked_at,plate_columns(out$plate_bounds)$fixed_by_plate,NA)
    out$words <- profile_words(model,profiles,1:2)
    out$standardized <- out$cdf <- data.frame()
    if (pop$status=="ok") {
        standardized <- lapply(names(checked),function(key)
            scale_standardize(out,key,d,thresholds))
        out$standardized <- do.call(rbind,lapply(standardized,"[[","quantiles"))
        out$cdf <- do.call(rbind,lapply(standardized,"[[","cdf"))
    }
    out
}

# Standardize over the pooled distribution of covariate profiles observed
# in *both* groups. Supplied masses instead reproduce the two fixed designs
# of a distribution report, including overlap or cluster weights.
scale_population <- function(model,group,d,weights) {
    others <- setdiff(names(model$raw_predictors),group)
    keys <- lapply(model$raw_predictors[others],function(v) match(v,unique(v)))
    key <- if (length(keys)) do.call(paste,unname(keys)) else rep("all",length(d$arm))
    shared <- intersect(key[d$arm==1L], key[d$arm==2L])
    pooled <- is.null(weights)
    if (pooled) {
        mass <- function(code) {
            k <- match(code,unique(code))
            as.vector(rowsum(d$frequency,k,reorder=FALSE))[k]
        }
        weights <- d$frequency*mass(key)/mass(paste(key,d$arm))
        weights[!key %in% shared] <- 0
    }
    usable <- any(weights>0)
    if (usable) for (j in 1:2) {
        i <- d$arm==j
        weights[i] <- weights[i]/sum(weights[i])
    }
    list(status=if (usable) "ok" else "no_shared_profiles",
         target=if (pooled) "pooled_shared_profiles" else "supplied_arm_weights",
         n_shared_profiles=length(shared), n_profiles=length(unique(key)),
         excluded_observations=sum(d$frequency[weights==0]),
         row_weights=weights)
}

scale_standardize <- function(out,key,d,thresholds) {
    m <- out[[key]]
    weights <- out$population$row_weights
    arms <- lapply(1:2,function(j) {
        i <- d$arm==j & weights>0
        sig <- rep_len(m$scale,2)[j]
        X <- d$x[i,,drop=FALSE]
        w <- weights[i]
        q <- exp(mdc_aft_mixture(stats::coef(m),sig,X,d$offset[i],w,
            out$probs,d$dist,gradient=FALSE)$value)
        eta <- drop(X%*%stats::coef(m))+d$offset[i]
        cdf <- vapply(thresholds,function(t)
            sum(w*exp(scale_tails((log(t)-eta)/sig,d$dist)$F)),numeric(1))
        list(q=q,cdf=cdf,span=mdc_panel_span(q,out$common$panel_range,weights*(d$arm==j)))
    })
    a <- arms[[1L]]
    b <- arms[[2L]]
    list(quantiles=data.frame(model=key,prob=out$probs,ref=a$q,cmp=b$q,
             conditional=out$table$ratio[out$table$model==key],marginal=b$q/a$q,
             reference_panel_mass=a$span,comparison_panel_mass=b$span,
             extrapolated=a$span < 1-1e-12 | b$span < 1-1e-12),
         cdf=data.frame(model=key,threshold=thresholds,reference=a$cdf,comparison=b$cdf,
                        difference_pp=100*(b$cdf-a$cdf)))
}

print.mic_scale_sensitivity <- function(x,...) {
    if (x$status!="ok") {
        say(paste0("No ratio with a spread of its own for each group could be calculated: ",plain_reason(x$reason),"."))
        return(invisible(x))
    }
    t <- x$table
    words <- if (is.null(x$words)) profile_labels(x$profiles,1:2) else x$words
    label <- paste0("MIC",signif(100*t$prob,5))
    common <- t$model=="common"
    held <- setdiff(names(x$profiles),x$group)
    say(sprintf("With the same spread of MICs in both groups the MICs for %s are %s times those for %s, calculated by the model%s.",
                words[2L],plain_number(t$ratio[common][1L]),words[1L],
                if (length(held)) paste(" with",paste(held,collapse=", "),"held equal") else ""),
        sprintf("When each group has a spread of its own the ratio is %s.",
                paste(plain_number(t$ratio[!common]),"at the",label[!common],collapse=" and ")))
    say(plate_ratio_note(x$plate_bounds))
    show <- data.frame(spread=ifelse(common,"same","own"),at=label,
        ratio=with_limits(t$ratio,t$conf.low,t$conf.high),
        dilutions=plain_dilutions(log2(t$ratio)),
        outside_plate=ifelse(is.na(t$extrapolated),"-",ifelse(t$extrapolated,"yes","no")),stringsAsFactors=FALSE)
    if (any(!is.na(t$profile.low) | !is.na(t$profile.high)))
        show$likelihood_interval <- ifelse(is.na(t$profile.low) | is.na(t$profile.high),t$profile_status,
            paste(plain_number(t$profile.low),"to",plain_number(t$profile.high)))
    print_plain(show)
    if (any(t$extrapolated,na.rm=TRUE))
        say("Outside the plate: the MIC calculated for at least one group does not lie between two tested concentrations.")
    if (nzchar(x$support$reason)) say(x$support$reason)
    if (nrow(x$standardized)) {
        s <- x$standardized
        pooled <- x$population$target=="pooled_shared_profiles"
        say(paste0("Population of the study: MICs in mg/L calculated by the model",if (!pooled) ", both groups with the weights given" else
                  if (length(held)) sprintf(", both groups with the same %s, as their isolates have together",paste(held,collapse=", ")),":"))
        show <- data.frame(spread=ifelse(s$model=="common","same","own"),at=paste0("MIC",signif(100*s$prob,5)),
            plain_number(s$ref),plain_number(s$cmp),ratio=plain_number(s$marginal),stringsAsFactors=FALSE)
        names(show)[3:4] <- words
        print_plain(show)
        if (x$population$excluded_observations>0)
            say(sprintf("%s isolates are left out here, because %s.",format(x$population$excluded_observations),
                        if (pooled) "their other characteristics occur in one group only" else "their weight is zero"))
    } else say("Population of the study: not calculated, because the two groups share no combination of the other characteristics.")
    say(if (x$clustered) "No intervals are given, because the isolates come from units such as laboratories and these are not counted here."
        else if (!is.null(x$one_unit)) one_unit_words(x$one_unit)
        else sprintf("The %s intervals count every isolate as independent.",plain_level(x$conf.level)),
        "This comparison shows how much the ratio depends on the spread; it does not show which of the two models is right.")
    invisible(x)
}
