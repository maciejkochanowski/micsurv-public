check_mic_model <- function(model) {
    if (!inherits(model, "micsurv") || !inherits(model, "survreg")) {
        stop("Supply a model fitted by fit_micsurv().", call. = FALSE)
    }
}

prediction_design <- function(model, newdata) {
    if (is.null(newdata)) {
        x <- model$x
        offset <- stats::model.offset(model$model)
    } else {
        if (!is.data.frame(newdata) || !nrow(newdata)) {
            stop("newdata must be a nonempty data frame of predictor profiles.", call. = FALSE)
        }
        terms <- stats::delete.response(model$terms)
        frame <- stats::model.frame(terms, newdata, xlev = model$xlevels, na.action = stats::na.fail)
        x <- stats::model.matrix(terms, frame, contrasts.arg = model$contrasts)
        if (!identical(colnames(x), names(stats::coef(model))) || nrow(x) != nrow(newdata)) {
            stop("newdata must produce the same design columns as the fitted model.", call. = FALSE)
        }
        offset <- stats::model.offset(frame)
    }
    if (is.null(offset)) offset <- rep(0, nrow(x))
    if (any(!is.finite(x)) || any(!is.finite(offset))) stop("Nonfinite predictor or offset.")
    list(x = x, offset = offset, eta = drop(x %*% stats::coef(model)) + offset)
}

mic_intervals <- function(y) {
    status <- y[, "status"]
    data.frame(left = ifelse(status == 2, 0, y[, 1L]),
               right = ifelse(status == 0, Inf, ifelse(status == 2, y[, 1L], y[, 2L])))
}

profile_keys <- function(x, offset) {
    # Textual round-trip precision avoids conflating nearby numeric profiles.
    columns <- as.data.frame(cbind(x, offset), optional = TRUE)
    do.call(paste, lapply(columns, function(z) sprintf("%.17g", z + 0)))
}

profile_ranges <- function(model, design, profile, estimate, prob = NULL) {
    train <- prediction_design(model, NULL)
    groups <- split(seq_len(nrow(train$x)), profile_keys(train$x, train$offset))
    keys <- profile_keys(design$x, design$offset)[profile]
    matched <- keys %in% names(groups)
    # Pool unseen profiles once, even when newdata has many distinct values.
    keys[!matched] <- "<pooled>"
    bounds <- mic_intervals(model$y)
    lo <- ifelse(bounds$left > 0, bounds$left, bounds$right)
    hi <- ifelse(is.finite(bounds$right), bounds$right, bounds$left)
    known <- rep(FALSE, length(lo))
    if (!is.null(model$panel_range)) {
        panel <- model$panel_range
        known <- is.finite(panel$panel_min) & is.finite(panel$panel_max)
        lo[known] <- panel$panel_min[known]
        hi[known] <- panel$panel_max[known]
    }
    w <- model_frequency(model)
    parts <- lapply(split(seq_along(keys), keys), function(rows) {
        ids <- if (matched[rows[1L]]) groups[[keys[rows[1L]]]] else seq_along(lo)
        documented <- ids[known[ids]]
        count <- sum(w[documented])
        total <- sum(w[ids])
        fraction <- rep(NA_real_, length(rows))
        if (count) {
            q <- estimate[rows]
            # Inclusive at both endpoints. Count spans without an n-by-m matrix.
            weight_at <- function(edge, open) {
                ordered <- documented[order(edge[documented])]
                prefix <- c(0,cumsum(w[ordered]))
                prefix[1L+findInterval(q,edge[ordered],left.open=open)]
            }
            entered <- weight_at(lo,FALSE)
            ended <- weight_at(hi,TRUE)
            fraction <- (entered - ended) / count
        }
        basis <- if (count == total) "panel" else if (count) "mixed" else "observed"
        low <- min(lo[ids])
        high <- max(hi[ids])
        # What can be reported for a value that no plate measured: the end of the tested
        # concentrations, where the MICs of the same group put the percentile beyond it too
        limit <- rep(NA_character_, length(rows))
        if (!is.null(prob) && basis == "panel" && matched[rows[1L]]) {
            mics <- mdc_quantiles(bounds[ids, , drop = FALSE], w[ids], prob[rows], total)
            limit[which(estimate[rows] > high & mics$lower >= high)] <- paste0(">", pw_number(high))
            limit[which(estimate[rows] < low & mics$upper <= low)] <- paste0("<=", pw_number(low))
        }
        data.frame(row = rows, range_low = low, range_high = high,
                   range_basis = basis, range_scope = if (matched[rows[1L]]) "matched_profile" else "pooled",
                   n_reference = total, n_known_panels = count, panel_span_fraction = fraction, report_as = limit)
    })
    result <- do.call(rbind, parts)
    result[order(result$row), setdiff(names(result), "row"), drop = FALSE]
}

mic_error_quantile <- function(probs, dist) {
    switch(dist, lognormal = stats::qnorm(probs), loglogistic = stats::qlogis(probs),
           weibull = log(-log1p(-probs)))
}

mic_survival <- function(concentration, eta, scale, dist) {
    z <- (log(concentration) - eta) / scale
    switch(dist, lognormal = stats::pnorm(z, lower.tail = FALSE),
           loglogistic = stats::plogis(z, lower.tail = FALSE), weibull = exp(-exp(z)))
}

predict_mic_quantiles <- function(model, newdata = NULL, probs = c(0.5, 0.9), conf.level = 0.95,
                                 uncertainty = "auto") {
    if (inherits(model,"mic_scale_sensitivity")) {
        if (!identical(uncertainty,"auto")) stop("Use automatic uncertainty for scale sensitivity.")
        if (missing(probs)) probs <- model$probs
        if (missing(conf.level)) conf.level <- model$conf.level
        mdc_probs(probs)
        check_conf_level(conf.level)
        return(quantile_table(scale_predictions(model,newdata,probs,conf.level),model$common,newdata))
    }
    check_mic_model(model)
    check_conf_level(conf.level)
    if (!is_numeric_vector(probs) || !length(probs) || any(!is.finite(probs) | probs <= 0 | probs >= 1)) {
        stop("Supply probabilities strictly between zero and one.", call. = FALSE)
    }
    design <- prediction_design(model,newdata)
    result <- quantiles_with_design(model,design,probs,conf.level,default_uncertainty(model,uncertainty))
    quantile_table(add_predictor_support(model,newdata,result),model,newdata)
}

# A calculated MIC can lie where no plate measured one. The status of the
# calculation stays "ok" there, so the place of the value has its own column.
quantile_table <- function(result,model,newdata) {
    result$tested_range <- ifelse(result$estimate>result$range_high,"above",
        ifelse(result$estimate<result$range_low,"below",
        ifelse(result$panel_span_fraction %in% 0,"between_plates","within")))
    result$profile_label <- quantile_profile_names(model,newdata)[result$profile]
    structure(result,class=c("mic_quantiles","data.frame"),unit=if (!is.null(model$bootstrap)) unit_name(model$call$cluster))
}

# Why a value has no limits, in words
quantile_reason <- function(reason,unit) {
    if (is.null(unit)) unit <- unnamed_unit
    ifelse(reason=="Independent replication is missing for this target.",
        paste0("the value rests on one ",unit," alone, so the isolates do not show how far it varies from one ",unit," to another."),reason)
}

quantile_profile_names <- function(model,newdata) {
    variables <- all.vars(stats::delete.response(model$terms))
    d <- if (!is.null(newdata)) newdata else
        if (is.null(model$raw_predictors)) model$model else model$raw_predictors
    variables <- intersect(variables,names(d))
    if (!length(variables)) return(rep("all isolates",if (is.null(newdata)) nrow(model$x) else nrow(newdata)))
    do.call(paste,c(lapply(variables,function(v) paste0(v,"=",
        if (is.numeric(d[[v]])) pw_number(d[[v]]) else as.character(d[[v]]))),sep=", "))
}

print.mic_quantiles <- function(x, ..., row.names=FALSE) {
    # Columns or rows chosen by the user are shown as a plain table
    if (!all(c("profile_label","prob","estimate","conf.low","conf.high","range_low","range_high","range_basis",
               "range_scope","tested_range","method","report_as") %in% names(x)) || !nrow(x)) {
        print(as.data.frame(x),...,row.names=row.names)
        return(invisible(x))
    }
    d <- as.data.frame(x)
    checked <- all(c("mic_from_data","agrees_with_data","n_matched") %in% names(d))
    # One line per group: without newdata every isolate has its own row
    d <- d[!duplicated(d[intersect(c("model","profile_label","prob","method","estimate"),names(d))]),,drop=FALSE]
    out <- d$tested_range %in% c("above","below","between_plates")
    # Without the concentrations of every plate only the MICs found are known
    beyond <- out & !d$range_basis %in% "panel"
    out <- out & !beyond
    # The model puts the percentile beyond the plate, the MICs of the same isolates do not
    differ <- out & d$tested_range %in% c("above","below") & d$range_scope=="matched_profile" & is.na(d$report_as)
    k <- nrow(d)
    value <- pw_number(d$estimate,3L)
    if (checked) {
        # Three digits can hide that a value lies just outside the interval
        near <- d$agrees_with_data %in% FALSE & signif(d$estimate,3L)>d$sample_quantile_lower &
            signif(d$estimate,3L)<=d$sample_quantile_upper
        value[near] <- pw_number(d$estimate[near],6L)
    }
    if (any(out)) {
        pw_say(if (all(out)) pw_all(k,"value") else paste(sum(out),"of",k,"values"),
            " calculated by the model ",if (sum(out)==1L) "lies" else "lie"," outside the tested concentrations: no plate measured ",
            if (sum(out)==1L) "it" else "them",".")
        for (side in c("above","below")) {
            i <- out & d$tested_range %in% side
            edge <- unique(if (side=="above") d$range_high[i] else d$range_low[i])
            # The limit can be reported unless the MICs give another value or
            # there are no isolates that could have one
            advise <- !anyNA(d$report_as[i])
            if (any(i)) pw_say(if (sum(i)==1L) (if (sum(out)==1L) "It lies " else "One lies ") else paste(if (sum(i)==sum(out)) "They" else sum(i),"lie "),side," the ",
                if (side=="above") "highest" else "lowest"," tested concentration",
                if (length(edge)!=1L) " of the group." else paste0(", ",pw_number(edge)," mg/L",if (advise) paste0(": report ",
                    if (side=="above") ">" else "<=",pw_number(edge)," mg/L"),"."))
        }
        if (any(d$tested_range[out]=="between_plates"))
            pw_say("Between plates: the value lies above the range of one plate and below that of another.")
    } else if (!any(beyond)) pw_say(pw_all(k,"value")," calculated by the model ",
                  if (k==1L) "lies" else "lie"," within the tested concentrations.")
    if (any(beyond)) pw_say(if (all(beyond)) pw_all(k,"value") else paste(sum(beyond),"of",k,"values"),
        " calculated by the model ",if (sum(beyond)==1L) "lies" else "lie"," outside the concentrations found among the MICs. ",
        "The concentrations of the plate were not given",if (all(d$range_basis[beyond]=="mixed")) " for some isolates",", so it is not known whether a plate could measure ",
        if (sum(beyond)==1L) "it" else "them",".")
    if (checked) {
        bad <- which(d$agrees_with_data %in% FALSE)
        if (length(bad)) {
            low <- d$sample_quantile_lower[bad]
            high <- d$sample_quantile_upper[bad]
            far <- pmax(log2(d$estimate[bad]/high),ifelse(low>0,log2(low/d$estimate[bad]),-Inf))
            far <- if (max(far)<.05) "less than 0.1" else sprintf("%s%.1f",if (length(bad)>1L) "up to " else "",max(far))
            pw_say(if (length(bad)==1L) "One calculated value lies" else paste(length(bad),"calculated values lie"),
                " outside the interval that the MICs allow, by ",far," twofold dilutions",
                if (length(bad)<=3L) paste0(": ",paste0(pw_quantile(d$prob[bad])," of ",d$profile_label[bad]," is ",
                    value[bad]," mg/L by the model, the MICs give ",pw_unit(d$mic_from_data[bad]),
                    ifelse(low>0 & is.finite(high),paste0(" (above ",pw_number(low),", at or below ",pw_number(high),")"),""),
                    collapse="; ")) else " (see the note in the table)",".")
        } else if (any(d$agrees_with_data %in% TRUE & d$tested_range %in% "within")) {
            inside <- d$tested_range %in% "within"
            pw_say(if (k==1L) "It agrees" else "The calculated values within the tested range agree"," with the MICs",
                   if (anyNA(d$agrees_with_data[inside])) " where the group has isolates",".")
        }
    } else if (is.null(d$model)) {
        other <- sum(differ)
        pw_say(if (other) paste0("For ",if (k==1L) "it" else paste(other,"of them")," the MICs of the group give another value: report that one. "),
            "mic_quantile_report() puts the values from the MICs beside ",if (k==1L) "it." else "them.")
    }
    cat("\n")
    report <- if (checked) "" else ifelse(differ,", MICs disagree",ifelse(is.na(d$report_as),"",paste0(", report ",d$report_as)))
    note <- ifelse(beyond,"beyond the MICs found",ifelse(!out,"",
        ifelse(d$tested_range=="between_plates","not measured, between plates",paste0("not measured",report))))
    add <- function(when,text) {
        at <- which(when)
        note[at] <<- paste0(note[at],ifelse(nzchar(note[at]),"; ",""),text)
    }
    if (checked) {
        add(d$agrees_with_data %in% FALSE,"outside the MICs")
        add(d$n_matched==0,"no isolates")
    }
    if (!is.null(d$predictor_support)) add(d$predictor_support %in% "extrapolation","outside the values studied")
    limits <- ifelse(is.finite(d$conf.low) & is.finite(d$conf.high),
                     paste(pw_number(d$conf.low,3L),"to",pw_number(d$conf.high,3L)),"-")
    # Names of the columns go to the heading if they are the same in every line
    pattern <- "(^|, )[^=,]+="
    named <- unique(regmatches(d$profile_label,gregexpr(pattern,d$profile_label)))
    label <- if (length(named)==1L) gsub(pattern,"\\1",d$profile_label) else d$profile_label
    tab <- data.frame(label,quantile=pw_quantile(d$prob))
    names(tab)[1L] <- if (length(named)==1L && length(named[[1L]]))
        paste(gsub("^, |=$","",named[[1L]]),collapse=", ") else "group"
    word <- function(x,words) ifelse(x %in% names(words),words[x],x)
    if (!is.null(d$model)) tab <- cbind(model=word(d$model,c(common="same spread",separate="own spread")),tab)
    if (checked) {
        tab$isolates <- pw_number(d$n_matched)
        tab[["from MICs"]] <- ifelse(is.na(d$mic_from_data),"-",d$mic_from_data)
    }
    tab$model_value <- value
    names(tab)[names(tab)=="model_value"] <- "by model"
    level <- unique(d$conf.level)
    tab[[if (length(level)==1L) paste0(format(100*level),"% limits") else "limits"]] <- limits
    if (length(unique(d$method))>1L) tab[["limits by"]] <- word(d$method,c(delta="model",
        cluster_bootstrap="resampling",cluster_sandwich="sandwich",cluster_cr2="sandwich CR2"))
    if (any(nzchar(note))) tab$note <- note
    pw_table(utils::head(tab,40L),...)
    if (nrow(tab)>40L) pw_say(nrow(tab)-40L," more lines; as.data.frame() gives all of them.")
    pw_say("MICs in mg/L.",if (checked) paste0(" From MICs: the value that the isolates of the group give without a model."),
           if (any(grepl("outside the MICs",note,fixed=TRUE))) " Outside the MICs: not in the interval that they allow.",
           if (any(grepl("no isolates",note,fixed=TRUE))) " No isolates: no isolates in this group, a value from the model alone.")
    if (checked) for (v in pw_mic_notes(d$mic_from_data)) pw_say(v)
    if (any(limits=="-")) {
        why <- if (!is.null(d$reason)) unique(quantile_reason(d$reason[limits=="-" & nzchar(d$reason)],attr(x,"unit")))
        pw_say("Limits marked - are not available",if (length(stats::na.omit(why))) paste0(": ",paste(sub("[.]$","",why),collapse="; ")),".")
    }
    invisible(x)
}

add_predictor_support <- function(model,newdata,result) {
    if (is.null(newdata)) {
        result$predictor_support <- "observed"
        result$predictor_ranges <- NA_character_
        return(result)
    }
    train <- if (is.null(model$raw_predictors)) model$model else model$raw_predictors
    info <- predictor_support(train,newdata,all.vars(stats::delete.response(model$terms)))
    result$predictor_support <- info$predictor_support[result$profile]
    result$predictor_ranges <- info$predictor_ranges[result$profile]
    result
}

quantiles_with_design <- function(model,design,probs,conf.level,uncertainty) {
    i <- rep(seq_len(nrow(design$x)), each = length(probs))
    p <- rep(probs, times = nrow(design$x))
    z <- mic_error_quantile(p, model$dist)
    x <- design$x[i, ,drop=FALSE]
    offset <- design$offset[i]
    key <- profile_keys(cbind(x,z),offset)
    first <- !duplicated(key)
    index <- match(key,key[first])
    methods <- uncertainty_methods(model,uncertainty)
    parts <- lapply(methods,function(m) {
        r <- target_uncertainty(model,x[first,,drop=FALSE],offset[first],z[first],
                                numeric(sum(first)),conf.level,m,"delta")[index,,drop=FALSE]
        estimate <- exp(r$estimate)
        low <- exp(r$low)
        high <- exp(r$high)
        ranges <- profile_ranges(model,design,i,estimate,p)
        data.frame(profile=i,prob=p,estimate=estimate,conf.low=low,conf.high=high,
                   std.error_log=r$std.error,method=r$method,ranges,
                   extrapolated=estimate<ranges$range_low | estimate>ranges$range_high,
                   ci_outside_range=low<ranges$range_low | high>ranges$range_high,
                   r[,setdiff(names(r),c("estimate","std.error","low","high","method")),drop=FALSE])
    })
    result <- do.call(rbind,parts)
    rownames(result) <- NULL
    result
}

# Match the full fitted design and offset on the retained positive-frequency rows.
matched_design_rows <- function(x, offset, design) {
    if (is.null(offset)) offset <- numeric(nrow(x))
    observed <- profile_keys(x, offset)
    wanted <- profile_keys(design$x, design$offset)
    lapply(wanted, function(key) which(observed == key))
}

contrast_profile_support <- function(rows, frequency, profiles, contrasts) {
    counts <- vapply(rows, function(i) sum(frequency[i]), numeric(1L))
    status <- if (all(counts > 0)) "both_observed" else if (all(counts == 0))
        "both_model_only" else if (counts[1L] == 0) "reference_model_only" else "comparison_model_only"
    variables <- intersect(names(profiles), contrasts)
    fixed <- variables[vapply(profiles[variables], function(v) length(unique(v))==1L, logical(1L))]
    data.frame(n_reference_profile = counts[1L], n_comparison_profile = counts[2L],
               profile_support = status, held_fixed = paste(fixed, collapse = ", "),
               stringsAsFactors = FALSE)
}

# Predictions from the two fits share the original model terms, contrasts
# and panel metadata, with a separate derivative for each log scale.
scale_predictions <- function(out,newdata,probs,conf.level) {
    if (out$status!="ok") stop(out$reason)
    model <- out$common
    design <- prediction_design(model,newdata)
    arm <- if (is.null(newdata)) out$arm else
        match(newdata[[out$group]],out$profiles[[out$group]])
    if (length(arm)!=nrow(design$x) || anyNA(arm)) stop("Prediction outside the two fitted groups.")
    i <- rep(seq_len(nrow(design$x)),each=length(probs))
    p <- rep(probs,nrow(design$x))
    z <- mic_error_quantile(p,model$dist)
    do.call(rbind,lapply(names(out$diagnostics),function(key) {
        m <- out[[key]]
        index <- if (key=="separate") arm[i] else rep(1L,length(i))
        scale_part <- z*unname(m$scale[index])
        eta <- drop(design$x %*% stats::coef(m))+design$offset
        logq <- eta[i]+scale_part
        grad <- cbind(design$x[i,,drop=FALSE],scale_part*diag(length(m$scale))[index,,drop=FALSE])
        se <- sqrt(rowSums((grad%*%out$diagnostics[[key]]$V)*grad))
        if (out$clustered) se[] <- NA_real_
        margin <- wald_critical(conf.level)*se
        estimate <- exp(logq)
        ranges <- profile_ranges(model,design,i,estimate,p)
        tab <- data.frame(model=key,profile=i,prob=p,estimate=estimate,
            conf.low=exp(logq-margin),conf.high=exp(logq+margin),std.error_log=se,
            conf.level=conf.level,method=if (out$clustered) "unavailable" else "delta",ranges,
            extrapolated=estimate<ranges$range_low | estimate>ranges$range_high,
            ci_outside_range=exp(logq-margin)<ranges$range_low | exp(logq+margin)>ranges$range_high,
            status=if (out$clustered) "clustered" else "ok")
        rownames(tab) <- NULL
        add_predictor_support(model,newdata,tab)
    }))
}
