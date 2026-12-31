# The external engine works on log2 MIC. Both stages are refitted in every
# resample of whole independent units, so nuisance distribution uncertainty is
# included. A median of dilution readings moves in steps when one unit is left
# out, which makes the delete-one jackknife variance of a median unreliable;
# the default interval therefore resamples whole units (cluster bootstrap,
# percentile limits). The delete-one estimates are still returned, as a
# record of how far a single unit moves the result.
mic_median_sensitivity <- function(report, breaks_log2, conf.level=NULL,
        uncertainty=c("cluster_bootstrap","cluster_jackknife_t"), n_boot=999L, seed=1L) {
    uncertainty <- match.arg(uncertainty)
    if (!is.numeric(n_boot) || length(n_boot)!=1L || is.na(n_boot) || n_boot<99 || n_boot!=round(n_boot))
        stop("n_boot must be an integer of at least 99.")
    if (!is.null(seed) && (!is.numeric(seed) || length(seed)!=1L || is.na(seed) || seed<0 || seed!=round(seed)))
        stop("seed must be NULL or a nonnegative integer.")
    if (!inherits(report,"mic_contrast_report")) stop("Supply a mic_contrast_report() object.")
    valid_grid <- function(v) is_numeric_vector(v) && length(v)>=3L &&
        all(is.finite(v)) && !is.unsorted(v,strictly=TRUE)
    multi <- is.list(breaks_log2)
    if (multi && (is.data.frame(breaks_log2) || !length(breaks_log2) ||
        is.null(names(breaks_log2)) || anyNA(names(breaks_log2)) ||
        any(!nzchar(trimws(names(breaks_log2)))) || anyDuplicated(names(breaks_log2))))
        stop("Supply a nonempty list of grids with unique names.")
    grids <- if (multi) breaks_log2 else list(breaks_log2)
    if (!all(vapply(grids,valid_grid,logical(1))))
        stop("breaks_log2 needs at least three increasing numbers, the log2 of concentrations in mg/L: ",
             "log2(c(1, 2, 4, 8)) for a plate from 1 to 8 mg/L.")
    fits <- lapply(grids,function(v) median_grid_fit(report,v,conf.level,uncertainty,as.integer(n_boot),seed))
    if (!multi) return(fits[[1L]])
    # Preserve grid names and unsuccessful fits. No outcome-based
    # choice among the candidate nuisance distributions is made.
    stack <- function(field) {
        z <- do.call(rbind,Map(function(g,fit) {
            part <- fit[[field]]
            data.frame(grid=rep(g,nrow(part)),part)
        },names(grids),fits))
        rownames(z) <- NULL
        z
    }
    list(table=stack("table"),deletions=stack("deletions"),breaks_log2=grids,
        ctqr_version=fits[[1L]]$ctqr_version,pch_version=fits[[1L]]$pch_version)
}

median_grid_fit <- function(report, breaks_log2, conf.level, uncertainty="cluster_bootstrap",
                            n_boot=999L, seed=1L) {
    if (!requireNamespace("ctqr",quietly=TRUE) || !requireNamespace("pch",quietly=TRUE))
        stop("This analysis needs the optional packages ctqr and pch, which are not installed. ",
             "mic_quantile_bound_ci() gives the range that the MICs allow for the MIC50 without them.")
    t <- report$table[1L,,drop=FALSE]
    if (is.null(conf.level)) conf.level <- t$conf.level
    check_conf_level(conf.level)
    row <- t[c("organism","antibiotic","reference_label","comparison_label","formula","n","cluster_column",
               "n_clusters","n_reference_profile","n_comparison_profile","profile_support",
               "reference_predictor_support","comparison_predictor_support")]
    row$estimator <- "Frumento interval-censored conditional median regression"
    row$method <- uncertainty
    row$conf.level <- conf.level
    row$AFT_ratio <- t$ratio
    row$ratio <- row$log2_shift <- row$conf.low <- row$conf.high <- NA_real_
    row$n_requested <- NA_integer_
    row$n_successful <- 0L
    row$deletion_low <- row$deletion_high <- NA_real_
    row$median_stable <- NA
    row$status <- "fit_unavailable"
    row$reason <- t$reason
    deletion <- data.frame(cluster=character(),shift_log2=numeric(),reason=character())
    result <- function() list(table=row,deletions=deletion,breaks_log2=breaks_log2,
                              ctqr_version=as.character(utils::packageVersion("ctqr")),
                              pch_version=as.character(utils::packageVersion("pch")))
    model <- report$comparison$models[[t$family]]
    if (is.null(model)) return(result())
    if (!is.finite(t$ratio)) {
        row$status <- t$status
        return(result())
    }
    # ctqr 2.2 uses the physical row count in its treatment of open ends.
    # Its case weights do not reproduce the estimator fitted to isolate records.
    if (any(model_frequency(model) != 1)) {
        row$status <- "individual_records_required"
        row$reason <- "Supply individual measurement records for the validated ctqr sensitivity analysis."
        return(result())
    }
    x <- model$x
    design <- prediction_design(model,report$comparison$profiles)
    dx <- design$x[2,,drop=FALSE]-design$x[1,,drop=FALSE]
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- numeric(nrow(x))
    shift <- diff(design$offset)/log(2)
    b <- mic_intervals(model$y)
    b$left <- log2(b$left)-offset/log(2)
    b$right <- log2(b$right)-offset/log(2)
    edges <- unlist(b,use.names=FALSE)
    edges <- edges[is.finite(edges)]
    if (min(edges)<min(breaks_log2) || max(edges)>max(breaks_log2))
        stop("breaks_log2 must reach from the lowest to the highest finite limit of the MICs, here ",
             signif(min(edges),4)," to ",signif(max(edges),4)," on the log2 scale of mg/L (known offsets subtracted).")
    b$left[!is.finite(b$left)] <- NA_real_
    b$right[!is.finite(b$right)] <- NA_real_
    # keep: a logical mask or a vector of row numbers; rows may repeat in a resample.
    estimate <- function(keep) {
        tryCatch({
            basis <- deletion_basis(x[keep,,drop=FALSE],dx)
            xb <- x[keep,basis,drop=FALSE]
            is_intercept <- colnames(xb)=="(Intercept)"
            pred <- xb[,!is_intercept,drop=FALSE]
            colnames(pred) <- paste0("v",seq_len(ncol(pred)),recycle0=TRUE)
            d <- data.frame(b[keep,,drop=FALSE],pred)
            f <- stats::reformulate(colnames(pred),response="survival::Surv(left,right,type='interval2')",
                                    intercept=any(is_intercept))
            arguments <- list(formula=f,data=d,breaks=breaks_log2)
            # pch reports recoverable numerical retries on the message stream.
            invisible(utils::capture.output(cdf <- do.call(pch::pchreg,arguments),type="message"))
            if (cdf$conv.status!=0) stop("Conditional distribution failed to converge.")
            arguments$breaks <- NULL
            arguments$CDF <- cdf
            arguments$p <- .5
            invisible(utils::capture.output(m <- do.call(ctqr::ctqr,arguments),type="message"))
            coef <- as.matrix(m$coefficients)[,1L]
            target <- c(dx[,basis[is_intercept]],dx[,basis[!is_intercept]])
            if (!isTRUE(unname(m$converged)) || length(coef)!=length(target) || any(!is.finite(coef)))
                stop("Median regression did not yield finite, converged coefficients.")
            list(value=unname(sum(target*coef)+shift),reason="")
        },error=function(e) list(value=NA_real_,reason=conditionMessage(e)))
    }
    point <- estimate(rep(TRUE,nrow(x)))
    if (!is.finite(point$value)) {
        row$status <- "median_fit_failed"
        row$reason <- point$reason
        return(result())
    }
    row$log2_shift <- point$value
    row$ratio <- 2^point$value
    if (!is.finite(row$ratio) || row$ratio <= 0) {
        row$status <- "median_fit_failed"
        row$reason <- "The fitted ratio exceeds the representable range."
        row$ratio <- NA_real_
        return(result())
    }
    id <- model$bootstrap$cluster_id
    if (is.null(id)) {
        row$status <- "no_cluster_id"
        row$reason <- "Whole-unit uncertainty requires a herd or laboratory identifier."
        return(result())
    }
    support <- contrast_support(model$bootstrap$design,dx,FALSE)
    groups <- unique(id)
    if (length(groups)<2L || support$essential>0L || support$contributing<2L ||
        nzchar(support$pivotal) || nzchar(support$uncertain)) {
        row$status <- "insufficient_cluster_support"
        row$reason <- paste("Independent support for this contrast is insufficient.",
                            paste(c(support$pivotal,support$uncertain)[nzchar(c(support$pivotal,support$uncertain))],collapse=", "))
        return(result())
    }
    fits <- lapply(groups,function(h) estimate(id!=h))
    values <- vapply(fits,"[[",numeric(1),"value")
    deletion <- data.frame(cluster=groups,shift_log2=values,reason=vapply(fits,"[[",character(1),"reason"))
    if (any(is.finite(values))) {
        row$deletion_low <- 2^min(values,na.rm=TRUE)
        row$deletion_high <- 2^max(values,na.rm=TRUE)
        # One unit should not move a median by more than a dilution. When it does, the
        # median of a group lies between two populations and is an unsteady summary.
        row$median_stable <- diff(range(values,na.rm=TRUE)) <= 1
    }
    unsteady <- paste("Leaving out a single unit moves the ratio by more than one dilution, which",
        "happens when a median lies between two populations. The share of isolates above a",
        "concentration is the steadier summary for these data.")
    if (uncertainty=="cluster_bootstrap") {
        # Whole units are drawn with replacement; a draw that loses one arm of the
        # contrast or fails to fit is counted and left out of the limits.
        rows_of <- split(seq_along(id),match(id,groups))
        if (!is.null(seed)) {
            if (exists(".Random.seed",envir=globalenv(),inherits=FALSE)) {
                old <- get(".Random.seed",envir=globalenv(),inherits=FALSE)
                on.exit(assign(".Random.seed",old,envir=globalenv()),add=TRUE)
            } else on.exit(suppressWarnings(rm(".Random.seed",envir=globalenv())),add=TRUE)
            set.seed(seed)
        }
        draws <- vapply(seq_len(n_boot),function(i) {
            take <- unlist(rows_of[sample.int(length(groups),length(groups),replace=TRUE)],use.names=FALSE)
            estimate(take)$value
        },numeric(1))
        row$n_requested <- n_boot
        row$n_successful <- sum(is.finite(draws))
        if (row$n_successful < .9*n_boot) {
            row$status <- "bootstrap_failed"
            row$reason <- sprintf("The median fit succeeded in %d of %d resamples of whole units.",
                                  row$n_successful,n_boot)
        } else {
            q <- stats::quantile(draws[is.finite(draws)],c((1-conf.level)/2,1-(1-conf.level)/2),
                                 names=FALSE,type=6)
            row$conf.low <- 2^q[1L]
            row$conf.high <- 2^q[2L]
            if (is.finite(row$conf.high) && row$conf.low>0) {
                row$status <- "ok"
                row$reason <- if (identical(row$median_stable,FALSE)) unsteady else ""
            } else {
                row$status <- "unbounded_interval"
                row$reason <- "The interval exceeds the representable positive ratio range."
                row$conf.low <- row$conf.high <- NA_real_
            }
        }
        return(result())
    }
    row$n_requested <- length(groups)
    row$n_successful <- sum(is.finite(values))
    if (any(!is.finite(values))) {
        row$status <- "deletion_failed"
        row$reason <- paste("Median fit failed after omission of",paste(groups[!is.finite(values)],collapse=", "))
    } else {
        g <- length(values)
        se <- sqrt((g-1)/g*sum((values-mean(values))^2))
        if (se<=sqrt(.Machine$double.eps)) {
            row$status <- "degenerate_deletions"
            row$reason <- "Deleted-unit estimates give effectively zero variability."
        } else {
            margin <- stats::qt((1-conf.level)/2,g-1,lower.tail=FALSE)*se
            row$conf.low <- 2^(point$value-margin)
            row$conf.high <- 2^(point$value+margin)
            if (is.finite(row$conf.high) && row$conf.low>0) {
                row$status <- "ok"
                row$reason <- ""
            } else {
                row$status <- "unbounded_interval"
                row$reason <- "The interval exceeds the representable positive ratio range."
                row$conf.low <- row$conf.high <- NA_real_
            }
        }
    }
    result()
}

append_median_comparison <- function(report,breaks) {
    fit <- mic_median_sensitivity(report,breaks)
    m <- fit$table
    a <- report$table
    report$median_sensitivity <- fit
    if (is.list(breaks)) {
        # Every AFT uncertainty method is contrasted with every grid.
        rows <- expand.grid(af=seq_len(nrow(a)),mg=seq_len(nrow(m)),KEEP.OUT.ATTRS=FALSE)
        a <- a[rows$af,,drop=FALSE]
        m <- m[rows$mg,,drop=FALSE]
    }
    report$median_comparison <- data.frame(organism=a$organism,antibiotic=a$antibiotic,
        reference=a$reference_label,comparison=a$comparison_label,formula=a$formula,
        n=a$n,n_clusters=a$n_clusters,reference_profile_clusters=a$reference_n_profile_clusters,
        comparison_profile_clusters=a$comparison_n_profile_clusters,conf.level=a$conf.level,AFT_family=a$family,
        AFT_ratio=a$ratio,AFT_low=a$conf.low,AFT_high=a$conf.high,AFT_method=a$method,
        AFT_status=a$status,AFT_reason=a$reason,median_ratio=m$ratio,median_low=m$conf.low,
        median_high=m$conf.high,median_method=m$method,median_status=m$status,median_reason=m$reason,
        panel_comparison=a$panel_comparison,interpretation=paste("AFT assumes a common distribution shift.",
            "Both methods depend on independent group replication; finite limits alone do not ensure nominal coverage."))
    if (is.list(breaks)) report$median_comparison$grid <- m$grid
    report
}
