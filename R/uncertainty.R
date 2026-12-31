# Store small factors for the cluster row spaces. In orthonormal coordinates a
# contrast has unit length independent of coding and measurement units.
# Two disjoint adjusted intervals with identical design rows certify dispersion.
# Deleting any lab outside such a pair cannot remove that certificate.
scale_deletion_candidates <- function(model,id,offset) {
    bounds <- mic_intervals(model$y)
    lo <- log(bounds$left)-offset
    hi <- log(bounds$right)-offset
    sets <- split(seq_along(id),profile_keys(model$x,rep(0,length(id))))
    for (rows in sets) {
        i <- rows[which.max(lo[rows])]
        j <- rows[which.min(hi[rows])]
        if (lo[i]>hi[j]) return(unique(id[c(i,j)]))
    }
    unique(id)
}

cluster_design <- function(model, id) {
    x <- model$x
    decomp <- qr(x * sqrt(model_frequency(model)))
    q <- qr.Q(decomp)
    labs <- split(seq_along(id), factor(id, levels=unique(id)))
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- numeric(length(id))
    candidates <- scale_deletion_candidates(model,id,offset)
    # A full-rank set of finite rows pins all locations. Only deleting a
    # cluster in this certificate can open an improving one-sided direction.
    finite <- which(model$y[, "status"] %in% c(1L,3L))
    inspect <- unique(id)
    if (length(finite) >= ncol(x)) {
        basis <- qr(t(x[finite,,drop=FALSE]))
        if (basis$rank == ncol(x))
            inspect <- unique(id[finite[basis$pivot[seq_len(ncol(x))]]])
    }
    parts <- lapply(labs, function(rows) {
        # The rows of one cluster often span only a few directions of the design,
        # always so when the model has a level for that cluster. The singular
        # value decomposition needs no rank: r'r is the cluster's share of the
        # design and its largest singular value the largest share of a direction.
        within <- svd(q[rows,,drop=FALSE],nu=0L)
        r <- within$d * t(within$v)
        lost <- NULL
        # A contrast can be lost only if this cluster accounts for essentially
        # all leverage in at least one direction. Verify using the remaining rows.
        if (nrow(x)==length(rows)) {
            lost <- diag(ncol(x))
        } else if (within$d[1L] >= 1-1e-8) {
            rest <- svd(q[-rows,,drop=FALSE],nu=0L,nv=ncol(x))
            size <- c(rest$d,numeric(ncol(x)-length(rest$d)))
            gone <- size <= 1e-7*max(size)
            if (any(gone)) lost <- rest$v[,gone,drop=FALSE]
        }
        scale_check <- "ok"
        if (length(rows)==length(id)) {
            scale_check <- "boundary"
        } else if (id[rows[1L]] %in% candidates) {
            scale_check <- tryCatch({
                check_scale_boundary(x[-rows,,drop=FALSE],model$y[-rows,,drop=FALSE],
                                     offset[-rows],model$model[-rows,-1,drop=FALSE],model$dist,
                                     model_frequency(model)[-rows])
                "ok"
            },micsurv_scale_boundary=function(e) "boundary",
              micsurv_scale_unresolved=function(e) "unresolved")
        }
        boundary <- NULL
        if (length(rows) < length(id) && id[rows[1L]] %in% inspect)
            boundary <- tryCatch(check_location_boundary(x[-rows,,drop=FALSE],
                model$y[-rows,,drop=FALSE]), micsurv_location_unbounded=identity,
                micsurv_location_unresolved=identity)
        list(r=r,lost=lost,scale_check=scale_check,boundary=boundary)
    })
    list(r=qr.R(decomp),pivot=decomp$pivot, parts=parts, checked_location=TRUE)
}

contrast_support <- function(design, contrasts, needs_scale) {
    w <- forwardsolve(t(design$r), t(contrasts[,design$pivot,drop=FALSE]))
    magnitude <- sqrt(colSums(w^2))
    w <- sweep(w,2L,ifelse(magnitude>0,magnitude,1),"/")
    contributing <- essential <- integer(nrow(contrasts))
    max_share <- numeric(nrow(contrasts))
    unresolved <- rep(FALSE,nrow(contrasts))
    pivotal <- uncertain <- rep("", nrow(contrasts))
    for (lab in names(design$parts)) {
        part <- design$parts[[lab]]
        if (!is.null(part$boundary)) {
            for (i in which(magnitude > 0)) {
                state <- location_ratio_status(part$boundary,contrasts[i,])
                if (state=="unbounded_contrast")
                    pivotal[i] <- paste(c(pivotal[i][nzchar(pivotal[i])],lab),collapse=", ")
                if (state=="location_unresolved")
                    uncertain[i] <- paste(c(uncertain[i][nzchar(uncertain[i])],lab),collapse=", ")
            }
        }
        share <- colSums((part$r %*% w)^2)
        contributing <- contributing + (share > 1e-16)
        max_share <- pmax(max_share, share)
        needed <- needs_scale & identical(part$scale_check,"boundary")
        unresolved <- unresolved | (needs_scale & identical(part$scale_check,"unresolved"))
        if (!is.null(part$lost))
            needed <- needed | (colSums(crossprod(part$lost,w)^2) > 1e-16)
        essential <- essential + needed
    }
    # A pure scale target has no location contrast.
    contributing[magnitude==0] <- length(design$parts)
    max_share[magnitude==0] <- NA_real_
    list(contributing=contributing,essential=essential,max_share=pmin(max_share,1),unresolved=unresolved,
         pivotal=pivotal, uncertain=uncertain)
}

uncertainty_methods <- function(model, uncertainty) {
    choice <- match.arg(uncertainty,c("auto","cluster_bootstrap","cluster_sandwich","cluster_cr2","model","both"))
    clustered <- !is.null(model$bootstrap)
    if (choice=="auto") return(if (clustered) "cluster_bootstrap" else "model")
    if (!clustered && choice!="model") stop("Cluster uncertainty requires a bootstrap fit.",call.=FALSE)
    if (choice=="both") c("cluster_bootstrap","model") else choice
}

# The status records whether limits were computed. The note travels with
# those limits in tables and CSV exports, including successfully computed CIs.
ci_interpretation <- function(method, status, reason, n_contributing, group_counts=NULL) {
    if (method=="model")
        return(rep("Model-based CI assumes independent observations.", length(status)))
    bootstrap <- method=="cluster_bootstrap"
    sandwich <- method %in% c("cluster_sandwich","cluster_cr2")
    note <- rep(if (identical(method,"cluster_cr2"))
        "Bias-reduced sandwich with Satterthwaite degrees of freedom; coverage still depends on independent clusters."
    else "Coverage depends on independent cluster replication and balance.", length(status))
    few <- !is.na(n_contributing) & n_contributing <= 4L
    note[few] <- if (bootstrap)
        "With so few contributing clusters, percentile bootstrap coverage can be well below nominal."
    else if (identical(method,"cluster_cr2"))
        "With so few contributing clusters, the degrees of freedom fall well below G-1; read them beside the interval."
    else if (sandwich)
        "With so few contributing clusters, the sandwich standard error is downward biased even with the t(G-1) quantile."
    else "With so few contributing clusters, jackknife t coverage is uncertain."
    if (any(group_counts[c("reference","comparison")] <= 2L, na.rm=TRUE)) {
        note[] <- if (bootstrap)
            "One group has at most two clusters. Percentile bootstrap coverage can be well below nominal."
        else if (sandwich)
            "One group has at most two clusters. The sandwich meat then rests on at most two independent score sums."
        else "One group has at most two clusters. The jackknife CI requires an estimable contrast after every deletion."
    }
    missing <- !status %in% c("ok","partial_refits")
    if (any(missing)) note[missing] <- paste("No cluster CI.", reason[missing])
    note
}

# On the log scale each target is X*b + offset + z*scale + a*log(scale).
target_uncertainty <- function(model, x, offset, z, a, conf.level, method, model_method) {
    n <- nrow(x)
    point <- drop(x %*% stats::coef(model)) + offset + z*model$scale + a*log(model$scale)
    result <- data.frame(estimate=point,std.error=rep(NA_real_,n),low=rep(NA_real_,n),
                         high=rep(NA_real_,n),method=rep(model_method,n),
                         status=rep("ok",n),reason=rep("",n),n_clusters=rep(NA_integer_,n),
                         n_contributing=rep(NA_integer_,n),n_essential=rep(NA_integer_,n),
                         max_design_share=rep(NA_real_,n),
                         n_requested=rep(NA_integer_,n),n_successful=rep(NA_integer_,n),
                         degenerate_refits=rep(NA,n),failure_reasons=rep("",n),
                         stringsAsFactors=FALSE)
    result$pivotal_clusters <- rep("",n)
    result$df <- rep(NA_real_,n)
    result$df_working <- rep(NA_real_,n)
    result$conf.level <- rep(conf.level, n)
    result$ci_note <- ci_interpretation(method,result$status,result$reason,result$n_contributing)
    if (!n) return(result)
    if (method=="model") {
        gradient <- cbind(x,z*model$scale+a)
        variance <- rowSums((gradient %*% stats::vcov(model))*gradient)
        if (any(variance < 0)) stop("Invalid model covariance for uncertainty calculation.")
        result$std.error <- sqrt(variance)
        margin <- wald_critical(conf.level)*result$std.error
        result$low <- point-margin
        result$high <- point+margin
        if (isTRUE(model$bootstrap$n_clusters==1L)) result$n_clusters <- rep(1L,n)
        return(result)
    }

    boot <- model$bootstrap
    design <- boot$design
    if (!isTRUE(design$checked_location)) design <- cluster_design(model,boot$cluster_id)
    support <- contrast_support(design,x,z!=0 | a!=0)
    if (method %in% c("cluster_sandwich","cluster_cr2")) {
        # Same design diagnostics as the resampling methods: a target that one
        # cluster alone can move has no independent replication, whatever the
        # sandwich arithmetic returns.
        gradient <- cbind(x,z*model$scale+a)
        if (method=="cluster_cr2") {
            # The bias-reduced adjustment and its Satterthwaite degrees of
            # freedom are both contrast-specific, so each row gets its own.
            parts <- cr2_parts(model,boot$cluster_id)
            per_row <- lapply(seq_len(n),function(i) cr2_contrast(parts,gradient[i,]))
            variance <- vapply(per_row,function(z) z$variance,numeric(1))
            row_df <- vapply(per_row,function(z) z$df,numeric(1))
            result$df_working <- vapply(per_row,function(z) z$df_working,numeric(1))
            n_clusters <- parts$G
        } else {
            v <- cluster_sandwich_vcov(model,boot$cluster_id)
            variance <- rowSums((gradient %*% v)*gradient)
            row_df <- rep(as.numeric(attr(v,"df")),n)
            n_clusters <- attr(v,"n_clusters")
        }
        invalid <- !is.finite(variance) | variance < 0 | !is.finite(row_df) | row_df <= 0
        # Clusters with the same readings have no variation to measure: the limits would
        # equal the estimate. The bound is the one of the bootstrap and the jackknife.
        same <- is.finite(variance) & variance >= 0 &
            sqrt(pmax(0,variance)) <= sqrt(.Machine$double.eps)*pmax(1,abs(point))
        result$method <- method
        result$df <- ifelse(invalid,NA_real_,row_df)
        result$n_clusters <- n_clusters
        result$n_contributing <- support$contributing
        result$n_essential <- support$essential
        result$pivotal_clusters <- support$pivotal
        result$max_design_share <- support$max_share
        result$std.error <- ifelse(invalid,NA_real_,sqrt(pmax(0,variance)))
        critical <- vapply(seq_len(n),function(i) {
            if (invalid[i]) return(NA_real_)
            if (conf.level < sqrt(.Machine$double.eps)) conf.level/(2*stats::dt(0,row_df[i]))
            else stats::qt((1-conf.level)/2,row_df[i],lower.tail=FALSE)
        },numeric(1))
        for (i in seq_len(n)) {
            if (nzchar(support$pivotal[i])) {
                result$status[i] <- "cluster_dependent_location"
                result$reason[i] <- paste("Omitting any listed cluster leaves this target unbounded:", support$pivotal[i])
            } else if (nzchar(support$uncertain[i])) {
                result$status[i] <- "location_unresolved"
                result$reason[i] <- paste("Unresolved location after omission of:", support$uncertain[i])
            } else if (support$essential[i]>0L || support$contributing[i]<2L) {
                result$status[i] <- "unreplicated"
                result$reason[i] <- "Independent replication is missing for this target."
                # no interval is formed, so there are no degrees of freedom to report
                result$df[i] <- result$df_working[i] <- NA_real_
            } else if (same[i]) {
                result$status[i] <- "degenerate_draws"
                result$reason[i] <- "All clusters give effectively identical estimates."
                result$std.error[i] <- result$df[i] <- result$df_working[i] <- NA_real_
            } else if (invalid[i]) {
                result$status[i] <- "invalid_variance"
                result$reason[i] <- "The sandwich variance of this target is not positive and finite."
            } else {
                margin <- critical[i]*result$std.error[i]
                result$low[i] <- point[i]-margin
                result$high[i] <- point[i]+margin
            }
        }
        result$ci_note <- ci_interpretation(method,result$status,result$reason,result$n_contributing)
        return(result)
    }
    result$method <- "cluster_bootstrap"
    result$n_clusters <- boot$n_clusters
    result$n_contributing <- support$contributing
    result$n_essential <- support$essential
    result$pivotal_clusters <- support$pivotal
    result$max_design_share <- support$max_share
    result$n_requested <- boot$requested
    result$n_successful <- boot$successful
    counts <- table(boot$failures$reason)
    if (length(counts))
        result$failure_reasons <- paste(names(counts),as.integer(counts),sep=" x ",collapse="; ")
    draws <- boot$draws[stats::complete.cases(boot$draws),,drop=FALSE]
    logscale <- draws[,ncol(draws)]
    beta <- draws[,seq_len(ncol(x)),drop=FALSE]
    for (i in seq_len(n)) {
        v <- drop(beta %*% x[i,]) + z[i]*exp(logscale) + a[i]*logscale
        # A fixed offset does not contribute to resampling variation.
        if (length(v)>=2L) {
            result$degenerate_refits[i] <- diff(range(v)) <=
                sqrt(.Machine$double.eps)*max(1,max(abs(v)))
        }
        if (nzchar(support$pivotal[i])) {
            result$status[i] <- "cluster_dependent_location"
            result$reason[i] <- paste("Omitting any listed cluster leaves this target unbounded:", support$pivotal[i])
        } else if (nzchar(support$uncertain[i])) {
            result$status[i] <- "location_unresolved"
            result$reason[i] <- paste("Unresolved location after omission of:", support$uncertain[i])
        } else if (support$essential[i]>0L || support$contributing[i]<2L) {
            result$status[i] <- "unreplicated"
            result$reason[i] <- "Independent replication is missing for this target."
        } else if (support$unresolved[i]) {
            result$status[i] <- "scale_unresolved"
            result$reason[i] <- "Scale replication is numerically unresolved after deleting a cluster."
        } else if (nrow(draws)<2L) {
            result$status[i] <- "too_few_refits"
            result$reason[i] <- if (boot$requested==0L) "No cluster refits requested (n_boot = 0)." else
                "Fewer than two successful cluster refits."
        } else {
            if (result$degenerate_refits[i]) {
                result$status[i] <- "degenerate_draws"
                result$reason[i] <- "Successful refits give effectively identical estimates."
            } else {
                limits <- bootstrap_limits(v,conf.level)+offset[i]
                result$low[i] <- limits[1L]
                result$high[i] <- limits[2L]
                result$std.error[i] <- stats::sd(v)
                if (boot$successful<boot$requested) {
                    result$status[i] <- "partial_refits"
                    result$reason[i] <- "Percentiles use successful cluster refits only."
                }
            }
        }
    }
    result$ci_note <- ci_interpretation(method,result$status,result$reason,result$n_contributing)
    result
}
