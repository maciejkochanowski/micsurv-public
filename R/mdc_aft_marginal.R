# Model-based marginal quantiles of exactly the same arm-specific, fixed
# weighted design as MDC. Do not average conditional quantiles or predict
# counterfactual outcomes at unsupported covariate profiles.
mdc_aft_mixture <- function(beta,scale,X,offset,w,probs,dist,gradient=TRUE) {
    eta <- drop(X%*%beta)+offset
    if (any(!is.finite(eta)) || !is.finite(scale) || scale<=0)
        stop("Invalid AFT mixture parameters.")
    w <- w/sum(w)
    cdf <- function(z) switch(dist,lognormal=stats::pnorm(z),
        loglogistic=stats::plogis(z),weibull=-expm1(-exp(z)))
    logpdf <- function(z) switch(dist,lognormal=stats::dnorm(z,log=TRUE),
        loglogistic=stats::dlogis(z,log=TRUE),weibull=z-exp(z))
    roots <- numeric(length(probs))
    grad <- matrix(NA_real_,length(probs),ncol(X)+1L)
    for (i in seq_along(probs)) {
        p <- probs[i]
        q <- eta+scale*mic_error_quantile(p,dist)
        if (any(!is.finite(q))) stop("AFT mixture quantile is nonfinite.")
        pad <- max(1e-10,1e-12*max(abs(q)))
        f <- function(t) sum(w*cdf((t-eta)/scale))-p
        if (diff(range(q))==0) root <- q[1L] else
            root <- stats::uniroot(f,c(min(q)-pad,max(q)+pad),tol=1e-10)$root
        roots[i] <- root
        if (gradient) {
            z <- (root-eta)/scale
            ld <- log(w)+logpdf(z)
            ld[is.nan(ld)] <- -Inf
            if (!is.finite(max(ld))) stop("AFT mixture gradient is unresolved.")
            v <- exp(ld-max(ld))
            v <- v/sum(v)
            use <- v>0
            grad[i,] <- c(drop(crossprod(v,X)),scale*sum(v[use]*z[use]))
        }
    }
    list(value=roots,gradient=grad)
}

mdc_aft_target <- function(par,design,w,g,probs,dist,gradient=TRUE) {
    p <- ncol(design$x)
    a <- lapply(1:2,function(j) {
        i <- g==j
        mdc_aft_mixture(par[seq_len(p)],exp(par[p+1L]),design$x[i,,drop=FALSE],
            design$offset[i],w[i],probs,dist,gradient)
    })
    list(value=c(a[[1L]]$value,a[[2L]]$value,a[[2L]]$value-a[[1L]]$value),
         gradient=rbind(a[[1L]]$gradient,a[[2L]]$gradient,
                        a[[2L]]$gradient-a[[1L]]$gradient))
}

mdc_aft_jackknife <- function(model,ids) {
    levels <- unique(ids)
    X <- model$x
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- numeric(nrow(X))
    predictors <- model$model[-1L]
    w <- model_frequency(model)
    if (length(levels)<3L) stop("At least three independent clusters are needed for a marginal jackknife.")
    t(vapply(levels,function(id) {
        i <- ids!=id
        if (!any(i) || qr(X[i,,drop=FALSE])$rank<ncol(X))
            stop("A cluster deletion loses an AFT design direction.")
        d <- data.frame(shift=offset[i])
        d$design <- X[i,,drop=FALSE]
        d$outcome <- model$y[i,,drop=FALSE]
        fit <- fit_aft_engine(outcome~design-1+offset(shift),d,model$dist,
                             stats::na.fail,predictors[i,,drop=FALSE],w[i])
        c(unname(stats::coef(fit)),log(fit$scale))
    },numeric(ncol(X)+1L)))
}

mdc_aft_marginal <- function(report,data,distribution,dist,conf.level) {
    model <- report$comparison$models[[dist]]
    if (is.null(model)) stop("Primary AFT fit unavailable.")
    if (!setequal(report$analysis_rows,data$.mic_row))
        stop("AFT and MDC analysis rows differ; marginal model comparison not produced.")
    design <- prediction_design(model,data)
    w <- distribution$row_weights
    g <- distribution$group_index
    probs <- unique(distribution$quantiles$prob)
    k <- length(probs)
    par <- c(unname(stats::coef(model)),log(model$scale))
    f <- function(par,gradient=FALSE) mdc_aft_target(par,design,w,g,probs,dist,gradient)
    main <- f(par,TRUE)
    point <- main$value
    if (any(!is.finite(exp(point)) | exp(point)<=0))
        stop("AFT marginal quantile or ratio is outside representable positive MIC values.")
    model_ci <- function() {
        V <- stats::vcov(model)
        v <- rowSums((main$gradient%*%V)*main$gradient)
        if (any(!is.finite(v) | v< -1e-10)) stop("Invalid AFT marginal covariance.")
        margin <- wald_critical(conf.level)*sqrt(pmax(0,v))
        cbind(point-margin,point+margin)
    }
    resample_ci <- function(method) {
        ids <- model$bootstrap$cluster_id
        if (is.null(ids) || length(unique(ids))<3L ||
            min(distribution$n_reference_clusters,distribution$n_comparison_clusters)<2L)
            stop("Insufficient independent replication for a marginal AFT interval.")
        if (method=="cluster_jackknife_t") {
            pars <- mdc_aft_jackknife(model,ids)
        } else {
            pars <- model$bootstrap$draws
            if (is.null(pars) || nrow(pars)<100L || any(!is.finite(pars)))
                stop("Require at least 100 successful, complete whole-cluster bootstrap refits.")
        }
        vals <- t(vapply(seq_len(nrow(pars)),function(i) f(pars[i,])$value,numeric(3*k)))
        if (any(!is.finite(vals))) stop("A marginal AFT refit is nonfinite.")
        if (method=="cluster_jackknife_t") {
            G <- nrow(vals)
            se <- sqrt((G-1)/G*colSums(sweep(vals,2L,colMeans(vals),"-")^2))
            margin <- stats::qt((1+conf.level)/2,G-1)*se
            out <- cbind(point-margin,point+margin)
        } else out <- t(apply(vals,2L,bootstrap_limits,conf.level=conf.level))
        # A degenerate refit distribution supplies no reliable uncertainty.
        # A ratio exactly invariant to the design can still be shown as point
        # estimate, but not with a spuriously exact cluster interval.
        bad <- apply(vals,2L,function(v) diff(range(v))<=1e-10*max(1,max(abs(v))))
        out[bad,] <- NA_real_
        out
    }
    methods <- unique(as.character(report$table$method))
    result <- lapply(methods,function(method) {
        limits <- tryCatch(if(method=="model") model_ci() else resample_ci(method),error=identity)
        failed <- inherits(limits,"error")
        reason <- if(failed) conditionMessage(limits) else ""
        if (failed) limits <- matrix(NA_real_,3*k,2L)
        lo <- exp(limits[,1L]);hi <- exp(limits[,2L]);est <- exp(point)
        a <- seq_len(k);b <- k+a;r <- 2*k+a
        status <- ifelse(is.na(lo[a]) | is.na(hi[a]) | is.na(lo[b]) | is.na(hi[b]) |
                         is.na(lo[r]) | is.na(hi[r]),"uncertainty_unavailable","ok")
        data.frame(prob=probs,reference_estimate=est[a],reference_ci_lower=lo[a],reference_ci_upper=hi[a],
            comparison_estimate=est[b],comparison_ci_lower=lo[b],comparison_ci_upper=hi[b],
            ratio=est[r],ratio_ci_lower=lo[r],ratio_ci_upper=hi[r],method=method,
            conf.level=conf.level,status=status,
            reason=ifelse(status=="ok","",if(nzchar(reason)) reason else "Degenerate or unavailable refit interval."))
    })
    out <- do.call(rbind,result)
    out$reference_panel_mass <- mdc_panel_span(out$reference_estimate,data$bounds,w*(g==1L))
    out$comparison_panel_mass <- mdc_panel_span(out$comparison_estimate,data$bounds,w*(g==2L))
    out$extrapolated <- out$reference_panel_mass<1-1e-12 | out$comparison_panel_mass<1-1e-12
    out
}

mdc_panel_span <- function(est,b,w) {
    i <- which(w>0)
    if (!length(i) || !all(c("panel_min","panel_max") %in% names(b)) ||
        any(!is.finite(c(b$panel_min[i],b$panel_max[i])))) return(rep(NA_real_,length(est)))
    vapply(est,function(t) sum(w[i]*(b$panel_min[i]<=t & t<=b$panel_max[i]))/sum(w[i]),numeric(1))
}
