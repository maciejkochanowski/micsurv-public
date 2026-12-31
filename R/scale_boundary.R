# If X*b lies in the closure of every offset-adjusted log interval, shrinking
# scale towards zero about that location expands every standardized interval.
# Thus no finite positive scale is uniquely optimal. An interior witness gives
# a strict improvement; touching intervals can instead give a flat likelihood.
check_scale_boundary <- function(x, y, offset, predictors, dist, frequency=rep(1,nrow(x))) {
    bounds <- mic_intervals(y)
    if (is.null(offset)) offset <- 0
    lower <- log(bounds$left) - offset
    upper <- log(bounds$right) - offset
    keys <- profile_keys(x, rep(0, nrow(x)))
    group <- match(keys, unique(keys))
    lo <- as.numeric(tapply(lower, factor(group,levels=seq_len(max(group))), max))
    hi <- as.numeric(tapply(upper, factor(group,levels=seq_len(max(group))), min))
    if (any(lo > hi)) return(invisible(NULL))

    design <- x[!duplicated(group), , drop=FALSE]
    # Scale columns and express unrestricted coefficients as b+ minus b-.
    size <- apply(abs(design), 2L, max)
    a <- sweep(design[,size > 0,drop=FALSE], 2L, size[size > 0], "/")
    mat <- rbind(a[is.finite(hi),,drop=FALSE], -a[is.finite(lo),,drop=FALSE])
    rhs <- c(hi[is.finite(hi)], -lo[is.finite(lo)])
    k <- ncol(a)
    constraints <- rbind(cbind(mat, -mat, 1), c(rep(0,2*k),1))
    # Bound only the common interior margin; this also handles one-sided data.
    solution <- lpSolve::lp("max", c(rep(0,2*k),1), constraints, rep("<=",nrow(constraints)),
                            c(rhs,1))
    if (solution$status == 2L) return(invisible(NULL)) # certified infeasibility
    if (solution$status != 0L)
        stop(errorCondition(paste0("Could not verify AFT scale identifiability (linear solver status ",
                                  solution$status, ")."),class="micsurv_scale_unresolved"))
    b <- solution$solution[seq_len(k)] - solution$solution[k+seq_len(k)]
    eta <- drop(a %*% b)
    # Verify the witness in original response units, independently of LP tolerances.
    tol <- 64*.Machine$double.eps * (1 + drop(abs(a) %*% abs(b)) +
               pmax(ifelse(is.finite(lo),abs(lo),0), ifelse(is.finite(hi),abs(hi),0)))
    touching <- any(eta-lo <= tol | hi-eta <= tol)
    if (touching) {
        # Track the likelihood along the contraction ray. Stop short of making
        # a boundary diagnosis when a numerical LP solution violates the data.
        widths <- upper-lower
        scale0 <- if (any(is.finite(widths))) stats::median(unique(widths[is.finite(widths)])) else 1
        deviations <- cbind(lower-eta[group], upper-eta[group])
        loglik <- vapply(scale0 * 2^c(0,-2,-4,-8), function(s) {
            z <- deviations/s
            cdf <- switch(dist, lognormal=stats::pnorm, loglogistic=stats::plogis,
                          weibull=function(x) -expm1(-exp(x)))
            sum(frequency*log(cdf(z[,2])-cdf(z[,1])))
        }, numeric(1L))
        if (any(eta < lo-tol | eta > hi+tol) || any(!is.finite(loglik)) ||
            any(diff(loglik) < -1e-8 * (1+abs(utils::head(loglik,-1L)))))
            stop(errorCondition(paste("Numerically unresolved AFT scale near touching interval boundaries;",
                                      "check MIC precision and the model design."),class="micsurv_scale_unresolved"))
    }
    details <- vapply(names(predictors),function(name) {
        v <- predictors[[name]]
        if (is.matrix(v) || length(unique(v)) > 8L) return("")
        paste0(name,"={",paste(unique(v),collapse=", "),"}")
    },character(1))
    labels <- paste(details[nzchar(details)],collapse="; ")
    message <- paste0("The MICs do not show how much they vary within a group: the model fits every MIC without any spread, ",
         "so they do not identify a finite AFT scale",
         if (touching) " (touching bounds)", ". ",
         if (nzchar(labels)) paste0("Design: ",labels,". ") else "",
         "Check the MICs of each group and those recorded as limits (<= or >). ",
         "mic_cutoff_scan() and mic_quantile_bounds() still compare the groups.")
    stop(errorCondition(message,class="micsurv_scale_boundary"))
}
