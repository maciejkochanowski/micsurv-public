# The model matrix, intervals, offsets and cell counts stay fixed. Only the
# number of error scales changes. In particular, never infer formula terms
# from the column names of the fitted matrix.
scale_problem <- function(model, arm) {
    b <- mic_intervals(model$y)
    d <- prediction_design(model, NULL)
    list(x=d$x, offset=d$offset, arm=arm, frequency=model_frequency(model),
         lower=log(b$left), upper=log(b$right), dist=model$dist)
}

scale_fit_separate <- function(model, d) {
    if (qr(d$x)$rank < ncol(d$x)) stop("Rank-deficient location design.")
    # An arm that can collapse to zero spread in isolation cannot support
    # a free scale without relying on restrictions imposed by the other arm.
    # This is a conservative screen when nuisance slopes are shared.
    for (j in 1:2) {
        i <- d$arm == j
        tryCatch(check_scale_boundary(d$x[i,,drop=FALSE], model$y[i,,drop=FALSE],
            d$offset[i], model$model[i,-1L,drop=FALSE], model$dist, d$frequency[i]),
            micsurv_scale_boundary=function(e)
                stop(errorCondition(paste(if (j==1) "Reference:" else "Comparison:",
                    "insufficient within-group information.", conditionMessage(e)),
                    class="micsurv_scale_boundary")))
    }
    # Name strata in the formula exactly as survreg expects. Supply a
    # matrix term to preserve any original interactions and factor contrasts.
    frame <- data.frame(shift=d$offset, arm=factor(d$arm,levels=1:2))
    frame$design <- d$x
    frame$outcome <- model$y
    f <- stats::as.formula("outcome ~ design - 1 + offset(shift) + strata(arm)",
                           env=asNamespace("survival"))
    a <- list(formula=f, data=frame, weights=d$frequency, dist=d$dist,
              control=survival::survreg.control(maxiter=70, rel.tolerance=1e-11))
    fit <- withCallingHandlers(do.call("survreg", a, envir=asNamespace("survival")),
        warning=function(w) stop(conditionMessage(w),call.=FALSE))
    if (!is.null(fit$fail) || length(fit$scale)!=2L ||
        !identical(unname(names(fit$scale)),c("1","2")) ||
        length(stats::coef(fit))!=ncol(d$x) ||
        length(fit$linear.predictors)!=nrow(d$x) ||
        any(!is.finite(fit$linear.predictors)) ||
        max(abs(fit$linear.predictors - drop(d$x %*% stats::coef(fit)) - d$offset)) > 1e-7)
        stop("The separate-scale fit did not preserve the design.")
    if (as.numeric(stats::logLik(fit)) < as.numeric(stats::logLik(model))-1e-6)
        stop("The nested fit failed to recover the common-scale likelihood.")
    fit
}

# Log lower and upper tails and log density on the survreg error scale.
# Compute each bin on the smaller tail to avoid subtraction near one.
scale_tails <- function(z, dist) {
    switch(dist,
        loglogistic=list(F=stats::plogis(z,log.p=TRUE),
            S=stats::plogis(-z,log.p=TRUE), f=stats::dlogis(z,log=TRUE)),
        lognormal=list(F=stats::pnorm(z,log.p=TRUE),
            S=stats::pnorm(-z,log.p=TRUE), f=stats::dnorm(z,log=TRUE)),
        weibull={
            h <- exp(z)
            list(F=ifelse(z < -35, z, log(-expm1(-h))), S=-h,
                 f=ifelse(is.finite(h), z-h, -Inf))
        })
}

# Negative interval log likelihood and score in (beta, log sigma).
scale_objective <- function(d, theta) {
    k <- ncol(d$x)
    s <- exp(theta[-seq_len(k)])
    id <- if (length(s)==1L) rep(1L,nrow(d$x)) else d$arm
    eta <- drop(d$x %*% theta[seq_len(k)]) + d$offset
    invalid <- list(value=Inf, gradient=rep(NA_real_, length(theta)))
    if (any(!is.finite(eta)) || any(!is.finite(s) | s<=0)) return(invalid)
    l <- (d$lower - eta)/s[id]
    u <- (d$upper - eta)/s[id]
    a <- scale_tails(l,d$dist)
    b <- scale_tails(u,d$dist)
    left <- b$F <= a$S
    logdiff <- function(x,y) x + log(-expm1(y-x))
    lp <- logdiff(ifelse(left,b$F,a$S), ifelse(left,a$F,b$S))
    if (any(!is.finite(lp))) return(invalid)
    dl <- exp(a$f-lp)
    du <- exp(b$f-lp)
    l[!is.finite(l)] <- u[!is.finite(u)] <- 0
    score <- c(crossprod(d$x, d$frequency*(dl-du)/s[id]),
               vapply(seq_along(s),function(j) sum((d$frequency*(l*dl-u*du))[id==j]),numeric(1)))
    list(value=-sum(d$frequency*lp), gradient=-score)
}

scale_fit_info <- function(m, d) {
    V <- stats::vcov(m)
    theta <- unname(c(stats::coef(m), log(m$scale)))
    if (any(!is.finite(theta)) || any(!is.finite(V)) || any(diag(V)<=0) ||
        nrow(V)!=length(theta) || any(m$scale<=0))
        stop("Non-positive scale or singular location-scale information.")
    # Check relative curvature in dimensionless coordinates. The score
    # diagnostic is a Newton decrement, independent of predictor units.
    curvature <- min(eigen(stats::cov2cor(V),symmetric=TRUE,only.values=TRUE)$values)
    if (curvature <= 1e-10 || any(diag(V)[ncol(d$x)+seq_along(m$scale)] > 1e8))
        stop("Flat maximum or ill-conditioned location-scale information.")
    objective <- scale_objective(d, theta)
    ll <- as.numeric(stats::logLik(m))
    if (!is.finite(objective$value) || abs(objective$value+ll)>1e-7*(1+abs(ll)))
        stop("Interval likelihood differs from the engine likelihood.")
    g <- objective$gradient
    decrement <- sqrt(drop(crossprod(g,V%*%g)))
    if (!is.finite(decrement) || decrement > 1e-3)
        stop("The location-scale score did not converge.")
    list(theta=theta, V=V, loglik=ll, min_correlation_eigenvalue=curvature,
         score_norm=decrement)
}

# Constrain one location coefficient to the desired log quantile ratio.
# Other coefficients and all log scales remain nuisance parameters. Whitening
# by the conditional covariance keeps different predictor units comparable.
scale_profile <- function(d, info, dx, shift, z, conf.level) {
    # Orthogonalize the location coordinates before the constrained
    # search. Equivalent origins (calendar year or years since baseline)
    # otherwise induce cancellation in the covariance and the score.
    decomposition <- qr(d$x)
    R <- qr.R(decomposition)[,order(decomposition$pivot),drop=FALSE]
    d$x <- qr.Q(decomposition)
    k <- seq_len(ncol(d$x))
    A <- diag(length(info$theta))
    A[k,k] <- R
    dx <- drop(solve(t(R),dx))
    info$theta <- drop(A%*%info$theta)
    info$V <- A%*%info$V%*%t(A)
    theta <- info$theta
    pivot <- which.max(abs(dx))
    if (!length(pivot) || dx[pivot]==0) stop("No free location contrast to profile.")
    idx <- seq_along(dx)
    slope <- function(x) if (length(x)==length(idx)+1L) 0 else
        z*c(-1,1)*exp(x[-idx])
    target <- function(x) sum(dx*x[idx])+shift+sum(slope(x))
    estimate <- target(theta)
    g <- c(dx,slope(theta))
    v <- drop(info$V%*%g)
    var <- sum(v*g)
    if (!is.finite(var) || var<=0) stop("Unresolved profile curvature.")
    B <- t(chol((info$V-tcrossprod(v)/var)[-pivot,-pivot,drop=FALSE]))
    cutoff <- stats::qchisq(conf.level,1)
    lr <- function(fixed) {
        if (fixed==estimate) return(-cutoff)
        initial <- theta + (fixed-estimate)*v/var
        evaluate <- function(a) {
            x <- initial
            x[-pivot] <- x[-pivot]+drop(B%*%a)
            x[pivot] <- x[pivot]+(fixed-target(x))/dx[pivot]
            result <- scale_objective(d,x)
            grad <- result$gradient
            if (is.finite(result$value))
                grad <- grad - grad[pivot]*c(dx,slope(x))/dx[pivot]
            list(value=result$value+info$loglik,
                 gradient=drop(crossprod(B,grad[-pivot])))
        }
        fit <- stats::optim(numeric(ncol(B)),function(a) evaluate(a)$value,
            function(a) evaluate(a)$gradient,method="BFGS",
            control=list(maxit=200L,reltol=1e-11))
        check <- evaluate(fit$par)
        if (fit$convergence!=0L || check$value < -1e-6 ||
            any(!is.finite(check$gradient)) || max(abs(check$gradient))>1e-4)
            stop("The nuisance fit did not converge on the likelihood profile.")
        2*check$value-cutoff
    }
    endpoint <- function(side) {
        step <- min(32,sqrt(var*cutoff))
        repeat {
            tip <- estimate+side*step
            if (lr(tip)>=0) break
            if (step>=32) return(side*Inf)
            step <- min(32,step*2)
        }
        stats::uniroot(lr,sort(c(estimate,tip)),tol=1e-8,check.conv=TRUE)$root
    }
    exp(vapply(c(-1,1),endpoint,numeric(1)))
}
