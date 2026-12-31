# Grouped log-logistic model. Rows are studies. At each cut x, logit F =
# a[g] + s*x. Interior cell probability factors into F(right)*(1-F(left))
# times (1-exp(-s*width)). This gives a three-parameter concave objective
# and an arrowhead information matrix, even on nonidentical grids.
grouped_logistic <- function(counts, grid, compare=FALSE) {
    m <- nrow(counts[[1L]])
    x <- lapply(grid,log2)
    if (any(vapply(x,function(t) any(diff(t)<=0),logical(1))))
        stop("Panel concentrations are indistinguishable on the log scale.")
    centre <- vapply(x,mean,numeric(1))
    radius <- max(abs(unlist(Map("-",x,centre))))
    if (radius==0) stop("At least two concentrations are needed in one group.")
    x <- lapply(Map("-",x,centre),"/",radius)
    prep <- lapply(1:2,function(g) {
        t <- x[[g]]
        z <- counts[[g]] + .01
        j <- seq_along(t)
        list(left=z[,j,drop=FALSE], both=z[,j,drop=FALSE]+z[,j+1L,drop=FALSE],
            mid=z[,-c(1L,ncol(z)),drop=FALSE], t=t, dx=diff(t))
    })
    s <- rep(1,m)
    a <- list(numeric(m),numeric(m))
    for (iter in seq_len(100L)) {
        us <- iss <- numeric(m)
        u <- h <- cross <- vector("list",2L)
        for (g in 1:2) {
            b <- prep[[g]]
            p <- stats::plogis(tcrossprod(s,b$t)+a[[g]])
            score <- b$left-b$both*p
            info <- b$both*p*(1-p)
            u[[g]] <- rowSums(score)
            h[[g]] <- rowSums(info)
            cross[[g]] <- drop(info %*% b$t)
            us <- us + drop(score %*% b$t)
            iss <- iss + drop(info %*% (b$t^2))
            if (length(b$dx)) {
                w <- 1/expm1(tcrossprod(s,b$dx))
                us <- us + drop((b$mid*w) %*% b$dx)
                iss <- iss + drop((b$mid*w*(1+w)) %*% (b$dx^2))
            }
            if (g==1L) {
                u1 <- us
                i1 <- iss
            }
        }
        for (g in 1:2) {
            us <- us-cross[[g]]*u[[g]]/h[[g]]
            iss <- iss-cross[[g]]^2/h[[g]]
        }
        if (any(!is.finite(iss) | iss<=0))
            stop("Unresolved grouped information matrix. No bootstrap p-value.")
        ds <- us/iss
        da <- (u[[1L]]-cross[[1L]]*ds)/h[[1L]]
        db <- (u[[2L]]-cross[[2L]]*ds)/h[[2L]]
        size <- pmax(abs(ds),abs(da),abs(db))
        if (max(size)<1e-8) break
        if (iter==100L) stop("Grouped fit did not converge. No bootstrap p-value.")
        step <- pmin(1,2/size,ifelse(ds<0,-.8*s/ds,1))
        s <- s+step*ds
        a[[1L]] <- a[[1L]]+step*da
        a[[2L]] <- a[[2L]]+step*db
    }
    # The nuisance intercepts and the common slope have been fitted.
    # Remove intercept information in each arm. The two efficient scores
    # are opposite at the optimum. Their common-scale contrast has one df.
    spread <- rep(NA_real_,m)
    if (all(lengths(grid)>=2L)) {
        j1 <- i1 - cross[[1L]]^2/h[[1L]]
        j2 <- iss - j1
        if (any(j1<=0 | j2<=0))
            stop("Unresolved dispersion information. No bootstrap p-value.")
        u1 <- u1 - cross[[1L]]*u[[1L]]/h[[1L]]
        spread <- (u1 - j1*us/iss)^2 * iss/(j1*j2)
    }
    prob <- vector("list",2L)
    dev <- numeric(m)
    for (g in 1:2) {
        z <- counts[[g]]
        eta <- tcrossprod(s,x[[g]])+a[[g]]
        lp <- cbind(stats::plogis(eta,log.p=TRUE),0) +
              cbind(0,stats::plogis(-eta,log.p=TRUE))
        if (ncol(z)>2L)
            lp <- lp+cbind(0,log(-expm1(-tcrossprod(s,diff(x[[g]])))),0)
        prob[[g]] <- exp(lp)
        dev <- dev+2*rowSums(z*(log(pmax(z,1)/rowSums(z))-lp))
    }
    ans <- list(deviance=dev,prob=prob,spread=spread)
    if (compare && all(lengths(grid)>=2L))
        ans$likelihood <- panel_slope_gain(prep[[1L]],counts[[1L]],a[[1L]],s) +
                          panel_slope_gain(prep[[2L]],counts[[2L]],a[[2L]],s)
    ans
}

# Rank the observed and resampled statistics together. Keep the paired
# dependence. Smaller weighted ranks give stronger evidence. Using an
# integer key avoids a floating-point tie between twice D and T ranks.
panel_joint_rank <- function(deviance,spread,weight=2) {
    if (all(is.na(spread))) return(NA_real_)
    if (length(deviance)!=length(spread) || any(!is.finite(c(deviance,spread))))
        stop("The paired bootstrap statistics are incomplete.")
    extreme <- function(z)
        length(z)-findInterval(z-1e-9,sort(z,method="radix"),left.open=TRUE)
    key <- pmin(weight*extreme(deviance),extreme(spread))
    mean(key<=key[1L])
}

panel_resample <- function(counts,grid,B,compare=FALSE) {
    fit <- grouped_logistic(lapply(counts,matrix,nrow=1L),grid,compare)
    draws <- lapply(1:2,function(g)
        t(stats::rmultinom(B,sum(counts[[g]]),fit$prob[[g]][1L,])))
    refit <- tryCatch(grouped_logistic(draws,grid,compare),error=function(e) {
        # Identify failures on these very same draws. Never discard or
        # replace a failed draw to obtain a more favourable comparison.
        bad <- vapply(seq_len(B),function(i) tryCatch({
            grouped_logistic(lapply(draws,function(z) z[i,,drop=FALSE]),grid,compare)
            FALSE
        },error=function(e) TRUE),logical(1))
        msg <- paste0(conditionMessage(e)," Failed individual refits: ",sum(bad),
                      " of ",B,". The entire series is unavailable.")
        stop(structure(list(message=msg,call=NULL,failed_refits=sum(bad),
            failed_indices=which(bad),B=B),class=c("panel_refit_error","error","condition")))
    })
    d <- refit$deviance
    ge <- sum(d>=fit$deviance-1e-9)
    ge_spread <- sum(refit$spread>=fit$spread-1e-9)
    p <- (1+ge)/(B+1)
    p_spread <- (1+ge_spread)/(B+1)
    ans <- list(deviance=fit$deviance,exceedances=ge,B=B,p.value=p,
         fitted=fit$prob,simulated=d,spread=fit$spread,
         simulated.spread=refit$spread,p.spread=p_spread,
         p.combined=min(1,2*min(p,p_spread)),
         p.joint=panel_joint_rank(c(fit$deviance,d),c(fit$spread,refit$spread)))
    if (compare && !is.null(fit$likelihood)) {
        ans$likelihood <- fit$likelihood
        ans$simulated.likelihood <- refit$likelihood
        ans$p.candidate <- panel_joint_rank(c(fit$deviance,d),
            c(fit$likelihood,refit$likelihood),weight=3)
    }
    ans
}

# Release decision is fixed by the independent paired evaluation. Never
# choose a statistic using the two probabilities on an individual report.
panel_recommendation <- function() "score"

# Shared by review, bootstrap and planning. B=0 means deliberately disabled.
panel_budget <- function(B,alpha) {
    if (!is_count(B) || (B!=0 && B<99L)) stop("Choose zero or at least 99 bootstrap draws.")
    if (!is_numeric_vector(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
        alpha<=0 || alpha>=1) stop("Choose alpha strictly between zero and one.")
    resolution <- if (B>0) 1/(B+1) else NA_real_
    list(resolution=resolution,reachable=resolution<=alpha)
}

panel_alarm_eligible <- function(report) {
    arms <- tryCatch(two_panel_counts(report),error=function(e) NULL)
    !is.null(arms) && all(vapply(arms,function(arm) length(arm$grid)>=2L,logical(1)))
}

panel_warning_p <- function(fit,candidate) {
    if (candidate && !is.null(fit$p.candidate)) fit$p.candidate else fit$p.joint
}

# These are independent full series conditional on the observed table.
# No binomial interval is formed from dependent ranks within one series.
panel_stability <- function(counts,grid,B,alpha,seed,series,candidate) {
    seeds <- if (is.null(seed)) sample.int(.Machine$integer.max,series) else
        (as.double(seed)+seq_len(series))%%(.Machine$integer.max+1)
    failure <- character(series)
    values <- vapply(seq_len(series),function(i) {
        set.seed(seeds[i])
        b <- tryCatch(panel_resample(counts,grid,B,compare=candidate),error=identity)
        if (inherits(b,"error")) {
            failure[i] <<- conditionMessage(b)
            return(NA_real_)
        }
        panel_warning_p(b,candidate)
    },numeric(1))
    failed <- sum(!is.finite(values))
    alarms <- sum(values<=alpha,na.rm=TRUE)
    # Envelope the exact intervals over all assignments of failed series.
    lo <- stats::binom.test(alarms,series)$conf.int[1L]
    hi <- stats::binom.test(alarms+failed,series)$conf.int[2L]
    list(series=series,alarms=alarms,failed=failed,
         rate=if (failed) NA_real_ else alarms/series,low=lo,high=hi,
         p.values=values,seeds=seeds,errors=failure)
}

mic_panel_bootstrap <- function(report, B=999L, seed=NULL, rule=c("joint","recommended"),
                                alpha=.05,mc_series=0L) {
    rule <- match.arg(rule)
    candidate <- rule=="recommended" && panel_recommendation()=="likelihood"
    if (!is_count(B) || B<99L) stop("B must be an integer of at least 99.")
    budget <- panel_budget(B,alpha)
    if (!is_count(mc_series)) stop("mc_series must be a nonnegative integer.")
    arms <- two_panel_counts(report)
    grid <- lapply(arms,"[[","grid")
    counts <- lapply(arms,"[[","counts")
    if (sum(lengths(grid))<=3L)
        stop("Need more than three group-specific concentrations to check fit.")
    if (!is.null(seed)) {
        if (!is_count(seed)) stop("seed must be a nonnegative integer.")
        had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
        if (had) previous <- get(".Random.seed",envir=.GlobalEnv)
        on.exit(if (had) assign(".Random.seed",previous,envir=.GlobalEnv)
                else rm(".Random.seed",envir=.GlobalEnv))
        set.seed(seed)
    }
    ans <- panel_resample(counts,grid,B,compare=candidate)
    ans$rule <- if(candidate) "likelihood" else "score"
    ans$p.warning <- panel_warning_p(ans,candidate)
    ans$alpha <- alpha
    ans$resolution <- budget$resolution
    ans$reachable <- budget$reachable
    ans$failed_refits <- 0L
    ans$alert <- if (budget$reachable && is.finite(ans$p.warning)) ans$p.warning<=alpha else NA
    ans["mc"] <- list(NULL)
    ans$mc_series <- mc_series
    if (mc_series>0L && !is.na(ans$alert))
        ans$mc <- panel_stability(counts,grid,B,alpha,seed,mc_series,candidate)
    ans$seed <- seed
    ans$groups <- names(arms)
    ans$cells <- do.call(rbind,unname(lapply(1:2,function(g)
        data.frame(group=names(arms)[g],left=c(0,grid[[g]]),right=c(grid[[g]],Inf),
            observed=counts[[g]],expected=sum(counts[[g]])*c(ans$fitted[[g]])))))
    structure(ans,class="mic_panel_bootstrap")
}

print.mic_panel_bootstrap <- function(x, ...) {
    prob <- if (identical(x$rule,"likelihood")) x$p.warning else x$p.joint
    limit <- if (is.null(x$alpha)) .05 else x$alpha
    number <- function(p) format(p,digits=4)
    often <- function(p) sprintf("in about %.1f%% of studies of this size",100*p)
    if (!is.finite(prob)) {
        say(sprintf(paste("Only the shape of the MIC distributions could be checked, not their spread: p = %s. If the",
                "model were right, MICs that disagree with it as much as these would be seen %s."),
                number(x$p.value),often(x$p.value)),
            "To check one shift between the groups, each needs at least two tested concentrations.")
    } else {
        meaning <- sprintf(paste("If both groups had the same loglogistic shape and spread and differed by one shift,",
            "MICs that disagree with this as much as these would be seen %s."),often(prob))
        if (isFALSE(x$reachable)) {
            say(sprintf("No decision: p = %s, and the limit of %s is unreachable with %s simulated data sets. Increase B.",
                        number(prob),format(limit),x$B),meaning)
        } else if (prob<=limit) {
            say(sprintf("The model with one shift between the groups does not describe these MICs (p = %s, limit %s).",
                        number(prob),format(limit)),meaning,
                paste("The reason can be a different spread, more than one population or another shape of the MICs; the",
                      "check does not tell which."),
                paste("Do not report the one ratio of MICs that this model gives; compare the percentage of isolates above",
                      "a concentration, as mic_cutoff_scan() does."))
        } else {
            say(sprintf("The check found no clear departure from the model with one shift between the groups (p = %s, limit %s).",
                        number(prob),format(limit)),meaning,
                "This does not show that one shift describes them: a study with few isolates can miss a departure.")
        }
    }
    d <- x$cells
    if (is.data.frame(d)) {
        cat("Isolates observed at each MIC (mg/L), and expected with one shift:\n")
        text <- function(v) format(v,trim=TRUE,drop0trailing=TRUE,digits=4)
        ends <- function(v) vapply(v,text,character(1))
        print_plain(data.frame(group=d$group,MIC=ifelse(d$left==0,paste0("<=",ends(d$right)),
            ifelse(is.infinite(d$right),paste0(">",ends(d$left)),ends(d$right))),
            observed=format(d$observed,trim=TRUE),expected=sprintf("%.1f",d$expected),stringsAsFactors=FALSE))
    }
    if (!is.null(x$resolution)) {
        say(sprintf("%s simulated data sets, smallest possible p %s, seed %s, %s failed.",x$B,number(x$resolution),
                    if (is.null(x$seed)) "not set" else x$seed,x$failed_refits))
        if (!is.null(x[["mc"]])) {
            m <- x[["mc"]]
            say(sprintf(paste("Repeated with %s other series of simulated data sets, %s fell at or below the limit and %s",
                "failed; the share expected in further series is %.1f%% to %.1f%%."),m$series,m$alarms,m$failed,
                100*m$low,100*m$high))
        }
    }
    invisible(x)
}
