# Independent-unit bounded score calculus, with compressed frequency cells.
mdc_units <- function(w,n,g,id) {
    if (is.null(id)) {
        mult <- n
        aggregate <- function(v) (w/n)*v
    } else {
        mult <- rep(1,length(unique(id)))
        aggregate <- function(v) as.vector(rowsum(w*v,id,reorder=FALSE))
    }
    list(A=aggregate(g==1L),C=aggregate(g==2L),mult=mult,aggregate=aggregate)
}

# For scores Y_j in [-A_j,C_j], fixed centers b_j=q(C_j-A_j) ensure
# 1+lambda*(Y_j-b_j)>0. Under E sum(Y_j)<=delta the expectation of
# exp(-lambda*(delta-sum(b_j))) prod(1+lambda*(Y_j-b_j)) is at most 1.
# This includes nonidentical independent units and shared-arm clusters.
# The same argument applies to a single group's weighted mean.
mdc_e_terms <- function(score,A,C,mult) {
    centers <- c(0,.1,.5,.9,1)
    fractions <- c(.02,.05,.1,.2,.4,.65,.9)
    terms <- bets <- numeric()
    for (q in centers) {
        center <- q*(C-A)
        maxneg <- max((1-q)*A+q*C)
        if (maxneg<=0) next
        lambda <- fractions/maxneg
        # The smallest midpoint stake must contract in range-normalized
        # units as information grows. Include every independent frequency
        # copy in V, after combining all rows of any shared cluster.
        if (q==.5) lambda[1L] <- min(lambda[1L],2/sqrt(sum(mult*(A+C)^2)))
        lambda <- lambda[is.finite(lambda)]
        for (bet in lambda) {
            x <- bet*(score-center)
            if (any(!is.finite(x) | x<= -1)) stop("Invalid adaptive score range.",call.=FALSE)
            terms <- c(terms,sum(mult*log1p(x))+bet*sum(mult*center))
            bets <- c(bets,bet)
        }
    }
    if (!length(bets) || any(!is.finite(terms))) stop("Nonfinite adaptive e-value mixture.",call.=FALSE)
    list(terms=terms,bets=bets)
}

mdc_log_mixture <- function(z) {
    top <- max(z)
    if (!is.finite(top)) return(top)
    top+log(sum(exp(z-top)))-log(length(z))
}
mdc_log_evalue <- function(score,A,C,mult,delta) {
    x <- mdc_e_terms(score,A,C,mult)
    mdc_log_mixture(x$terms-x$bets*delta)
}

mdc_lower_bound <- function(score,A,C,mult,alpha,inference) {
    domain_lo <- -sum(mult*A)
    domain_hi <- sum(mult*C)
    # Zero-weight units do not affect the likelihood product or the range.
    use <- A+C>0
    if (!any(use)) return(0)
    score <- score[use];A <- A[use];C <- C[use];mult <- mult[use]
    if (any(score < -A-1e-12 | score > C+1e-12))
        stop("Independent-unit scores exceed their documented range.",call.=FALSE)
    score <- pmax(-A,pmin(C,score))
    point <- sum(mult*score)
    if (inference=="hoeffding") {
        margin <- sqrt(sum(mult*(A+C)^2)/2*(-log(alpha)))
        return(max(domain_lo,point-margin))
    }
    if (inference %in% c("pinelis","count")) {
        margin <- pinelis_margin(sum(mult*(A+C)^2),alpha)
        lower <- max(domain_lo,point-margin)
        if (inference=="pinelis") return(lower)
        # K = positive-arm successes + negative-arm non-successes.
        # The two one-sided rejection sets are upper tails of this same
        # count, hence nested for every fixed null. No adaptive selection
        # between unrelated confidence procedures is made here.
        m <- sum(mult)
        k <- sum(mult[(C>0 & score>0) | (A>0 & score==0)])
        val <- mdc_count_lower(k,m,alpha)
        exact <- -as.numeric(any(A>0))+(1+as.numeric(any(A>0) && any(C>0)))*val
        return(max(lower,exact))
    }
    if (inference!="adaptive") stop("Unknown inference method.")
    x <- mdc_e_terms(score,A,C,mult)
    low <- domain_lo
    high <- min(domain_hi,point)
    critical <- -log(alpha)
    # Monotone e(delta); the lower bracket is always conservative, including
    # when the smallest admissible null cannot be rejected.
    for (j in seq_len(48L)) {
        mid <- low+(high-low)/2
        if (mdc_log_mixture(x$terms-x$bets*mid)>=critical) low <- mid else high <- mid
    }
    max(domain_lo,min(point,low-1e-12))
}

mdc_threshold_weights <- function(thresholds,weights) {
    if (is.null(weights)) return(rep(1/length(thresholds),length(thresholds)))
    if (!is_numeric_vector(weights) || length(weights)!=length(thresholds) ||
        any(!is.finite(weights) | weights<=0))
        stop("Supply one finite positive multiplicity weight per threshold.",call.=FALSE)
    v <- weights/max(weights)
    v <- v/sum(v)
    if (any(v<=0)) stop("Threshold weights exceed numerical precision.",call.=FALSE)
    v
}

mdc_infer_bands <- function(b,w,n,g,id,thresholds,threshold_weights,conf.level,
                             inference,population_quantiles,bands=NULL,log_scale=FALSE,
                             cdf_intersection=FALSE,count_design=FALSE) {
    if (!is.logical(cdf_intersection) || length(cdf_intersection)!=1L || is.na(cdf_intersection))
        stop("cdf_intersection must be TRUE or FALSE.")
    if (cdf_intersection && !population_quantiles)
        stop("CDF intersection requires population_quantiles=TRUE in the same family.")
    if (inference=="count" && !count_design) inference <- "pinelis"
    unit <- mdc_units(w,n,g,id)
    A <- unit$A; C <- unit$C; mult <- unit$mult; aggregate <- unit$aggregate
    V <- sum(mult*(A+C)^2)
    if (!is.finite(V) || V<=0) stop("Invalid independent-unit weight mass.",call.=FALSE)
    alpha <- 1-conf.level
    contrast_alpha <- alpha*threshold_weights*(if(population_quantiles) .5 else 1)
    k <- length(thresholds)
    m <- if (is.null(bands)) 0L else nrow(bands)
    if (m) {
        share <- sum(contrast_alpha)/(k+m)
        contrast_alpha <- contrast_alpha*(k/(k+m))
    }
    group_alpha <- if(population_quantiles) alpha*threshold_weights*.5 else rep(0,length(thresholds))
    if (any(contrast_alpha/2<=0) || (population_quantiles && any(group_alpha/4<=0)))
        stop("Threshold multiplicity allocation is too small.",call.=FALSE)
    a <- g==1L
    z <- g==2L
    zero <- numeric(length(A))
    out <- lapply(seq_along(thresholds),function(i) {
        t <- thresholds[i]
        l <- b$left>=t
        u <- b$right>t
        cl <- aggregate(z*l-a*u)
        cu <- aggregate(a*l-z*u)
        low <- mdc_lower_bound(cl,A,C,mult,contrast_alpha[i]/2,inference)
        high <- -mdc_lower_bound(cu,C,A,mult,contrast_alpha[i]/2,inference)
        # Clamp only to the mathematical parameter domain. If a simultaneous
        # set is empty because of numerical or statistical incompatibility,
        # return the full domain, never a spurious directional conclusion.
        if (low>high) {low <- -1;high <- 1}
        row <- c(ci_lower=max(-1,low),ci_upper=min(1,high))
        if (population_quantiles) {
            # Same familywise budget covers both groups and both directions.
            a1 <- group_alpha[i]/4
            slA <- mdc_lower_bound(aggregate(a*l),zero,A,mult,a1,inference)
            suA <- -mdc_lower_bound(aggregate(-a*u),A,zero,mult,a1,inference)
            slB <- mdc_lower_bound(aggregate(z*l),zero,C,mult,a1,inference)
            suB <- -mdc_lower_bound(aggregate(-z*u),C,zero,mult,a1,inference)
            row <- c(row,reference_cdf_lower=max(0,1-suA),reference_cdf_upper=min(1,1-slA),
                     comparison_cdf_lower=max(0,1-suB),comparison_cdf_upper=min(1,1-slB))
        }
        row
    })
    table <- as.data.frame(do.call(rbind,out))
    margin <- sqrt(V/2*(-log(contrast_alpha/2)))
    ans <- list(table=table,range_square_sum=V,margin=if(length(unique(margin))==1L) margin[1L] else margin,
         budget=list(contrast=contrast_alpha,group=group_alpha,threshold=thresholds,
                     allocation=threshold_weights))
    if (m) {
        ans$budget$interval <- rep(share,m)
        ans$intervals <- mdc_band_table(b,w,n,g,id,bands,share,inference,log_scale)
    }
    ans$inference_used <- inference
    if (cdf_intersection) ans <- mdc_intersect_bands(ans,thresholds,log_scale)
    ans
}
