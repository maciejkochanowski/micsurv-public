# The first column is the binary group indicator. There is no intercept:
# ordered cutpoints absorb it. PO-G also absorbs the group coefficient.
ordinal_rows <- function(bounds,x,cuts,z,separate=FALSE) {
    gx <- if (separate) x[,1L] else rep(0,nrow(x))
    gz <- if (separate) z[,1L] else rep(0,nrow(z))
    if (separate) {
        x <- x[,-1L,drop=FALSE]
        z <- z[,-1L,drop=FALSE]
    }
    # Monotone step basis, indexed by documented wells rather than observed positives.
    grids <- lapply(split(cuts,gz),function(d) sort(unique(d)))
    len <- lengths(grids)
    if (sum(len)+ncol(x)>500L ||
        (sum(len)+ncol(x))*(nrow(x)+nrow(z))>5e6)
        stop("Ordinal design is too large for a dense fit.")
    steps <- function(t,g,X) {
        B <- do.call(cbind,lapply(names(grids),function(k) {
            active <- g==as.numeric(k)
            if (any(active & is.finite(t) & t>0 & !t %in% grids[[k]]))
                stop("An interval endpoint is outside its documented grid.")
            outer(t,grids[[k]],">=")*active
        }))
        cbind(B,X)
    }
    order <- sequence(len)
    lower <- c(ifelse(order==1L,-30,1e-7),rep(-30,ncol(x)))
    init <- c(unlist(lapply(grids,function(t) {
        l <- log2(t)
        c(l[1]-mean(l),diff(l))
    }),use.names=FALSE),numeric(ncol(x)))
    list(L=steps(bounds$left,gx,x),R=steps(bounds$right,gx,x),
         Z=steps(cuts,gz,z),hasl=bounds$left>0,hasr=is.finite(bounds$right),
         start=pmin(20,pmax(lower,init)),lower=lower,upper=rep(30,length(lower)))
}

# Stable log[logistic(R)-logistic(L)] and its analytic gradient. Infinite
# endpoints contribute exactly zero to the corresponding log survival term.
ordinal_fit <- function(design,n) {
    at <- n>0
    if (!any(at)) stop("No positive training frequencies.")
    n <- n[at]
    L <- design$L[at,,drop=FALSE]
    R <- design$R[at,,drop=FALSE]
    hasl <- design$hasl[at]; hasr <- design$hasr[at]
    mid <- hasl & hasr
    previous <- cached <- NULL
    eval_at <- function(theta) {
        if (identical(theta,previous)) return(cached)
        x <- drop(L%*%theta); y <- drop(R%*%theta)
        gap <- y[mid]-x[mid]
        if (any(gap<=0)) stop("Ordered cutpoints not separated.")
        ll <- hasl*stats::plogis(-x,log.p=TRUE)+hasr*stats::plogis(y,log.p=TRUE)
        ll[mid] <- ll[mid]+log(-expm1(-gap))
        dl <- -hasl*stats::plogis(x); dr <- hasr*stats::plogis(-y)
        adj <- 1/expm1(gap)
        dl[mid] <- dl[mid]-adj; dr[mid] <- dr[mid]+adj
        previous <<- theta
        cached <<- list(value=-sum(n*ll),gradient=-drop(crossprod(L,n*dl)+crossprod(R,n*dr)))
        cached
    }
    fn <- function(p) eval_at(p)$value
    gr <- function(p) eval_at(p)$gradient
    lo <- design$lower; up <- design$upper
    kkt <- function(p) max(abs(p-pmax(lo,pmin(up,p-gr(p)))))
    fit <- stats::optim(design$start,fn,gr,method="L-BFGS-B",lower=lo,upper=up,
               control=list(maxit=800,factr=10,pgtol=1e-8,lmm=15))
    if (fit$convergence!=0L || kkt(fit$par)>1e-4) {
        alt <- stats::nlminb(fit$par,fn,gr,lower=lo,upper=up,
                    control=list(iter.max=800,eval.max=1500,rel.tol=1e-13))
        if (is.finite(alt$objective) && alt$objective<=fit$value+1e-7 &&
            kkt(alt$par)<kkt(fit$par)) fit <- alt
    }
    x <- fit$par
    score <- kkt(x)
    if (!is.finite(fn(x)) || !is.finite(score) || score>1e-3)
        stop("Ordinal fit failed the projected gradient check.")
    near <- x<=lo+1e-6 | x>=up-1e-6
    floor_gap <- lo>0 & x<=lo+1e-6
    list(cdf=stats::plogis(drop(design$Z%*%x)),nll=fn(x),gradient=score,
         boundary=any(near),gaps_at_floor=sum(floor_gap),other_limits=sum(near & !floor_gap),
         optimizer_code=fit$convergence,parameters=x)
}

# Use training frequencies as replication counts, including for the scale.
# A local origin keeps recoded years stable. Only quantitative adjustment
# columns change. The group indicator and factor contrasts remain intact.
ordinal_training <- function(z,train,shapes) {
    use <- train>0
    if (!any(use)) stop("No positive training frequencies.")
    x <- z$design[use,,drop=FALSE]
    j <- z$quantitative
    transform <- NULL
    if (length(j)) {
        w <- train[use]/sum(train[use])
        origin <- x[1L,j]
        y <- sweep(x[,j,drop=FALSE],2L,origin)
        offset <- drop(crossprod(w,y))
        y <- sweep(y,2L,offset)
        scale <- sqrt(drop(crossprod(w,y^2)))
        if (any(!is.finite(scale) | scale<=0))
            stop("A quantitative column has zero or invalid training variance.")
        transform <- data.frame(column=z$quantitative_names,center=origin+offset,scale=scale,
                                row.names=NULL)
        x[,j] <- sweep(y,2L,scale,"/")
        # Last columns in L, R and Z are the slopes. PO-G omits only
        # the first one, so counting back from the right works for both.
        shapes <- lapply(shapes,function(d) {
            k <- ncol(d$Z)-ncol(x)+j
            for (field in c("L","R","Z")) {
                v <- sweep(d[[field]][,k,drop=FALSE],2L,origin)
                d[[field]][,k] <- sweep(sweep(v,2L,offset),2L,scale,"/")
            }
            d
        })
    }
    rank <- qr(cbind(1,x))$rank
    if (rank!=ncol(x)+1L)
        stop("Training prediction design is not identifiable (rank ",rank," of ",ncol(x)+1L,").")
    list(shapes=shapes,transform=transform,rank=rank)
}
