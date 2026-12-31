# The ranks are 0,...,J, including the two end categories. At boundary j
# the exceedance event is rank >= j. Costs are ordinal steps.
geo_check_grid <- function(J) {
    if (!is.numeric(J) || length(J)!=1L || !is.finite(J) ||
        J < 1 || J!=floor(J) || J>=.Machine$integer.max)
        stop("Supply a positive integer number of thresholds.",call.=FALSE)
    as.integer(J)
}

geo_check_support <- function(lo,hi,J,n) {
    valid <- function(x) is.numeric(x) && is.null(dim(x)) && length(x)==n &&
        all(is.finite(x) & x>=0 & x<=J & x==floor(x))
    if (!n || !valid(lo) || !valid(hi) || any(lo>hi))
        stop("Require nonempty integer rank intervals in 0:J.",call.=FALSE)
}

geo_check_mass <- function(mass) {
    if (!is.numeric(mass) || !length(mass) || any(!is.finite(mass) | mass<0) ||
        any(abs((if (is.matrix(mass)) rowSums(mass) else sum(mass))-1)>1e-10))
        stop("Each distribution needs finite nonnegative masses summing to one.",
             call.=FALSE)
}

# The L1 norm is the maximum over its signed linear functionals. An
# individual rank contributes the prefix sum of the signs at that rank.
# Work on consecutive blocks of sign vectors to cap temporary storage.
geo_potentials <- function(index,J) {
    phi <- matrix(0, length(index), J+1L)
    for (j in seq_len(J))
        phi[,j+1L] <- phi[,j]+2*(bitwAnd(index,bitwShiftL(1L,j-1L))!=0L)-1
    phi
}

geo_support_values <- function(phi,lo,hi,fun) {
    val <- phi[,lo+1L,drop=FALSE]
    for (k in which(hi>lo))
        for (r in seq.int(lo[k]+1L,hi[k]))
            val[,k] <- fun(val[,k],phi[,r+1L])
    val
}

geo_max_signs <- function(A,B,loA,hiA,loB,hiB,J) {
    # Keep at most 2^20 scores at once, even with many replicate tables.
    N <- 2^J
    best <- rep(-Inf,nrow(A))
    arg <- integer(nrow(A))
    for (begin in seq.int(0,N-1,by=2048L)) {
        index <- seq.int(begin,min(begin+2047L,N-1L))
        phi <- geo_potentials(index,J)
        val <- rbind(-t(geo_support_values(phi,loA,hiA,pmin)),
                     t(geo_support_values(phi,loB,hiB,pmax)))
        block <- floor(2^20/length(index))
        for (first in seq.int(1L,nrow(A),by=block)) {
            rows <- seq.int(first,min(first+block-1L,nrow(A)))
            score <- cbind(A[rows,,drop=FALSE],B[rows,,drop=FALSE]) %*% val
            k <- max.col(score,ties.method="first")
            value <- score[cbind(seq_along(rows),k)]
            change <- value>best[rows]
            take <- rows[change]
            best[take] <- value[change]
            arg[take] <- index[k[change]]
        }
    }
    list(value=best,index=arg)
}

# Independent endpoint projections always contain the jointly feasible
# values. They are also used as conservative fallbacks for large grids.
geo_outer <- function(A,B,loA,hiA,loB,hiB,J) {
    survival <- function(m,r) m %*% outer(r,seq_len(J),">=")
    low <- survival(B,loB)-survival(A,hiA)
    high <- survival(B,hiB)-survival(A,loA)
    list(lower=rowSums(pmax(low,-high,0)),upper=rowSums(pmax(abs(low),abs(high))))
}

# With disjoint ordered blocks in each arm, a quantile u falls in a known
# rank interval in each sample. Matching the closest two ranks at every u
# gives two nondecreasing assignments and hence the exact minimum. The
# lengths of intersections of the quantile cells give the matched masses.
geo_monotone_min <- function(A,B,loA,hiA,loB,hiB) {
    partial <- function(m) {
        z <- seq_len(ncol(m))
        cbind(0,m %*% outer(z,z,"<="))
    }
    a <- partial(A)
    b <- partial(B)
    lower <- numeric(nrow(A))
    for (i in seq_along(loA)) for (j in seq_along(loB)) {
        cost <- max(0,loA[i]-hiB[j],loB[j]-hiA[i])
        if (cost==0) next
        both <- pmin(a[,i+1L],b[,j+1L])-pmax(a[,i],b[,j])
        lower <- lower+cost*pmax(0,both)
    }
    lower
}

# Internal simultaneous-study accelerator. Columns describe the same
# ordered disjoint rank intervals in every row of a given arm. The public
# kernel below also handles arbitrary overlapping sets within either arm.
geo_batch <- function(A,B,loA,hiA,loB,hiB,J) {
    J <- geo_check_grid(J)
    if (!is.matrix(A) || !is.matrix(B) || !nrow(A) || nrow(A)!=nrow(B))
        stop("Supply two nonempty mass matrices with matching row counts.",call.=FALSE)
    check <- function(x,lo,hi) {
        geo_check_support(lo,hi,J,ncol(x))
        geo_check_mass(x)
        if (length(lo)>1L && any(lo[-1L]<=hi[-length(hi)]))
            stop("Batch rank intervals must be ordered and disjoint.",call.=FALSE)
    }
    check(A,loA,hiA)
    check(B,loB,hiB)
    point <- all(loA==hiA) && all(loB==hiB)
    if (!point && J>16L)
        stop("Use geo_bounds for uncertain ranks above 16 thresholds.",call.=FALSE)
    A <- A/rowSums(A)
    B <- B/rowSums(B)
    ext <- geo_outer(A,B,loA,hiA,loB,hiB,J)
    if (point) {
        low <- high <- ext$lower
    } else {
        low <- geo_monotone_min(A,B,loA,hiA,loB,hiB)
        high <- geo_max_signs(A,B,loA,hiA,loB,hiB,J)$value
        if (any(low>high+1e-8 | low<ext$lower-1e-8 | high>ext$upper+1e-8))
            stop("Batch extrema conflict with the projected limits.",call.=FALSE)
        low <- pmin(ext$upper,pmax(low,ext$lower))
        high <- pmax(low,pmin(high,ext$upper))
    }
    data.frame(lower=low,upper=high,outer_lower=ext$lower,outer_upper=ext$upper,
               row.names=NULL)
}

geo_pool_intervals <- function(x,J) {
    if (!is.data.frame(x) || !all(c("lo","hi","mass") %in% names(x)) ||
        anyDuplicated(names(x)) || !is.null(dim(x$mass)))
        stop("Supply a table of lo, hi and mass.",call.=FALSE)
    geo_check_support(x$lo,x$hi,J,nrow(x))
    geo_check_mass(x$mass)
    x <- x[x$mass>0,c("lo","hi","mass"),drop=FALSE]
    x <- x[order(x$lo,x$hi,x$mass),,drop=FALSE]
    first <- c(TRUE,diff(x$lo)!=0 | diff(x$hi)!=0)
    m <- as.vector(rowsum(as.numeric(x$mass),cumsum(first),reorder=FALSE))
    data.frame(lo=as.integer(x$lo[first]),hi=as.integer(x$hi[first]),mass=m/sum(m))
}

# For a single pair use only cuts where a survival function changes.
# Consecutive cuts with identical values contribute their multiplicity.
geo_single_outer <- function(a,b) {
    knots <- sort(unique(c(a$lo,a$hi,b$lo,b$hi)))
    surv <- function(r,w) {
        p <- numeric(length(knots))
        k <- match(r,knots)
        p[unique(k)] <- as.vector(rowsum(w,k,reorder=FALSE))
        rev(cumsum(rev(p)))[-1L]
    }
    lower <- surv(b$lo,b$mass)-surv(a$hi,a$mass)
    upper <- surv(b$hi,b$mass)-surv(a$lo,a$mass)
    list(lower=sum(diff(knots)*pmax(lower,-upper,0)),
         upper=sum(diff(knots)*pmax(abs(lower),abs(upper))))
}

# Return only checked allocations. The mass constraint is per observed
# interval type, not just per group. Splitting probability mass is allowed.
geo_allocation <- function(x,i,rank,mass) {
    if (length(i)!=length(rank) || length(i)!=length(mass) ||
        any(!is.finite(mass) | mass < -1e-10) ||
        any(rank<x$lo[i] | rank>x$hi[i]) || !setequal(i,seq_len(nrow(x))))
        stop("Invalid allocation to the documented rank sets.")
    mass <- pmax(mass,0)
    totals <- as.vector(rowsum(mass,i,reorder=TRUE))
    error <- max(abs(totals-x$mass))
    if (error>1e-8) stop("Allocation does not preserve the observed masses.")
    # Repair machine-scale imbalance before recomputing the objective.
    absent <- totals==0
    if (any(absent)) {
        mass[match(which(absent),i)] <- x$mass[absent]
        totals[absent] <- x$mass[absent]
    }
    mass <- mass/totals[i]*x$mass[i]
    keep <- mass>0
    list(error=error,table=data.frame(lo=x$lo[i[keep]],hi=x$hi[i[keep]],
                                      rank=rank[keep],mass=mass[keep]))
}

geo_witness <- function(a,b,goal,dual=NULL) {
    assigned <- function(x) data.frame(lo=x$rank,hi=x$rank,mass=x$mass)
    value <- geo_single_outer(assigned(a$table),assigned(b$table))$lower
    if (!is.finite(value) || !is.finite(goal) || abs(goal-value)>1e-8)
        stop("The assigned distributions do not reproduce the objective.")
    gap <- if (is.null(dual)) NA_real_ else abs(value-dual)
    if (!is.null(dual) && (!is.finite(gap) || gap>1e-8))
        stop("The minimum failed its dual check.")
    list(a=a$table,b=b$table,value=value,mass_error=max(a$error,b$error),
         duality_gap=gap)
}

# A single LP allocation applies to all cuts jointly. The free variables
# are masses x_ir for allowed ranks and epigraph ordinates t_j >= |D_j|.
geo_min_lp <- function(a,b,J,solver) {
    x <- rbind(a,b)
    n <- nrow(x)
    len <- x$hi-x$lo+1L
    k <- sum(as.double(len))
    # lpSolve materializes dense transposes internally. Fall back rather
    # than try an unbounded allocation on an unusually large custom grid.
    if ((n+2*J)*(k+J)>4e6) stop("Rank allocation exceeds the LP memory limit.")
    i <- rep(seq_len(n),len)
    r <- x$lo[i]+sequence(len)-1L
    sign <- ifelse(i<=nrow(a),-1,1)
    Z <- sign*outer(r,seq_len(J),">=")
    E <- outer(i,seq_len(n),"==")
    mat <- rbind(cbind(t(E),matrix(0,n,J)),
                 cbind(t(Z),-diag(J)),cbind(-t(Z),-diag(J)))
    fit <- solver("min",c(numeric(k),rep(1,J)),mat,
                  c(rep("=",n),rep("<=",2L*J)),c(x$mass,numeric(2L*J)))
    if (!identical(as.integer(fit$status),0L) || length(fit$solution)!=k+J)
        stop("Unresolved primal rank allocation.")
    v <- fit$solution[seq_len(k)]
    arm <- i<=nrow(a)
    wa <- geo_allocation(a,i[arm],r[arm],v[arm])
    wb <- geo_allocation(b,i[!arm]-nrow(a),r[!arm],v[!arm])

    # Independent lower certificate. Maximize the weighted row minima
    # of Z %*% u for potentials with increments u in [-1,1]. lpSolve
    # requires nonnegative variables, so shift u by 1 and minima by J.
    dual <- solver("max",c(x$mass,numeric(J)),
                   rbind(cbind(E,-Z),cbind(matrix(0,J,n),diag(J))),
                   rep("<=",k+J),c(J-sign*r,rep(2,J)))
    if (!identical(as.integer(dual$status),0L) || length(dual$solution)!=n+J)
        stop("Unresolved dual rank allocation.")
    u <- pmax(-1,pmin(1,dual$solution[n+seq_len(J)]-1))
    potential <- sign*c(0,cumsum(u))[r+1L]
    certificate <- sum(x$mass*vapply(split(potential,i),min,numeric(1)))
    w <- geo_witness(wa,wb,fit$objval,certificate)
    w$increments <- u
    w
}

geo_sign_witness <- function(a,b,J) {
    opt <- geo_max_signs(matrix(a$mass,nrow=1L),matrix(b$mass,nrow=1L),
                         a$lo,a$hi,b$lo,b$hi,J)
    phi <- as.numeric(geo_potentials(opt$index,J))
    allocate <- function(x,select) {
        idx <- seq_len(nrow(x))
        rank <- vapply(idx,function(i) {
            allowed <- seq.int(x$lo[i],x$hi[i])
            allowed[select(phi[allowed+1L])]
        },integer(1))
        geo_allocation(x,idx,rank,x$mass)
    }
    w <- geo_witness(allocate(a,which.min),allocate(b,which.max),opt$value)
    w$increments <- diff(phi)
    w
}

geo_bounds <- function(a,b,J,solver=lpSolve::lp) {
    J <- geo_check_grid(J)
    a <- geo_pool_intervals(a,J)
    b <- geo_pool_intervals(b,J)
    ext <- geo_single_outer(a,b)
    reason <- c(lower="",upper="")
    if (all(a$lo==a$hi) && all(b$lo==b$hi)) {
        single <- function(x) geo_allocation(x,seq_len(nrow(x)),x$lo,x$mass)
        low <- high <- geo_witness(single(a),single(b),ext$lower)
        status <- "identified"
    } else {
        status <- "sharp"
        checked <- function(w) tryCatch({
            if (w$value<ext$lower-1e-8 || w$value>ext$upper+1e-8)
                stop("Extremum outside the endpoint projection.")
            w
        },error=function(e) list(reason=conditionMessage(e)))
        low <- checked(geo_min_lp(a,b,J,solver))
        high <- if (J<=16L) checked(geo_sign_witness(a,b,J)) else
            list(reason="More than 16 thresholds. Using the projected upper bound.")
        if (is.null(low$reason) && is.null(high$reason) && low$value>high$value+1e-8)
            low <- high <- list(reason="Inconsistent rank extrema.")
        if (!is.null(low$reason)) {
            reason["lower"] <- low$reason
            warning("Using the projected lower bound. ",low$reason,call.=FALSE)
            low <- NULL
        }
        if (!is.null(high$reason)) {
            reason["upper"] <- high$reason
            if (J<=16L) warning("Using the projected upper bound. ",high$reason,call.=FALSE)
            high <- NULL
        }
    }
    lower <- if (is.null(low)) ext$lower else min(ext$upper,max(ext$lower,low$value))
    upper <- if (is.null(high)) ext$upper else max(lower,min(ext$upper,high$value))
    list(lower=lower,upper=upper,outer_lower=ext$lower,outer_upper=ext$upper,
         lower_status=if (is.null(low)) "outer" else status,
         upper_status=if (is.null(high)) "outer" else status,
         witnesses=list(lower=low,upper=high),
         diagnostics=list(lower_reason=reason[["lower"]],upper_reason=reason[["upper"]],
             lower_mass_error=if (is.null(low)) NA_real_ else low$mass_error,
             upper_mass_error=if (is.null(high)) NA_real_ else high$mass_error,
             duality_gap=if (is.null(low)) NA_real_ else low$duality_gap))
}
