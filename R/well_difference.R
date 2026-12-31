# Invert one directed test of p_cmp - p_ref <= d. With probability at
# least 1-gamma the unknown reference probability lies in [0,U]. On
# each subinterval use the most adverse endpoint for EACH binomial.
# This bounds the supremum even between grid points (Berger and Boos).
direct_well_lower <- function(x,n,y,m,tail) {
    gamma <- tail/10
    upper <- if (x==n) 1 else stats::qbeta(gamma,x+1,n-x,lower.tail=FALSE)
    if (!is.finite(upper) || tail<=1e-12)
        stop("The requested probability is numerically unresolved.")
    # Event Y/m-X/n >= y/m-x/n, including exact ties. Keep product exact.
    if (as.double(n)*m>2^53) stop("Group sizes too large for exact tie handling. Use separate bounds.")
    k <- seq.int(0,n)
    cut <- y-floor((as.double(x)-k)*m/n)-1
    edges <- seq(0,upper,length.out=129L)
    # Prune a subtree only by a bound valid on its WHOLE interval,
    # or by a single point large enough to rule out rejection. At depth
    # seven the leaves are exactly the 128 original fixed-grid intervals.
    ok <- function(d) {
        visit <- function(first,last) {
            hi <- edges[last]
            if (hi+d < 0) return(TRUE)
            cond <- stats::pbinom(cut,m,min(1,hi+d),lower.tail=FALSE)
            worst <- sum(stats::dbinom(k,n,edges[first])*cond)
            if (worst+gamma+1e-12 < tail) return(TRUE)
            if (last-first==1L) return(FALSE)
            witness <- sum(stats::dbinom(k,n,hi)*cond)
            if (witness+gamma+1e-12 >= tail) return(FALSE)
            mid <- (first+last)%/%2L
            visit(mid,last) && visit(first,mid)
        }
        visit(1L,length(edges))
    }
    # Keep only endpoints at which rejection was verified. The mesh
    # affects width, never the claimed level. Outward rounding at exit.
    low <- -1
    high <- y/m-x/n
    for (i in 1:20) {
        mid <- (low+high)/2
        if (ok(mid)) low <- mid else high <- mid
    }
    low
}
