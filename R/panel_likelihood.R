# The two alternative fits have independent intercepts and slopes. Work in
# the same centred, rescaled coordinates as the common-slope fit. The small
# category increment used in both likelihoods also keeps empty tails finite.
panel_slope_gain <- function(b,z,a,s) {
    loglik <- function(intercept,slope) {
        eta <- tcrossprod(slope,b$t)+intercept
        lp <- cbind(stats::plogis(eta,log.p=TRUE),0) +
              cbind(0,stats::plogis(-eta,log.p=TRUE)) +
              cbind(0,log(-expm1(-tcrossprod(slope,b$dx))),0)
        rowSums((z+.01)*lp)
    }
    null <- loglik(a,s)
    for (iter in seq_len(100L)) {
        p <- stats::plogis(tcrossprod(s,b$t)+a)
        score <- b$left-b$both*p
        info <- b$both*p*(1-p)
        ua <- rowSums(score)
        h <- rowSums(info)
        cross <- drop(info %*% b$t)
        w <- 1/expm1(tcrossprod(s,b$dx))
        us <- drop(score %*% b$t)+drop((b$mid*w) %*% b$dx)
        iss <- drop(info %*% (b$t^2))+drop((b$mid*w*(1+w)) %*% (b$dx^2))
        j <- iss-cross^2/h
        if (any(!is.finite(j) | j<=0))
            stop("Unresolved separate-slope information.")
        ds <- (us-cross*ua/h)/j
        da <- (ua-cross*ds)/h
        size <- pmax(abs(ds),abs(da))
        if (max(size)<1e-8) break
        if (iter==100L) stop("Separate-slope fit did not converge.")
        step <- pmin(1,2/size,ifelse(ds<0,-.8*s/ds,1))
        s <- s+step*ds
        a <- a+step*da
    }
    gain <- 2*(loglik(a,s)-null)
    if (any(!is.finite(gain) | gain< -1e-7))
        stop("Separate-slope likelihood comparison failed.")
    pmax(gain,0)
}
