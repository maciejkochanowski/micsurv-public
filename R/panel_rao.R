# Optional 2 by 2 research screen. The panel geometry and cell sizes are
# restricted to the designs assessed in the article. The four independent
# cells are ordered (group, stratum) = (0,0), (0,1), (1,0), (1,1).
panel_rao_inputs <- function(q,profiles) {
    group <- q$z$different
    vars <- q$z$predictors
    if (length(group)!=1L || length(vars)!=2L || !group %in% vars)
        stop("The Rao screen needs a group and one binary additive predictor.")
    other <- setdiff(vars,group)
    g <- match(q$data[[group]],profiles[[group]])
    h <- match(q$data[[other]],sort(unique(q$data[[other]])))
    if (anyNA(g) || anyNA(h) || !setequal(g,1:2) || !setequal(h,1:2))
        stop("The Rao screen needs two observed groups and two strata.")
    cell <- 2*(g-1L)+h
    n <- vapply(1:4,function(i) sum(q$w[cell==i]),numeric(1))
    if (length(unique(n))!=1L || !n[1L] %in% c(15,75))
        stop("The Rao screen needs 15 or 75 independent observations in each of four cells.")
    panels <- lapply(1:2,function(a) {
        id <- unique(q$id[g==a])
        if (length(id)!=1L) stop("The Rao screen needs one documented panel per group.")
        q$grids[[id]]
    })
    # A common translation on the log scale changes only the intercept.
    shift <- log2(panels[[1L]][1L])+2
    matches <- function(x,expected)
        length(x)==length(expected) && all(abs(log2(x)-shift-expected)<1e-12)
    full <- function(x) matches(x,-2:3)
    if (!full(panels[[1L]]) || !(full(panels[[2L]]) ||
        (n[1L]==75 && matches(panels[[2L]],c(-1,1,3)))))
        stop("Panel geometry is outside the evaluated 2 by 2 designs.")
    tab <- lapply(1:4,function(j) {
        i <- which(cell==j)
        cuts <- panels[[g[i[1L]]]]
        k <- match(q$b$right[i],c(cuts,Inf))
        if (anyNA(k) || any(c(0,cuts)[k]!=q$b$left[i]))
            stop("The Rao screen requires one recorded panel category per reading.")
        vapply(seq_len(length(cuts)+1L),function(b) sum(q$w[i][k==b]),numeric(1))
    })
    list(counts=tab,short=!full(panels[[2L]]),n=n[1L],group=group,stratum=other)
}

# Solve an arrowhead information system with the additive constraint
# a00 - a01 - a10 + a11 = 0 on the four cell intercepts. Rows are fits.
panel_rao_solve <- function(h,cross,ss,u,us) {
    cst <- c(1,-1,-1,1)
    if (any(!is.finite(h) | h<=0)) stop("Rao intercept information is unresolved.")
    A <- rowSums(1/h)
    D <- drop((cross/h)%*%cst)
    F <- rowSums(ss-cross^2/h)
    v <- drop((u/h)%*%cst)
    w <- us-rowSums(u*cross/h)
    den <- F+D^2/A
    if (any(!is.finite(den) | den<=0)) stop("Rao scale information is unresolved.")
    ds <- (w+D*v/A)/den
    da <- (u-cross*ds-tcrossprod((v-D*ds)/A,cst))/h
    list(intercept=da,slope=ds)
}

panel_rao_fit <- function(counts,short,n) {
    cuts <- rep(list(-2:3),4)
    if (short) cuts[3:4] <- rep(list(c(-1,1,3)),2)
    m <- nrow(counts[[1L]])
    a <- matrix(0,m,4L)
    s <- rep(1,m)
    parts <- lapply(1:4,function(j) {
        z <- counts[[j]]
        i <- seq_along(cuts[[j]])
        list(left=z[,i,drop=FALSE],both=z[,i,drop=FALSE]+z[,i+1,drop=FALSE],
             mid=n-z[,1L]-z[,ncol(z)],width=cuts[[j]][2L]-cuts[[j]][1L])
    })
    u <- us <- h <- cross <- ss <- a
    prob <- vector("list",4L)
    for (iter in 1:50) {
        for (j in 1:4) {
            x <- cuts[[j]]
            b <- parts[[j]]
            pr <- stats::plogis(a[,j]+tcrossprod(s,x))
            prob[[j]] <- pr
            w <- 1/expm1(s*b$width)
            score <- b$left-b$both*pr
            inf <- b$both*pr*(1-pr)
            u[,j] <- rowSums(score)
            us[,j] <- drop(score%*%x)+b$mid*w*b$width
            h[,j] <- rowSums(inf)
            cross[,j] <- drop(inf%*%x)
            ss[,j] <- drop(inf%*%(x^2))+b$mid*w*(1+w)*b$width^2
        }
        total <- rowSums(us)
        if (max(abs(c(total,u[,1]-u[,4],u[,2]+u[,4],u[,3]+u[,4])))<1e-8) break
        if (iter==50L) stop("Rao null fit did not converge.")
        step <- panel_rao_solve(h,cross,ss,u,total)
        ds <- step$slope
        da <- step$intercept
        weight <- pmax(1,-ds/(.8*s),abs(ds)/2,abs(da[,1])/2,abs(da[,2])/2,
                       abs(da[,3])/2,abs(da[,4])/2)
        a <- a+da/weight
        s <- s+ds/weight
    }
    # Rao tests use expected information under the refitted null.
    dev <- numeric(m)
    for (j in 1:4) {
        x <- cuts[[j]]
        d <- parts[[j]]$width
        pr <- prob[[j]]
        p <- cbind(pr,1)-cbind(0,pr)
        if (any(!is.finite(p) | p<=0)) stop("Unresolved Rao fitted category probability.")
        prob[[j]] <- p
        i <- seq_along(x)
        inf <- n*(p[,i,drop=FALSE]+p[,i+1,drop=FALSE])*pr*(1-pr)
        h[,j] <- rowSums(inf)
        cross[,j] <- drop(inf%*%x)
        w <- 1/expm1(s*d)
        ss[,j] <- drop(inf%*%(x^2))+n*(pr[,length(x)]-pr[,1])*w*(1+w)*d^2
        z <- counts[[j]]
        dev <- dev+2*rowSums(z*log(pmax(z,1)/(n*p)))
    }
    efficient <- function(nu,ns,j,score) {
        step <- panel_rao_solve(h,cross,ss,nu,ns)
        info <- j-rowSums(step$intercept*nu)-ns*step$slope
        if (any(!is.finite(info) | info<=0)) stop("Rao contrast information is unresolved.")
        score^2/info
    }
    # Scaling the second arm changes both its slope and the coefficient
    # of the other predictor. Intercept terms are nuisance parameters.
    offset <- (a[,2L]-a[,1L])/s
    nu <- matrix(0,m,4)
    nu[,3] <- cross[,3]
    nu[,4] <- cross[,4]+offset*h[,4]
    ns <- ss[,3]+ss[,4]+offset*cross[,4]
    spread <- efficient(nu,ns,ns+offset*nu[,4],us[,3]+us[,4]+offset*u[,4])
    nu[,] <- 0
    nu[,4] <- h[,4]
    interaction <- efficient(nu,cross[,4],h[,4],u[,4])
    statistic <- cbind(spread=spread,interaction=interaction,deviance=dev)
    df <- c(1,1,sum(lengths(cuts))-4)
    tails <- matrix(stats::pchisq(statistic,rep(df,each=m),lower.tail=FALSE),m,3,
                    dimnames=dimnames(statistic))
    list(prob=prob,statistic=statistic,tails=tails,
         minimum=pmin(tails[,1],tails[,2],tails[,3]))
}

panel_rao <- function(q,profiles,seed) {
    d <- tryCatch(panel_rao_inputs(q,profiles),error=identity)
    if (inherits(d,"error")) return(list(status="ineligible",reason=conditionMessage(d)))
    B <- 999L
    if (!is.null(seed)) {
        had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
        if (had) previous <- get(".Random.seed",envir=.GlobalEnv)
        on.exit(if (had) assign(".Random.seed",previous,envir=.GlobalEnv)
                else rm(".Random.seed",envir=.GlobalEnv))
        set.seed(seed)
    }
    ans <- list(status="unresolved",B=B,seed=seed,cutoff=.04,n_per_cell=d$n,
        group=d$group,stratum=d$stratum,short=d$short,alert=NA,p.value=NA_real_)
    # Preserve the LP audit if either the observed or a simulated fit fails.
    tryCatch({
        obs <- panel_rao_fit(lapply(d$counts,matrix,nrow=1L),d$short,d$n)
        y <- lapply(obs$prob,function(p) t(stats::rmultinom(B,d$n,p[1L,])))
        ref <- panel_rao_fit(y,d$short,d$n)
        diff <- ref$minimum-obs$minimum
        ans$exceedances <- sum(diff<=1e-14)
        ans$ties <- sum(abs(diff)<=1e-14)
        ans$statistic <- obs$statistic[1L,]
        ans$component_tails <- obs$tails[1L,]
        ans$p.value <- (1+ans$exceedances)/(B+1)
        ans$alert <- ans$p.value<=ans$cutoff
        ans$status <- "available"
        ans
    },error=function(e) {
        ans$reason <- conditionMessage(e)
        ans
    })
}
