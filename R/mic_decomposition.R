# Minimise uniform slack subject to X*b + S*s <= rhs + slack, s >= 0.
# The same rectangle is used in every comparison. The dual certifies exclusions.
panel_slack <- function(X,S,rhs,well,side,tol=1e-7) {
    empty <- data.frame(well_id=integer(),side=character(),weight=numeric())
    if (!length(rhs)) return(list(slack=0,dual=0,proof=empty))
    p <- ncol(X); q <- ncol(S)
    fit <- lpSolve::lp("min",c(numeric(2*p+q),1),cbind(X,-X,S,-1),
                       rep("<=",length(rhs)),rhs)
    if (fit$status!=0L) stop("Unresolved primal program.")
    b <- fit$solution[seq_len(p)]-fit$solution[p+seq_len(p)]
    s <- fit$solution[2*p+seq_len(q)]
    v <- fit$objval
    if (!is.finite(v) || v < -tol || any(s < -tol) ||
        max(X%*%b+S%*%s-rhs-v)>tol) stop("Unverified primal solution.")
    if (v<=tol) return(list(slack=0,dual=0,proof=empty))
    dual <- lpSolve::lp("max",-rhs,rbind(t(X),t(S),rep(1,length(rhs))),
             c(rep("=",p),rep(">=",q),"<="),c(numeric(p+q),1))
    w <- dual$solution
    if (dual$status!=0L || any(!is.finite(w)) || min(w) < -tol ||
        sum(w)>1+tol || max(abs(crossprod(w,X)))>tol ||
        (q && min(crossprod(w,S)) < -tol) || abs(v+sum(rhs*w))>tol ||
        -sum(rhs*w)<=tol) stop("Unverified dual certificate.")
    proof <- data.frame(well_id=well,side=side,weight=w)
    list(slack=v,dual=-sum(rhs*w),proof=proof[w>0,,drop=FALSE])
}

panel_relax <- function(X,S,tab,family,ordinal=FALSE) {
    quant <- switch(family,loglogistic=stats::qlogis,lognormal=stats::qnorm,
                    weibull=function(x) log(-log1p(-x)))
    i <- which(tab$lower>0)
    j <- which(tab$upper<1)
    k <- c(i,j)
    sg <- c(rep(1,length(i)),rep(-1,length(j)))
    Q <- quant(c(tab$lower[i],tab$upper[j]))
    side <- ifelse(sg>0,"lower","upper")
    if (ordinal) {
        # The intercept is free. Further cumulative-link thresholds have
        # non-negative increments, so no extra inequalities need relaxing.
        t <- tab$concentration
        increments <- outer(t,sort(unique(t))[-1L],">=")*1
        panel_slack(-sg*X[k,,drop=FALSE],-sg*increments[k,,drop=FALSE],
                    -sg*Q,tab$well_id[k],side)
    } else panel_slack(sg*X[k,,drop=FALSE],sg*Q*S[k,,drop=FALSE],
                       sg*log2(tab$concentration[k]),tab$well_id[k],side)
}

panel_explain <- function(status) {
    if (status["M0"]=="not_excluded") return("The base model remains possible. Compatibility does not establish fit.")
    if (status["M5"]=="excluded")
        return("Incompatibility persists inside individual cells. Inspect the distribution shape and measurement records.")
    if (status["M5"]=="unresolved") return("Numerical uncertainty prevents localization.")
    if (any(status[c("M1","M2","M3","M4")]=="unresolved"))
        return("Some relaxations could not be verified. Inspect the individual results.")
    a <- status["M1"]=="not_excluded"
    b <- status["M3"]=="not_excluded"
    if (a && b) return("Group scales and separate locations each remove the conflict. Several explanations remain.")
    if (a) return("Separate group scales remove the conflict. Inspect spread by group.")
    if (b) return(if (status["M2"]=="not_excluded")
        "Pairwise interactions remove the conflict. Inspect subgroup differences."
        else "Separate cell locations remove the conflict. Inspect subgroup and panel structure.")
    if (status["M4"]=="not_excluded")
        return("Separate cell locations with group scales remove the conflict.")
    "Separate locations and scales within cells remove the conflict. No single cause is established."
}

panel_decompose <- function(a,arm,assign,models=a$summary$family) {
    tab <- a$wells
    groups <- split(seq_len(nrow(tab)),tab$block)
    if (length(unique(arm))!=2L || length(arm)!=nrow(tab) || anyNA(arm))
        stop("Decomposition requires two observed groups.")
    X <- a$design
    if (length(groups)*nrow(tab)>2e6 || length(assign)>120)
        stop("Too many cells or predictors for the dense decomposition.")
    by_arm <- cbind(as.numeric(arm==1L),as.numeric(arm==2L))
    shared <- matrix(1,nrow(tab),1L)
    by_cell <- diag(length(groups))[tab$block,,drop=FALSE]
    pair <- X
    for (j in which(assign>0)) {
        k <- which(assign>0 & assign<assign[j])
        if (length(k)) pair <- cbind(pair,X[,j]*X[,k,drop=FALSE])
    }
    # Aliased interactions do not change the feasible set.
    qr_pair <- qr(pair)
    pair <- pair[,qr_pair$pivot[seq_len(qr_pair$rank)],drop=FALSE]
    rows <- cells <- cert <- notes <- list()
    for (f in models) {
        base <- a$summary[a$summary$family==f,]
        failures <- character()
        checked <- function(...) tryCatch(panel_relax(...),error=function(e) {
            failures <<- c(failures,conditionMessage(e))
            list(slack=NA_real_,dual=NA_real_,proof=NULL)
        })
        local <- lapply(groups,function(k)
            checked(shared[k,,drop=FALSE],shared[k,,drop=FALSE],tab[k,],f))
        vals <- vapply(local,"[[",numeric(1),"slack")
        worst <- if (anyNA(vals)) which(is.na(vals))[1] else which.max(vals)
        first <- vapply(groups,"[",integer(1),1L)
        cells[[f]] <- data.frame(family=f,tab[first,c("block","profile","panel","n")],
                           slack_log2=vals,excluded=vals>1e-7,row.names=NULL)
        fits <- list(M0=list(slack=base$slack_log2,dual=base$dual_log2,proof=a$certificate[[f]]),
          M1=checked(X,by_arm,tab,f), M2=checked(pair,shared,tab,f),
          M3=checked(by_cell,shared,tab,f), M4=checked(by_cell,by_arm,tab,f),
          M5=local[[worst]], M6=checked(X,NULL,tab,f,TRUE))
        sl <- vapply(fits,"[[",numeric(1),"slack")
        status <- ifelse(is.na(sl),"unresolved",ifelse(sl>1e-7,"excluded","not_excluded"))
        rows[[f]] <- data.frame(family=f,variant=names(sl),slack=sl,
            units=c(rep("log2_mg_L",6),"link"),dual=vapply(fits,"[[",numeric(1),"dual"),
            status=status,row.names=NULL)
        cert[[f]] <- lapply(fits,"[[","proof")
        cert[[f]]$individual <- lapply(local,"[[","proof")
        notes[[f]] <- data.frame(family=f,excluded_cells=sum(vals>1e-7),cells=length(vals),
                  interpretation=panel_explain(status),numerical=paste(unique(failures),collapse=" "))
    }
    list(summary=do.call(rbind,rows),cells=do.call(rbind,cells),certificates=cert,
         advice=do.call(rbind,notes),wells=tab,conf.level=a$conf.level)
}
