# Outcome-blind overlap weighting for the fixed, reviewed comparison design.
# These are weights for a conditional-on-design estimand, not a causal model.
mdc_overlap_design <- function(data,g,n,id,strata,weighting,support,adjustment_formula=NULL) {
    if (is.null(adjustment_formula)) {
        # Constant variables do not need a model column.
        vary <- strata[vapply(data[strata],function(x) length(unique(x))>1L,logical(1))]
        adjustment_formula <- if (length(vary)) stats::reformulate(vary) else ~1
    }
    if (!inherits(adjustment_formula,"formula") || length(adjustment_formula)!=2L ||
        "." %in% all.names(adjustment_formula) ||
        !all(all.vars(adjustment_formula) %in% strata))
        stop("The adjustment formula must be one-sided and use only specified covariates.",call.=FALSE)
    terms0 <- stats::terms(adjustment_formula)
    vary0 <- strata[vapply(data[strata],function(x) length(unique(x))>1L,logical(1))]
    if (!all(vary0 %in% all.vars(adjustment_formula)))
        stop("The adjustment formula must include all nonconstant specified covariates.",call.=FALSE)
    if (attr(terms0,"intercept")!=1L || length(attr(terms0,"offset")))
        stop("The adjustment formula requires an intercept and no offset.",call.=FALSE)
    values <- lapply(strata,function(v) {
        x <- mdc_column(data,v,"adjustment")
        mdc_codes(x,"adjustment")
        if (!(is.factor(x) || is.character(x) || is.logical(x) || is_numeric_vector(x)))
            stop("Adjustment variables must be numeric, logical, character or factor.",call.=FALSE)
        x
    })
    names(values) <- strata
    categorical <- vapply(values,function(x) !is_numeric_vector(x),logical(1))
    cat_vars <- strata[categorical]
    continuous <- strata[!categorical]
    # Screen joint categorical cells and marginal numeric ranges within each
    # such cell. This is a fixed-design screen, not proof of joint positivity.
    if (length(cat_vars)) {
        keys <- lapply(values[cat_vars],function(x) match(x,sort(unique(x))))
        key <- do.call(paste,c(unname(keys),sep="/"))
    } else key <- rep("all",length(g))
    lev <- sort(unique(key),method="radix")
    s <- match(key,lev)
    keep <- rep(FALSE,length(g))
    for (j in seq_along(lev)) {
        i <- which(s==j)
        if (!all(1:2 %in% g[i])) next
        use <- rep(TRUE,length(i))
        for (v in continuous) {
            x <- values[[v]][i]
            lo <- max(min(x[g[i]==1L]),min(x[g[i]==2L]))
            hi <- min(max(x[g[i]==1L]),max(x[g[i]==2L]))
            use <- use & x>=lo & x<=hi
        }
        if (all(1:2 %in% g[i[use]])) keep[i[use]] <- TRUE
    }
    if (!any(keep)) stop("No common covariate support for overlap adjustment.",call.=FALSE)
    if (support=="strict" && any(!keep))
        stop("Incomplete common covariate support. Use support='overlap' to explicitly restrict the target.",call.=FALSE)
    d <- data[keep,,drop=FALSE]
    gg <- g[keep]
    nn <- n[keep]
    ii <- if (is.null(id)) NULL else id[keep]
    base <- nn
    if (weighting=="cluster") {
        # Equal weight per cluster membership within each arm, before
        # covariate balancing. A shared ID remains one inferential unit.
        key2 <- paste(gg,ii,sep="/")
        k <- match(key2,unique(key2))
        base <- nn/as.vector(rowsum(nn,k,reorder=FALSE))[k]
    }
    # Constant terms after support restriction are dealt with by preserving
    # a factor basis and removing redundant model columns.
    if (is.null(attr(terms0,"term.labels"))) stop("Invalid adjustment formula.")
    # Raw factors that become constant are retained for audit but do not
    # supply a contrast column. Keep an unused artificial level if necessary.
    for (v in cat_vars) {
        x <- factor(d[[v]])
        if (nlevels(x)==1L) x <- factor(as.character(x),levels=make.unique(c(levels(x),".unused")))
        d[[v]] <- x
    }
    if (!length(all.vars(adjustment_formula))) {
        X <- matrix(1,nrow(d),1L,dimnames=list(NULL,"(Intercept)"))
    } else {
        frame <- stats::model.frame(adjustment_formula,data=d,na.action=stats::na.fail,
                                    drop.unused.levels=FALSE)
        X <- stats::model.matrix(attr(frame,"terms"),frame)
    }
    if (nrow(X)!=length(gg) || any(!is.finite(X)))
        stop("Nonfinite or misaligned adjustment design.",call.=FALSE)
    # Centre and scale nonconstant columns; remove exactly redundant
    # directions without changing the model span. Keep original columns
    # for the balance audit, including any removed redundant term.
    Xs <- X
    for (j in which(colnames(X)!="(Intercept)")) {
        mu <- sum(base*X[,j])/sum(base)
        v <- X[,j]-mu
        scale <- sqrt(sum(base*v^2)/sum(base))
        Xs[,j] <- if (is.finite(scale) && scale>0) v/scale else 0
    }
    qrX <- qr(Xs,tol=1e-10)
    take <- sort(qrX$pivot[seq_len(qrX$rank)])
    if (!length(take)) stop("Empty adjustment design.",call.=FALSE)
    warnings <- character()
    fit <- withCallingHandlers(stats::glm.fit(x=Xs[,take,drop=FALSE],y=as.numeric(gg==2L),
        weights=base/sum(base)*sum(nn),family=stats::quasibinomial(),
        control=stats::glm.control(epsilon=1e-11,maxit=100L)),
        warning=function(w) {
            warnings <<- c(warnings,conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    e <- unname(fit$fitted.values)
    if (!isTRUE(fit$converged) || isTRUE(fit$boundary) || length(warnings) ||
        any(!is.finite(e) | e<=1e-8 | e>=1-1e-8) || any(!is.finite(fit$coefficients)))
        stop("Unstable or separated overlap adjustment model; revise the prespecified covariates.",
             call.=FALSE)
    erange <- lapply(1:2,function(a) range(e[gg==a]))
    score_lo <- max(erange[[1L]][1L],erange[[2L]][1L])
    score_hi <- min(erange[[1L]][2L],erange[[2L]][2L])
    if (score_lo>score_hi+1e-10)
        stop("No overlapping fitted propensity score ranges.",call.=FALSE)
    ow <- base*ifelse(gg==2L,1-e,e)
    for (a in 1:2) ow[gg==a] <- ow[gg==a]/sum(ow[gg==a])
    if (any(!is.finite(ow) | ow<=0))
        stop("Overlap weights are numerically invalid.",call.=FALSE)
    # Audit standardized differences relative to pre-adjustment pooled SD.
    # Means of all fitted design columns should balance by the score equation.
    balance_one <- function(x) {
        if (length(unique(x))==1L) return(c(reference_before=x[1L],comparison_before=x[1L],
            reference_after=x[1L],comparison_after=x[1L],smd_before=0,smd=0))
        mean0 <- vapply(1:2,function(a) stats::weighted.mean(x[gg==a],base[gg==a]),numeric(1))
        var0 <- vapply(1:2,function(a) stats::weighted.mean((x[gg==a]-mean0[a])^2,
            base[gg==a]),numeric(1))
        mean1 <- vapply(1:2,function(a) sum(ow[gg==a]*x[gg==a]),numeric(1))
        den <- sqrt(mean(var0))
        smd <- function(d) if (den>0) d/den else if(abs(d)<=1e-12*max(1,max(abs(x)))) 0 else sign(d)*Inf
        c(reference_before=mean0[1],comparison_before=mean0[2],
          reference_after=mean1[1],comparison_after=mean1[2],
          smd_before=smd(mean0[2]-mean0[1]),smd=smd(mean1[2]-mean1[1]))
    }
    auditX <- X[,colnames(X)!="(Intercept)",drop=FALSE]
    # Raw continuous variables not present linearly in a spline-only model
    # are checked separately; raw factors are already screened for support.
    rawX <- if (length(continuous)) as.matrix(d[continuous]) else matrix(numeric(),nrow(d),0L)
    if (ncol(rawX)) colnames(rawX) <- paste0("raw:",continuous)
    for (v in cat_vars) for (level in unique(as.character(d[[v]]))) {
        rawX <- cbind(rawX,as.numeric(as.character(d[[v]])==level))
        colnames(rawX)[ncol(rawX)] <- paste0("raw:",v,"=",level)
    }
    allX <- cbind(auditX,rawX)
    if (ncol(allX)) {
        bal <- as.data.frame(t(vapply(seq_len(ncol(allX)),function(j) balance_one(allX[,j]),numeric(6))))
        # vapply with unnamed template can discard names; supply explicitly.
        names(bal) <- c("reference_before","comparison_before","reference_after",
                        "comparison_after","smd_before","smd")
        bal <- data.frame(term=colnames(allX),fitted_term=seq_len(ncol(allX))<=ncol(auditX),bal)
        bal$abs_smd <- abs(bal$smd)
        if (any(bal$abs_smd[bal$fitted_term]>1e-6 | !is.finite(bal$abs_smd[bal$fitted_term])))
            stop("Overlap weights failed the fitted-design balance check.",call.=FALSE)
        balance_ok <- all(is.finite(bal$abs_smd) & bal$abs_smd<=.1)
    } else {
        bal <- data.frame(term=character(),fitted_term=logical(),reference_before=numeric(),
            comparison_before=numeric(),reference_after=numeric(),comparison_after=numeric(),
            smd_before=numeric(),smd=numeric(),abs_smd=numeric())
        balance_ok <- TRUE
    }
    # Cross exact categories with pooled, count-weighted quartile bins.
    # This descriptive screen never changes the fitted target or its weights.
    joint <- mdc_joint_support(d,continuous,key[keep],nn,gg,ow)
    effective <- function(a) {
        i <- which(gg==a)
        if (is.null(ii)) {
            ss <- sum(ow[i]^2/nn[i])
            mx <- max(ow[i]/nn[i])
        } else {
            unit <- as.vector(rowsum(ow[i],ii[i],reorder=FALSE))
            ss <- sum(unit^2)
            mx <- max(unit)
        }
        c(ess=1/ss,max_unit_weight=mx)
    }
    ea <- effective(1L)
    eb <- effective(2L)
    w <- numeric(length(g))
    w[keep] <- ow
    st <- data.frame(stratum_id=seq_along(lev),
        n_reference=vapply(seq_along(lev),function(j) sum(n[s==j & g==1L]),numeric(1)),
        n_comparison=vapply(seq_along(lev),function(j) sum(n[s==j & g==2L]),numeric(1)),
        retained_reference=vapply(seq_along(lev),function(j) sum(n[keep & s==j & g==1L]),numeric(1)),
        retained_comparison=vapply(seq_along(lev),function(j) sum(n[keep & s==j & g==2L]),numeric(1)),
        supported=vapply(seq_along(lev),function(j) any(keep & s==j),logical(1)),
        weight_reference=vapply(seq_along(lev),function(j) sum(w[s==j & g==1L]),numeric(1)),
        weight_comparison=vapply(seq_along(lev),function(j) sum(w[s==j & g==2L]),numeric(1)))
    if (length(cat_vars)) {
        v <- data[match(lev,key),cat_vars,drop=FALSE]
        names(v) <- paste0("stratum_",names(v))
        rownames(v) <- NULL
        st <- cbind(st,v)
    }
    list(w=w,keep=keep,strata=st,diagnostics=list(
        formula=paste(deparse(adjustment_formula),collapse=" "),
        balance=bal,smd_ok=balance_ok,joint_support=joint,
        balance_ok=balance_ok && joint$overlap_mass>0,
        effective_units=data.frame(reference=unname(ea["ess"]),comparison=unname(eb["ess"]),
            max_reference_weight=unname(ea["max_unit_weight"]),max_comparison_weight=unname(eb["max_unit_weight"])),
        propensity=e,base_weights=base,
        score_range=data.frame(group=c("reference","comparison"),
            min=vapply(erange,min,numeric(1)),max=vapply(erange,max,numeric(1))),
        score_overlap=c(lower=score_lo,upper=score_hi),
        note="Outcome-blind weights; fixed-design inference. Balance of fitted terms does not establish joint distributional balance or causal identification."))
}

mdc_joint_support <- function(data,continuous,category,n,g,w) {
    key <- category
    for (name in continuous) {
        v <- data[[name]]
        # Preserve small discrete supports. Tied observations stay together.
        levels <- sort(unique(v))
        if (length(levels)<=4L) {
            bin <- match(v,levels)
        } else {
            cut <- unique(mdc_weighted_quantile(v,n,c(.25,.5,.75)))
            bin <- findInterval(v,cut,left.open=TRUE)
        }
        key <- paste(key,bin,sep="/")
    }
    masses <- rowsum(cbind(w*(g==1L),w*(g==2L)),key,reorder=FALSE)
    a <- masses[,1L]
    b <- masses[,2L]
    data.frame(cells=nrow(masses),shared_cells=sum(a>0 & b>0),
        overlap_mass=sum(pmin(a,b)),unmatched_reference=sum(a[b==0]),
        unmatched_comparison=sum(b[a==0]))
}

# The columns behind the overlap weights
mdc_balanced_columns <- function(diagnostics)
    if (!is.null(diagnostics$formula)) tryCatch(all.vars(stats::as.formula(diagnostics$formula)),error=function(e) NULL)

mdc_print_balance <- function(diagnostics) {
    if (is.null(diagnostics)) return(invisible(NULL))
    j <- diagnostics$joint_support
    # only the columns behind the weights were compared
    by <- mdc_balanced_columns(diagnostics)
    used <- if (length(by)) mdc_list(by) else "the columns used for the weights"
    mdc_say(if (isTRUE(diagnostics$smd_ok)) paste0("After weighting the groups are alike in ",used,if (length(by)!=1L) ", each taken singly",".") else
        paste0("After weighting the groups still differ in ",if (length(by)==1L) used else paste("at least one of",used),"."))
    if (!is.null(j)) {
        if (!j$shared_cells) mdc_say("No common joint category: no combination of the other columns holds isolates of both groups, so the groups are not comparable.")
        else if (j$shared_cells<j$cells) mdc_say(j$cells-j$shared_cells," of ",j$cells,
            " combinations of the other columns hold isolates of one group only.")
    }
}
