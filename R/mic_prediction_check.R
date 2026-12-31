# Capture only the coding of raw variables. Never evaluate arbitrary terms
# while constructing an aft=FALSE report.
prediction_coding <- function(x) {
    contrasts <- xlevels <- list()
    for (name in names(x)) {
        v <- x[[name]]
        if (is.factor(v) || is.character(v) || is.logical(v)) {
            lev <- levels(factor(v))
            xlevels[[name]] <- lev
            code <- if (identical(lev,levels(v))) attr(v,"contrasts")
            if (is.null(code)) code <- getOption("contrasts")[[1L+is.ordered(v)]]
            contrasts[[name]] <- code
        }
    }
    list(contrasts=contrasts,xlevels=xlevels)
}

prediction_schema <- function(report,q) {
    if (inherits(report,"mic_review")) report <- report$report
    z <- q$z
    aft <- if (inherits(report,"mic_contrast_report")) report else report$aft
    same <- inherits(aft,"mic_contrast_report") &&
        identical(q$data,aft$analysis_data) && identical(q$data$.mic_row,aft$analysis_rows) &&
        identical(z$predictors,aft$design$predictors)
    if (is.null(z$terms) && same) z$terms <- aft$design$terms
    if (!inherits(z$terms,"terms"))
        stop("Original terms unavailable on the reviewed cohort. Recreate the report.")
    tt <- z$terms
    if (!setequal(attr(tt,"term.labels"),z$predictors) ||
        any(attr(tt,"order")!=1L) || attr(tt,"intercept")!=1L || length(attr(tt,"offset")))
        stop("The prediction check requires additive untransformed predictors with an intercept and no offset.")
    if (is.null(z$contrasts) || is.null(z$xlevels)) {
        # Direct AFT reports and pre-0.4.15 extended reports.
        fit <- if (same) Filter(Negate(is.null),aft$comparison$models)
        if (length(fit)) {
            z$contrasts <- fit[[1L]]$contrasts
            z$xlevels <- fit[[1L]]$xlevels
        } else {
            coding <- prediction_coding(q$data[z$predictors])
            if (length(setdiff(names(coding$contrasts),q$group)))
                stop("Original factor coding unavailable on the reviewed cohort. Recreate the report.")
        }
    }
    z
}

# Each block has a fixed observation grid. Collapse equal intervals for fitting
# but retain their source membership to keep entire clusters together.
prediction_design_data <- function(report) {
    q <- review_inputs(report)
    d <- q$data
    pred <- q$z$predictors
    schema <- prediction_schema(report,q)
    adj <- setdiff(pred,q$group)
    g <- if (!is.null(q$distribution)) q$distribution$group_index else
        match(d[[q$group]],q$raw_levels)
    if (anyNA(g) || !setequal(g,1:2)) stop("Prediction requires the two reviewed groups.")
    X <- matrix(g-1L,ncol=1L)
    quantitative <- integer()
    if (length(adj)) {
        x <- d[adj]
        if (any(vapply(x,function(v) length(unique(v))<2L,logical(1))))
            stop("A constant adjustment column prevents prediction. Check the reviewed cohort.")
        categorical <- intersect(adj,names(schema$xlevels))
        for (v in categorical) {
            x[[v]] <- factor(x[[v]],levels=schema$xlevels[[v]],ordered=is.ordered(x[[v]]))
            if (anyNA(x[[v]]) || is.null(schema$contrasts[[v]]))
                stop("Factor levels or contrasts do not match the reviewed cohort. Recreate the report.")
        }
        code <- if (length(categorical)) schema$contrasts[categorical]
        mat <- stats::model.matrix(~.,x,contrasts.arg=code)
        quantitative <- which(attr(mat,"assign") %in% which(vapply(x,is.numeric,logical(1))))
        X <- cbind(X,mat[,-1L,drop=FALSE])
    }
    if (any(!is.finite(X))) stop("Prediction requires finite covariates.")
    quantitative_names <- colnames(X)[quantitative]
    colnames(X) <- paste0("x",seq_len(ncol(X)))
    panel <- as.character(d[[q$z$panel]])
    blocks <- unname(panel_blocks(c(as.list(d[pred]),list(panel)),nrow(d)))
    if (length(blocks)>4000L) stop("Too many distinct prediction cells.")
    first <- vapply(blocks,"[",integer(1),1L)
    labels <- lapply(d[pred],mdc_display)
    profile <- vapply(first,function(i) paste(paste(pred,vapply(labels,
         function(v) v[i],character(1)),sep="="),collapse=", "),character(1))
    grids <- lapply(panel[first],function(k) sort(unique(q$z$panels[[k]])))
    if (any(!lengths(grids))) stop("Prediction requires documented grids.")
    group <- rep(seq_along(grids),lengths(grids))
    wells <- data.frame(block=group,profile=profile[group],panel=panel[first[group]],
                         arm=g[first[group]],cut=unlist(grids,use.names=FALSE))
    b <- mdc_intervals(d$bounds,seq_len(nrow(d)))
    block <- integer(nrow(d))
    for (j in seq_along(blocks)) block[blocks[[j]]] <- j
    key <- data.frame(block=block,left=b$left,right=b$right)
    use <- order(block,b$right,b$left)
    use <- use[!duplicated(key[use,])]
    # Row IDs are mapped by exact numeric comparisons, not formatted decimals.
    pos <- integer(nrow(d))
    for (i in seq_along(use)) {
        j <- use[i]
        pos[block==block[j] & b$left==b$left[j] & b$right==b$right[j]] <- i
    }
    counts <- function(x) as.vector(rowsum(x,pos,reorder=TRUE))
    freq <- counts(q$n)
    design <- X[use,,drop=FALSE]
    data <- as.data.frame(design)
    data$bounds <- d$bounds[use,,drop=FALSE]
    Z <- X[first[group],,drop=FALSE]
    keys <- cbind(key[use,],count=freq)
    idx <- split(seq_along(use),keys$block)
    observations <- lapply(seq_along(grids),function(j) {
        i <- idx[[j]]
        upper <- outer(keys$right[i],grids[[j]],"<=")
        lower <- outer(keys$left[i],grids[[j]],">=")
        list(le=upper,known=upper|lower)
    })
    w <- if (is.null(q$distribution)) q$n/ave_count(q$n,g) else q$distribution$row_weights
    mass <- as.vector(rowsum(w,block,reorder=TRUE))
    wells$weight <- mass[group]
    # The observed standardized comparator follows the analysis weights
    # even when records within a cell have unequal membership mass.
    weights <- counts(w)
    wells$observed <- unlist(lapply(seq_along(idx),function(j)
        drop(crossprod(weights[idx[[j]]],observations[[j]]$le))/mass[j]),use.names=FALSE)
    list(wells=wells,keys=keys,data=data,Z=Z,idx=idx,obs=observations,
         grids=grids,common=Reduce(intersect,grids),pos=pos,n=q$n,counts=counts,
         cluster=if(!is.null(q$z$cluster)) d[[q$z$cluster]],cluster_name=q$z$cluster,
         design=design,quantitative=quantitative,quantitative_names=quantitative_names,
         formula=stats::reformulate(colnames(design),"bounds"))
}

ave_count <- function(n,g) as.vector(rowsum(n,g,reorder=TRUE))[g]

# Draw a balanced, random allocation conditional on block sizes. The counts
# are hypergeometric, exactly as if expanded records had been shuffled.
prediction_splits <- function(z,folds,repeats,seed,splits) {
    n <- z$keys$count
    if (!is.null(splits)) {
        if (!is.null(z$cluster)) stop("Fixed frequency splits cannot identify shared clusters.")
        if (!is.matrix(splits) || !is.numeric(splits) ||
            !all(dim(splits)==c(length(n),folds*repeats)) ||
            any(!is.finite(splits) | splits<0 | splits!=floor(splits)))
            stop("Supply nonnegative integer test counts by category and fold.")
        for (r in seq_len(repeats)) if (any(rowSums(splits[,(r-1)*folds+seq_len(folds),drop=FALSE])!=n))
            stop("Each repeat must hold out every record exactly once.")
        return(splits)
    }
    if (!is.null(seed)) {
        had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
        if (had) previous <- get(".Random.seed",envir=.GlobalEnv)
        on.exit(if (had) assign(".Random.seed",previous,envir=.GlobalEnv)
                else rm(".Random.seed",envir=.GlobalEnv))
        set.seed(seed)
    }
    out <- matrix(0,length(n),folds*repeats)
    for (r in seq_len(repeats)) {
        cols <- (r-1L)*folds+seq_len(folds)
        if (!is.null(z$cluster)) {
            id <- match(z$cluster,unique(z$cluster))
            if (max(id)<folds) stop("Fewer clusters than folds.")
            k <- (sample.int(max(id))-1L)%%folds+1L
            for (j in seq_len(folds)) out[,cols[j]] <- z$counts(z$n*(k[id]==j))
        } else for (rows in z$idx) {
            left <- n[rows]
            size <- sum(left)
            k <- sample.int(folds)
            target <- floor(size/folds)+as.numeric(k<=size%%folds)
            for (j in seq_len(folds-1L)) {
                if (!target[j]) next
                remaining <- sum(left)
                for (i in seq_along(rows)) {
                    draw <- stats::rhyper(1,left[i],remaining-left[i],target[j])
                    out[rows[i],cols[j]] <- draw
                    remaining <- remaining-left[i]
                    left[i] <- left[i]-draw
                    target[j] <- target[j]-draw
                    if (!target[j]) break
                }
            }
            out[rows,cols[folds]] <- left
        }
    }
    out
}

prediction_observed <- function(z,n) {
    lapply(seq_along(z$idx),function(j) {
        k <- z$idx[[j]]
        y <- z$obs[[j]]
        cbind(le=drop(crossprod(n[k],y$le)),known=drop(crossprod(n[k],y$known)),
              total=sum(n[k]))
    })
}

# A target must have at least one other profile in the same arm on
# the identical named panel. Never impute unobserved wells from other grids.
prediction_pools <- function(z) {
    if (!is.null(z$cluster)) stop("Smoothing is disabled for clustered data.")
    w <- z$wells
    keys <- paste(w$arm,match(w$panel,unique(w$panel)),match(w$cut,unique(w$cut)),sep="/")
    pool <- match(keys,unique(keys))
    if (any(tabulate(pool)<2L))
        stop("Smoothing requires another training profile in every group on the same panel and grid.")
    list(pool=pool,k=lengths(z$grids)[w$block])
}

# Exact inner leave-one-record-out minimizer of the average native-grid
# Brier score. Removing a record from a profile leaves its target unchanged.
prediction_smooth_counts <- function(le,n,pool,k,loo) {
    if (any(n<=0)) stop("A smoothing cell has no training observations.")
    other <- function(x) as.vector(rowsum(x,pool,reorder=TRUE))[pool]-x
    target <- other(le)/other(n)
    if (any(!is.finite(target))) stop("A smoothing target lacks training support.")
    if (loo) {
        if (any(n<2)) stop("Leave-one-out smoothing needs two training records per cell.")
        hit <- (le-1)/(n-1)
        miss <- le/(n-1)
        linear <- sum((le*(1-hit)*(target-hit)-(n-le)*miss*(target-miss))/k)
        quadratic <- sum((le*(target-hit)^2+(n-le)*(target-miss)^2)/k)
        lambda <- if (quadratic>0) min(1,max(0,linear/quadratic)) else 0
    } else lambda <- 10/(n+10)
    list(cdf=(1-lambda)*(le/n)+lambda*target,lambda=lambda)
}

# The training objective uses original intervals. Squared CDF errors are
# calculated only at cutpoints whose binary outcomes are observed.
prediction_fit <- function(z,train,model,setup,pools=NULL) {
    if (model %in% c("empirical","shrink10","shrinkLOO")) {
        a <- do.call(rbind,prediction_observed(z,train))
        if (any(a[,"known"]!=a[,"total"])) stop("Some within-cell frequencies are only partially observed.")
        if (model!="empirical")
            return(prediction_smooth_counts(a[,"le"],a[,"total"],pools$pool,pools$k,model=="shrinkLOO"))
        return(list(cdf=a[,"le"]/a[,"total"]))
    }
    if (model %in% c("PO","PO-G")) {
        if (inherits(setup,"error")) stop(conditionMessage(setup))
        return(ordinal_fit(setup$shapes[[model]],train))
    }
    d <- z$data
    d$frequency <- train
    fit <- fit_micsurv(z$formula,d,dist=model,count="frequency")
    t <- (log(z$wells$cut)-drop(cbind(1,z$Z)%*%stats::coef(fit)))/fit$scale
    list(cdf=switch(model,loglogistic=stats::plogis(t),lognormal=stats::pnorm(t),
                    weibull=-expm1(-exp(t))))
}

mic_prediction_check <- function(report,folds=5L,repeats=10L,seed=1L,splits=NULL,smoothing=FALSE) {
    if (!is.logical(smoothing) || length(smoothing)!=1L || is.na(smoothing))
        stop("smoothing must be TRUE or FALSE.")
    if (!is_count(folds) || folds<2 || !is_count(repeats) || repeats<1 ||
        (!is.null(seed) && !is_count(seed))) stop("Check folds, repeats and seed.")
    z <- prediction_design_data(report)
    n <- z$keys$count
    if (length(n)*folds*repeats>1e7) stop("The requested fold matrix is too large.")
    shapes <- lapply(c(FALSE,TRUE),function(separate) ordinal_rows(z$keys,z$design,
                                            z$wells$cut,z$Z,separate))
    names(shapes) <- c("PO","PO-G")
    why <- ""
    cv <- tryCatch(prediction_splits(z,folds,repeats,seed,splits),error=identity)
    if (inherits(cv,"error")) {
        if (!is.null(splits)) stop(conditionMessage(cv))
        why <- conditionMessage(cv)
    } else if (any(colSums(cv)==0) ||
               any(vapply(z$idx,function(i) any(colSums(cv[i,,drop=FALSE])==sum(n[i])),logical(1))))
        why <- "An empty fold or a held-out cell without training support prevents paired evaluation."
    if (nzchar(why)) cv <- matrix(0,length(n),0L)
    full <- do.call(rbind,prediction_observed(z,n))
    cuts <- z$wells$cut
    if (any(full[,"known"]!=full[,"total"])) {
        why <- "An original interval spans tested wells. Full model fits retained without a validation ranking."
        cv <- matrix(0,length(n),0L)
    }
    base <- c("loglogistic","lognormal","weibull","PO","PO-G","empirical")
    ans <- prediction_scores(z,cv,folds,base,shapes,full,why,keep=smoothing)
    ans$categories <- z$keys
    ans$splits <- cv
    ans$folds <- folds
    ans$repeats <- repeats
    ans["seed"] <- list(seed)
    ans$clustered <- !is.null(z$cluster)
    ans$cluster <- z$cluster_name
    ans$note <- "Brier loss measures predictions of recorded categories within represented cells. It does not validate latent medians."
    if (smoothing) {
        pools <- tryCatch(prediction_pools(z),error=identity)
        ans$smoothing <- if (inherits(pools,"error"))
            list(unavailable=conditionMessage(pools),summary=data.frame(),failures=data.frame())
        else prediction_scores(z,cv,folds,c("shrink10","shrinkLOO"),NULL,full,why,pools,keep=TRUE)
    }
    structure(ans,class=c("mic_prediction_check","list"))
}

prediction_names <- c(loglogistic="log-logistic curve",lognormal="log-normal curve",weibull="Weibull curve",
    PO="proportional-odds model","PO-G"="proportional-odds model by group",empirical="counted percentages",
    shrink10="counted percentages, mixed with other plates or subgroups (fixed weight)",
    shrinkLOO="counted percentages, mixed with other plates or subgroups (fitted weight)")

# How far is every method behind the best one, and is it behind in every repeat?
# Less than 1% of the error, or a change of order between repeats, is no clear
# difference: the repeats reuse the same isolates, so no test is possible.
prediction_ranking <- function(x) {
    s <- x$summary[x$summary$target=="native",,drop=FALSE]
    it <- x$iterations[x$iterations$target=="native",,drop=FALSE]
    s <- s[order(s$brier),,drop=FALSE]
    best <- it[it$model==s$model[1L],]
    # No percentage of an error of zero; differences of rounding are none
    more <- s$brier-s$brier[1L]
    s$behind <- ifelse(more<=1e-8,0,if (s$brier[1L]>1e-8) 100*more/s$brier[1L] else Inf)
    s$worse <- vapply(s$model,function(m) {
        v <- it[it$model==m,]
        sum(v$brier>best$brier[match(v$iteration,best$iteration)]+1e-12)
    },integer(1))
    s$clear <- s$behind>=1 & s$worse==length(unique(it$iteration))
    s$shared <- x$summary$brier[match(paste(s$model,"shared"),paste(x$summary$model,x$summary$target))]
    s
}

print.mic_prediction_check <- function(x, ...) {
    failed <- x$failures[x$failures$fold>0,,drop=FALSE]
    called <- function(m) unname(prediction_names[m])
    if (!nrow(x$summary)) {
        pw_say("No method can be named as better: predictions for isolates left out were not possible. ",x$unavailable)
        return(invisible(x))
    }
    s <- prediction_ranking(x)
    k <- length(unique(x$iterations$iteration))
    top <- s[!s$clear,,drop=FALSE]
    rest <- s[s$clear,,drop=FALSE]
    if (!nrow(rest)) {
        pw_say(if (nrow(s)==1L) paste0("Only one method could be checked: ",called(s$model),".") else
            paste("All",nrow(s),"methods predicted the MICs of isolates left out about equally well: no method is clearly better."))
    } else {
        by <- unique(pw_percent(range(rest$behind)))
        pw_say(first_capital(pw_list(paste("the",called(top$model))))," predicted the MICs of isolates left out best",
            if (nrow(top)>1L) ", without a clear difference between them",". ",first_capital(pw_list(paste("the",called(rest$model)))),
            if (nrow(rest)==1L) " was" else " were"," worse",if (k>1L) paste(" in each of the",k,"repeats"),
            if (all(is.finite(rest$behind))) paste0(", with an error larger by ",paste(by,collapse=" to ")),".")
        curves <- c("loglogistic","lognormal","weibull")
        if ("empirical" %in% top$model && all(intersect(curves,s$model) %in% rest$model) && any(curves %in% rest$model))
            pw_say("Counting isolates therefore predicts these MICs better than any of the curves.")
    }
    pw_say(if (k>1L) "The repeats divide the same isolates in other ways, so this describes these isolates and is not a test of the difference."
        else "With one repeat the order can change by the way the isolates were divided; it is not a test of the difference.")
    # [[ ]] because $ would take "clustered" if no column was named
    farm <- x[["cluster"]]
    if (!is.null(farm)) pw_say("Isolates with the same ",farm," were left out together.")
    cat("\n")
    tab <- data.frame(method=called(s$model),error=sprintf("%.4f",s$brier),
                      more=ifelse(seq_len(nrow(s))==1L,"best",ifelse(is.finite(s$behind),paste0("+",pw_percent(s$behind)),"larger")))
    names(tab)[2:3] <- c("error","against best")
    if (k>1L) tab[["worse in"]] <- paste(s$worse,"of",k)
    if (any(is.finite(s$shared)) && any(abs(s$shared-s$brier)>1e-12))
        tab[["error, shared"]] <- ifelse(is.na(s$shared),"-",sprintf("%.4f",s$shared))
    pw_table(tab,...)
    pw_say("Error: for each isolate left out and each concentration of its plate, the squared difference between the ",
        "predicted probability of an MIC at or below it and what was found (1 or 0), averaged. 0 is perfect. Counted percentages: ",
        "those of the other isolates of the same group on the same plate, without a curve.",
        if (!is.null(tab[["error, shared"]])) " Error, shared: only at the concentrations that all plates have.",
        if (k>1L) " Worse in: repeats in which the method was behind the best one.")
    if (nrow(failed)) pw_say("Left out of the comparison because the calculation failed: ",pw_list(called(unique(failed$model))),".")
    more <- x$smoothing
    if (!is.null(more)) {
        if (length(more$summary) && nrow(more$summary)) {
            v <- more$summary[more$summary$target=="native",,drop=FALSE]
            pw_say("Also tried: ",paste0(called(v$model),", error ",sprintf("%.4f",v$brier),collapse="; "),".")
        } else pw_say("Counted percentages mixed with other plates or subgroups were not possible. ",more$unavailable)
    }
    invisible(x)
}

prediction_scores <- function(z,cv,folds,models,shapes,full,why,pools=NULL,keep=FALSE) {
    n <- z$keys$count
    cuts <- z$wells$cut
    k <- lengths(z$grids)[z$wells$block]
    shared <- cuts %in% z$common
    error <- score <- calibration <- fits <- list()
    held <- diagnostics <- transforms <- weights <- list()
    for (f in 0:ncol(cv)) {
        hold <- if (f) cv[,f] else n
        train <- if (f) n-hold else n
        obs <- if (f) do.call(rbind,prediction_observed(z,hold)) else full
        setup <- NULL
        if (!is.null(shapes)) {
            setup <- tryCatch(ordinal_training(z,train,shapes),error=identity)
            if (!inherits(setup,"error") && !is.null(setup$transform))
                transforms[[f+1L]] <- data.frame(fold=f,setup$transform)
        }
        for (m in models) {
            a <- tryCatch(prediction_fit(z,train,m,setup,pools),error=identity)
            reason <- if (inherits(a,"error")) conditionMessage(a) else
                if (length(a$cdf)!=length(cuts) || any(!is.finite(a$cdf) | a$cdf<0 | a$cdf>1) ||
                    any(diff(a$cdf)[diff(z$wells$block)==0] < -1e-10))
                    "Invalid predicted probabilities." else ""
            if (m %in% c("PO","PO-G"))
                diagnostics[[length(diagnostics)+1L]] <- data.frame(fold=f,model=m,
                    rank=if (inherits(setup,"error")) NA_integer_ else setup$rank,
                    gradient=if (nzchar(reason)) NA_real_ else a$gradient,
                    boundary=if (nzchar(reason)) NA else a$boundary,
                    gaps_at_floor=if (nzchar(reason)) NA_integer_ else a$gaps_at_floor,
                    other_limits=if (nzchar(reason)) NA_integer_ else a$other_limits,
                    optimizer_code=if (nzchar(reason)) NA_integer_ else a$optimizer_code,
                    status=if (nzchar(reason)) "failed" else if (a$boundary) "boundary" else "ok",
                    reason=reason)
            if (nzchar(reason)) {
                error[[length(error)+1L]] <- data.frame(fold=f,model=m,reason=reason)
                next
            }
            if (!is.null(a$lambda)) {
                first <- !duplicated(z$wells$block)
                weights[[length(weights)+1L]] <- data.frame(fold=f,model=m,block=z$wells$block[first],
                    lambda=if (length(a$lambda)==1L) a$lambda else a$lambda[first])
            }
            y <- obs[,"le"]; size <- obs[,"total"]
            if (!f) {
                fits[[m]] <- data.frame(model=m,nll=if(is.null(a$nll)) NA_real_ else a$nll,
                    gradient=if(is.null(a$gradient)) NA_real_ else a$gradient,
                    boundary=if(is.null(a$boundary)) NA else a$boundary)
                calibration[[m]] <- data.frame(z$wells,model=m,n=size,le=y,possible=y+size-obs[,"known"],
                                             predicted=a$cdf)
            } else {
                if (keep) held[[length(held)+1L]] <- data.frame(fold=f,model=m,block=z$wells$block,
                    cut=cuts,n=size,le=y,predicted=a$cdf)
                loss <- y*(1-a$cdf)^2+(size-y)*a$cdf^2
                score[[length(score)+1L]] <- data.frame(model=m,iteration=ceiling(f/folds),
                    fold=f,cut=cuts,n=size,loss=loss,record_loss=loss/k,record_n=size/k,shared=shared)
            }
        }
    }
    errors <- if(length(error)) do.call(rbind,error) else data.frame(fold=integer(),model=character(),reason=character())
    scores <- do.call(rbind,score)
    summary <- per_cut <- iterations <- data.frame()
    if (length(score)) {
        valid <- setdiff(models,errors$model[errors$fold>0])
        scores <- scores[scores$model %in% valid,,drop=FALSE]
        if (nrow(scores)) {
            per_cut <- stats::aggregate(cbind(loss,n)~model+cut,scores,sum)
            per_cut$brier <- per_cut$loss/per_cut$n
            iter <- function(d,target) {
                v <- if (target=="native") stats::aggregate(cbind(record_loss,record_n)~model+iteration,d,sum)
                     else stats::aggregate(cbind(loss,n)~model+iteration,d,sum)
                data.frame(model=v$model,iteration=v$iteration,target=target,brier=v[[3]]/v[[4]])
            }
            iterations <- iter(scores,"native")
            if (length(z$common)) iterations <- rbind(iterations,iter(scores[scores$shared,],"shared"))
            summary <- stats::aggregate(brier~model+target,iterations,mean)
        }
    }
    if (!nrow(summary) && !nzchar(why)) why <- "No method completed all folds."
    cal <- do.call(rbind,calibration)
    ans <- list(summary=summary,by_threshold=per_cut,iterations=iterations,calibration=cal,
        contrasts=prediction_contrasts(cal,z$common),fits=do.call(rbind,fits),
        unavailable=why,failures=errors)
    if (!is.null(shapes)) {
        ans$fold_diagnostics <- do.call(rbind,diagnostics)
        ans$scaling <- if (length(transforms)) do.call(rbind,transforms) else data.frame()
    } else ans$weights <- if (length(weights)) do.call(rbind,weights) else data.frame()
    if (keep) ans$held_out <- if (length(held)) do.call(rbind,held) else data.frame()
    ans
}

prediction_contrasts <- function(cal,common) {
    if (!length(common) || is.null(cal) || !nrow(cal)) return(data.frame())
    z <- cal[cal$cut %in% common,,drop=FALSE]
    w <- ifelse(z$arm==1L,z$weight,-z$weight)
    z$predicted <- w*z$predicted
    z$observed <- w*z$observed
    z$uncertain <- as.integer(z$possible!=z$le)
    x <- stats::aggregate(cbind(predicted,observed,uncertain)~model+cut,z,sum)
    x$observed[x$uncertain>0] <- NA_real_
    x
}
