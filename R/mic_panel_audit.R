# Simultaneous limits for F(c). An unresolved reading counts towards the
# possible total only. Inverting the larger rectangular set is conservative.
panel_limits <- function(total, certain, possible, conf.level) {
    tail <- (1-conf.level)/(2*length(total))
    lo <- numeric(length(total))
    hi <- lo + 1
    i <- certain > 0
    j <- possible < total
    lo[i] <- stats::qbeta(tail, certain[i], total[i]-certain[i]+1)
    hi[j] <- stats::qbeta(tail, possible[j]+1, total[j]-possible[j], lower.tail=FALSE)
    if (any(!is.finite(lo) | !is.finite(hi) | lo > hi))
        stop("The simultaneous binomial limits are numerically unresolved.")
    data.frame(lower=lo, upper=hi)
}

# At a tested well, F(c) >= p gives X beta + sigma Q(p) <= log2(c).
# An upper probability limit reverses the inequality. The slack objective
# remains finite even when every working family is incompatible.
panel_program <- function(X, wells, limits, family, tolerance=1e-7) {
    quant <- switch(family, loglogistic=stats::qlogis, lognormal=stats::qnorm,
                    weibull=function(p) log(-log1p(-p)))
    lo <- which(limits$lower > 0)
    hi <- which(limits$upper < 1)
    k <- c(lo, hi)
    sign <- c(rep(1, length(lo)), rep(-1, length(hi)))
    Z <- X[k,,drop=FALSE] * sign
    z <- sign * quant(c(limits$lower[lo], limits$upper[hi]))
    rhs <- sign * log2(wells[k])
    coef <- numeric(ncol(X))
    status <- "not_excluded"
    relaxation <- dual <- 0
    weight <- numeric(length(k))
    scale <- 0
    if (length(k)) {
        # lpSolve uses nonnegative variables. Split each location coefficient.
        mat <- cbind(Z, -Z, z, rep(-1,length(z)))
        obj <- c(rep(0, ncol(mat)-1L), 1)
        fit <- lpSolve::lp("min", obj, mat, rep("<=", nrow(mat)), rhs)
        if (fit$status != 0L) stop("Unresolved primal panel program for ",family)
        a <- seq_len(ncol(X))
        coef <- fit$solution[a] - fit$solution[a+ncol(X)]
        scale <- fit$solution[2L*ncol(X)+1L]
        relaxation <- fit$objval
        residual <- drop(Z %*% coef) + z*scale - rhs - relaxation
        if (!all(is.finite(residual)) || max(residual)>tolerance ||
            scale < -tolerance || relaxation < -tolerance)
            stop("Unverified panel solution for ", family)
        if (relaxation > tolerance) {
            # A positive dual value proves no parameters meet all constraints.
            # Sum w <= 1 normalizes the certificate in log2 concentration units.
            dual_fit <- lpSolve::lp("max", -rhs, rbind(t(Z), z, rep(1,length(z))),
                c(rep("=",ncol(X)),">=","<="), c(rep(0,ncol(X)),0,1))
            if (dual_fit$status != 0L) stop("Unresolved dual panel program for ",family)
            weight <- dual_fit$solution
            dual <- -sum(rhs*weight)
            if (min(weight) < -tolerance || sum(weight)>1+tolerance ||
                max(abs(crossprod(weight,Z)))>tolerance || sum(weight*z) < -tolerance ||
                abs(dual-relaxation)>tolerance || dual<=tolerance)
                stop("Unverified exclusion certificate for ", family)
            status <- "excluded"
        }
    }
    proof <- data.frame(well_id=k, side=ifelse(sign==1,"lower","upper"),
                        weight=weight, rhs=rhs, scale_coef=z)
    list(result=data.frame(family=family, status=status, slack_log2=max(0,relaxation),
         dual_log2=dual), certificate=proof[weight>0,,drop=FALSE],
         solution=c(stats::setNames(coef,colnames(X)),scale=scale))
}

panel_families <- function(X, wells, total, certain, possible, conf.level) {
    limits <- panel_limits(total, certain, possible, conf.level)
    families <- c("loglogistic","lognormal","weibull")
    lp <- lapply(families, function(f) panel_program(X,wells,limits,f))
    names(lp) <- families
    result <- do.call(rbind, unname(lapply(lp, "[[", "result")))
    list(summary=result, limits=limits, certificate=lapply(lp, "[[", "certificate"),
         solution=lapply(lp, "[[", "solution"))
}

mic_panel_audit <- function(report, conf.level=.95, decompose=FALSE, rao=FALSE, seed=1L) {
    if (!is.logical(rao) || length(rao)!=1L || is.na(rao))
        stop("rao must be TRUE or FALSE.")
    if (rao && !is.null(seed) && !is_count(seed))
        stop("Supply a nonnegative integer seed or NULL.")
    if (!is.logical(decompose) || length(decompose)!=1L || is.na(decompose))
        stop("decompose must be TRUE or FALSE.")
    check_conf_level(conf.level)
    q <- panel_inputs(report)
    if (!is.null(q$z$cluster))
        stop("Binomial panel checks require independent observations. Use mic_shift_bounds for clusters.")
    tt <- stats::delete.response(q$z$terms)
    if (length(attr(tt,"offset")) || !identical(attr(tt,"intercept"),1L) ||
        !setequal(attr(tt,"term.labels"),q$z$predictors))
        stop("Use an additive model with an intercept and untransformed predictors.")
    X <- stats::model.matrix(tt, data=q$data)
    if (nrow(X)!=nrow(q$data) || any(!is.finite(X)))
        stop("Expected a complete fixed design.")
    # Center and scale nonconstant columns to stabilize the programs.
    if (ncol(X)>1L) {
        other <- X[,-1,drop=FALSE]
        other <- sweep(other,2L,colMeans(other),"-")
        mult <- apply(abs(other),2L,max)
        mult[mult==0] <- 1
        X[,-1] <- sweep(other,2L,mult,"/")
    }
    groups <- panel_blocks(c(as.list(q$data[q$z$predictors]), list(q$id)), nrow(X))
    block <- lapply(groups, function(i) {
        first <- i[1L]
        t <- q$grids[[q$id[first]]]
        freq <- q$w[i]
        n_le <- vapply(t, function(c) sum(freq[q$b$right[i] <= c]), numeric(1))
        n_possible <- vapply(t, function(c) sum(freq[q$b$left[i] < c]), numeric(1))
        data.frame(index=first,panel=q$id[first], concentration=t, n=sum(freq),
                   certain=n_le, possible=n_possible)
    })
    cells <- do.call(rbind, unname(block))
    if (decompose) {
        terms_id <- attr(X,"assign")
        if (length(q$z$different)!=1L) stop("Decomposition requires one comparison variable.")
        g <- q$data[[q$z$different]][cells$index]
        arm <- match(g,unique(g))
    }
    X <- X[cells$index,,drop=FALSE]
    res <- panel_families(X, cells$concentration, cells$n, cells$certain,
                          cells$possible, conf.level)
    cells$profile <- vapply(cells$index, function(i)
        paste(paste(q$z$predictors, unlist(lapply(q$data[q$z$predictors],
            function(x) as.character(x[i]))), sep="="),collapse=", "), character(1))
    cells$well_id <- seq_len(nrow(cells))
    cells$index <- NULL
    res$wells <- cbind(cells, res$limits)
    res$limits <- NULL
    res$design <- X
    res$conf.level <- conf.level
    res$adjusted_for <- setdiff(q$z$predictors,q$z$different)
    res$source_rows <- lapply(groups, function(i) q$data$.mic_row[i])
    names(res$source_rows) <- NULL
    res$wells$block <- rep(seq_along(groups), vapply(block, nrow, integer(1)))
    if (decompose) res$diagnostics <- panel_decompose(res,arm,terms_id)
    if (rao) res$rao <- panel_rao(q,report$comparison$profiles,seed)
    structure(res, class="mic_panel_audit")
}

print.mic_panel_audit <- function(x, ...) {
    s <- x$summary
    curve <- vapply(s$family,pw_curve,character(1),USE.NAMES=FALSE)
    short <- function(i) pw_list(sub(" curve$","",curve[i]))
    out <- s$status=="excluded"
    level <- paste0(format(100*x$conf.level),"%")
    if (any(out)) {
        miss <- unique(sprintf("%.2f",range(s$slack_log2[out])))
        pw_say(if (all(out)) paste("None of the",nrow(s),"curves used by the package fits the MICs") else
            paste0("The MICs rule out ",sum(out)," of the ",nrow(s)," curves used by the package (",short(out),")"),
            ": even with the ",level," limits of the counted percentages, ",if (sum(out)==1L) "it misses" else "they miss",
            " them by at least ",paste(miss,collapse=" to ")," twofold dilutions.")
    } else pw_say("The MICs do not rule out any of the ",nrow(s)," curves used by the package (",short(!out),
                  "). This does not show that one of them is right.")
    w <- x$wells
    first <- !duplicated(w$block)
    last <- !duplicated(w$block,fromLast=TRUE)
    outside <- 100*(sum(w$certain[first])+sum(w$n[last]-w$possible[last]))/sum(w$n[first])
    if (outside>50 && !all(out)) pw_say("Note: ",pw_percent(outside)," of the isolates have an MIC outside the tested range of their plate, ",
        "so the MICs say little about the shape of a curve.")
    cat("\n")
    tab <- data.frame(curve=curve,result=ifelse(out,"does not fit","not ruled out"),
                      misfit=ifelse(out,sprintf("%.2f",s$slack_log2),"-"))
    names(tab)[3L] <- "misses by at least"
    pw_table(tab,...)
    more <- x$adjusted_for
    pw_say("Each curve is tried with one position per group",if (length(more)) paste0(", the same difference between the groups in every ",
        pw_list(more),",")," and the same spread in all groups. Misses in twofold dilutions.")
    if (!is.null(x$diagnostics)) {
        a <- x$diagnostics$advice
        for (i in seq_len(nrow(a))) pw_say(first_capital(pw_curve(a$family[i])),": ",audit_advice(a$interpretation[i]))
    }
    if (!is.null(x$rao)) {
        r <- x$rao
        if (r$status=="available")
            pw_say("Additional test of the log-logistic curve (Rao score and deviance): p = ",format(signif(r$p.value,2)),", ",
                if (r$alert) "a sign of misfit" else "no sign of misfit"," (",r$B," simulated tables, cutoff ",r$cutoff,
                "). The test does not name a cause and does not change the result above.")
        else pw_say("The additional Rao test was not possible: ",r$reason)
    }
    invisible(x)
}

first_capital <- function(x) paste0(toupper(substring(x,1L,1L)),substring(x,2L))

# What removes the misfit, in the words of the laboratory
audit_advice <- function(x) {
    plain <- c(
        "The base model remains possible. Compatibility does not establish fit."="not ruled out, so there is nothing to explain.",
        "Incompatibility persists inside individual cells. Inspect the distribution shape and measurement records."=
            "misses the MICs even within one group on one plate. Look at the distribution of the MICs and at the records.",
        "Numerical uncertainty prevents localization."="the calculation could not show where the misfit lies.",
        "Some relaxations could not be verified. Inspect the individual results."=
            "part of the calculation could not be verified, so the source of the misfit is open.",
        "Group scales and separate locations each remove the conflict. Several explanations remain."=
            "fits if the groups differ in spread, and also if every group on every plate has its own position. Both explanations remain.",
        "Separate group scales remove the conflict. Inspect spread by group."="fits if the groups differ in spread.",
        "Pairwise interactions remove the conflict. Inspect subgroup differences."=
            "fits if the difference between the groups is not the same in all subgroups.",
        "Separate cell locations remove the conflict. Inspect subgroup and panel structure."=
            "fits if every group on every plate has its own position. Look at the subgroups and the plates.",
        "Separate cell locations with group scales remove the conflict."=
            "fits only if every group on every plate has its own position and the groups differ in spread.",
        "Separate locations and scales within cells remove the conflict. No single cause is established."=
            "fits only if every group on every plate has its own position and spread. No single cause is shown.")
    if (x %in% names(plain)) plain[[x]] else x
}
