# The coordinate system is the original predictor values, including the inputs
# of transformations. Factor strata are matched before testing numeric support.
predictor_support <- function(training, profiles, variables) {
    one <- function(i) {
        answer <- function(status,ranges="") data.frame(predictor_support=status,
            predictor_ranges=ranges, stringsAsFactors=FALSE)
        if (!all(variables %in% names(training)) || !all(variables %in% names(profiles)))
            return(answer("unavailable"))
        train <- training[variables]
        numeric_var <- vapply(train,function(v) is_numeric_vector(v) || inherits(v,"Date"),logical(1))
        strata <- variables[!numeric_var]
        if (any(!vapply(train[strata],function(v) is.factor(v) || is.character(v) ||
                        is.logical(v),logical(1)))) return(answer("unavailable"))
        rows <- rep(TRUE,nrow(train))
        for (v in strata) rows <- rows & as.character(train[[v]]) == as.character(profiles[[v]][i])
        if (!any(rows)) return(answer("unobserved_stratum"))
        cols <- variables[numeric_var]
        if (!length(cols)) return(answer("observed"))
        observed <- do.call(cbind,lapply(train[rows,cols,drop=FALSE],as.numeric))
        target <- vapply(profiles[i,cols,drop=FALSE],as.numeric,numeric(1))
        lo <- apply(observed,2L,min)
        hi <- apply(observed,2L,max)
        show <- function(v,x) if (inherits(train[[v]],"Date"))
            as.character(as.Date(x,origin="1970-01-01")) else format(x,digits=12,trim=TRUE)
        ranges <- paste(vapply(cols,function(v)
            paste0(v," [",show(v,lo[v]),", ",show(v,hi[v]),"]"),character(1)),collapse="; ")
        if (any(target<lo | target>hi)) return(answer("extrapolation",ranges))
        delta <- sweep(observed,2L,target,"-")
        if (any(rowSums(abs(delta))==0)) return(answer("observed",ranges))
        varying <- hi>lo
        if (sum(varying)<=1L) return(answer("interpolation",ranges))
        # Membership in the joint convex hull avoids treating a marginal
        # bounding box as evidence for an unobserved predictor combination.
        delta <- unique(sweep(delta[,varying,drop=FALSE],2L,(hi-lo)[varying],"/"))
        a <- rbind(1,t(delta))
        rhs <- c(1,rep(0,ncol(delta)))
        lp <- lpSolve::lp("min",numeric(nrow(delta)),a,rep("=",length(rhs)),rhs)
        status <- if (lp$status==2L) "extrapolation" else if (lp$status==0L &&
            all(lp$solution >= -1e-9) && max(abs(a %*% lp$solution-rhs))<=1e-8)
            "interpolation" else "unresolved"
        answer(status,ranges)
    }
    do.call(rbind,lapply(seq_len(nrow(profiles)),one))
}

contrast_ranges <- function(training,profiles,variables) {
    v <- predictor_support(training,profiles,variables)
    data.frame(reference_predictor_support=v$predictor_support[1L],
        comparison_predictor_support=v$predictor_support[2L],
        reference_predictor_ranges=v$predictor_ranges[1L],
        comparison_predictor_ranges=v$predictor_ranges[2L])
}
