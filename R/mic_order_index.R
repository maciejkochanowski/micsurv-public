# Weighted proportion of ordered pairs in which the first endpoint is
# <= the second endpoint. Sorting avoids allocating an nA by nB matrix.
# Ties count here because the lower endpoint of every MIC interval is open.
ordered_endpoint_pairs <- function(upper, lower, w_upper, w_lower) {
    o <- order(upper)
    mass <- c(0, cumsum(w_upper[o]))
    sum(w_lower * mass[1L + findInterval(lower, upper[o])])
}

# Use within-stratum pairs and the exact documented common grid. Wide
# readings crossing a shared well have no unique ordinal category.
order_stratum <- function(b, n, arm, i, grid) {
    category <- findInterval(b$left[i], grid)
    if (any(category != findInterval(b$right[i], grid, left.open=TRUE)))
        stop("A reading crosses a shared well. Report interval bounds instead.",call.=FALSE)
    a <- which(arm[i]==1L)
    z <- which(arm[i]==2L)
    if (!length(a) || !length(z))
        stop("Both groups must occur in every retained stratum.",call.=FALSE)
    na <- sum(n[i[a]])
    nz <- sum(n[i[z]])
    wa <- n[i[a]]/na
    wz <- n[i[z]]/nz
    # Distinct integer ranks differ by at least one. Retain the original
    # MIC intervals separately for the latent comparison.
    win <- ordered_endpoint_pairs(category[a]+1,category[z],wa,wz)
    loss <- ordered_endpoint_pairs(category[z]+1,category[a],wz,wa)
    certain <- ordered_endpoint_pairs(b$right[i[a]],b$left[i[z]],wa,wz)
    reverse <- ordered_endpoint_pairs(b$right[i[z]],b$left[i[a]],wz,wa)
    clamp <- function(v) max(0,min(1,v))
    data.frame(n_reference=na,n_comparison=nz,wells=length(grid),
        win=clamp(win),tie=clamp(1-win-loss),loss=clamp(loss),
        index=clamp((1+win-loss)/2),latent_lower=clamp(certain),
        # For a fully determined order, two rounded probabilities can
        # sum to just above one. Keep the limits in their logical order.
        latent_upper=max(clamp(certain),clamp(1-reverse)))
}

mic_order_index <- function(report, conf.level=.95, inference=c("hoeffding","pinelis")) {
    check_conf_level(conf.level)
    inference <- match.arg(inference)
    q <- review_inputs(report)
    if (!is.null(q$z$cluster))
        stop("The order index requires independent readings. Retain clustered contrasts.",call.=FALSE)
    d <- q$data
    n <- q$n
    x <- q$distribution
    if (!is.null(x)) {
        if (!identical(x$adjustment,"strata") || !identical(x$weighting,"isolate"))
            stop("Use exact adjustment strata and independent isolate weights.",call.=FALSE)
        arm <- x$group_index
        adjust <- q$z$strata
        standardize <- x$standardize
    } else {
        arm <- match(d[[q$group]],q$raw_levels)
        adjust <- setdiff(q$z$predictors,q$group)
        standardize <- "pooled"
    }
    if (!length(arm) || length(arm)!=nrow(d) || anyNA(arm) || !setequal(arm,1:2))
        stop("Use only the two observed groups in profile order.",call.=FALSE)
    if (any(n<=0) || !identical(attr(d$bounds,"scale"),"raw"))
        stop("Require positive frequencies and raw MIC bounds.",call.=FALSE)
    b <- mdc_intervals(d$bounds,seq_len(nrow(d)))
    panel <- as.character(d[[q$z$panel]])
    if (length(panel)!=nrow(d) || any(!panel %in% names(q$z$panels)))
        stop("Every reading needs a documented panel.",call.=FALSE)
    cells <- panel_blocks(as.list(d[adjust]),nrow(d))
    grids <- lapply(cells,function(i) {
        shared <- sort(Reduce(intersect,unname(q$z$panels[unique(panel[i])])))
        if (!length(shared)) stop("No shared concentration in a retained stratum.",call.=FALSE)
        shared
    })
    strata <- do.call(rbind,Map(function(i,g) order_stratum(b,n,arm,i,g),cells,grids))
    rownames(strata) <- NULL
    mass <- if (standardize=="equal") rep(1,nrow(strata)) else
        strata$n_reference+strata$n_comparison
    strata$weight <- mass/sum(mass)
    if (length(adjust)) {
        covariates <- d[vapply(cells,function(i) i[1L],integer(1)),adjust,drop=FALSE]
        names(covariates) <- paste0("stratum_",adjust)
        rownames(covariates) <- NULL
        strata <- cbind(strata,covariates)
    }
    if (!is.null(x)) {
        # Verify the retained weights rather than silently changing the
        # population if the report uses a different standardization.
        for (h in seq_along(cells)) {
            i <- cells[[h]]
            totals <- c(strata$n_reference[h],strata$n_comparison[h])
            expected <- strata$weight[h]*n[i]/totals[arm[i]]
            if (!isTRUE(all.equal(unname(x$row_weights[i]),unname(expected),tolerance=1e-12)))
                stop("Stratum weights differ from the supplied report.",call.=FALSE)
        }
    }
    fields <- c("win","tie","loss","index","latent_lower","latent_upper")
    tab <- as.data.frame(lapply(strata[fields],function(u) sum(strata$weight*u)))
    # Replacing one reading changes each statistic by at most pi_h/n_gh.
    # Shared readings across pairs are never treated as independent pairs.
    V <- sum(strata$weight^2*(1/strata$n_reference+1/strata$n_comparison))
    eta <- (1-conf.level)/4
    margin <- if (inference=="pinelis") pinelis_margin(V,eta) else sqrt(-V*log(eta)/2)
    tab$low <- max(0,tab$index-margin)
    tab$high <- min(1,tab$index+margin)
    tab$CI_L <- max(0,tab$latent_lower-margin)
    tab$CI_U <- min(1,tab$latent_upper+margin)
    tab$n <- sum(n)
    tab$margin <- margin
    structure(list(table=tab,strata=strata,grids=unname(grids),groups=q$levels,
        standardize=standardize,inference=inference,conf.level=conf.level,
        tail_probability=eta,range_square_sum=V,
        # every concentration that some plate tests, to say what is not compared
        tested=sort(unique(unlist(q$z$panels[unique(panel)],use.names=FALSE)))),class="mic_order_index")
}

print.mic_order_index <- function(x,...) {
    d <- x$table
    pct <- function(v) paste0(mdc_value(100*v),"%")
    a <- x$groups[1L]
    b <- x$groups[2L]
    by <- sub("^stratum_","",grep("^stratum_",names(x$strata),value=TRUE))
    one <- mdc_each(by)
    # pairs are formed within strata only, so the sentence must not speak of every pair
    mdc_say("When every isolate from ",b," is compared with every isolate from ",a,if (nrow(x$strata)>1L) paste(" within the same",one),", the isolate from ",b," has the higher MIC in ",
        pct(d$win)," of the pairs, the lower in ",pct(d$loss)," and the same in ",pct(d$tie),".")
    mdc_say("Ordering index (higher plus half of the same): ",pct(d$index),", ",format(100*x$conf.level),"% limits ",pct(d$low)," to ",pct(d$high),". ",
        if (d$low>.5) paste0("They lie above 50%: the MICs in ",b," are higher on the whole.")
        else if (d$high<.5) paste0("They lie below 50%: the MICs in ",b," are lower on the whole.")
        else "They include 50%, the value for two groups without a difference.")
    mdc_say("One number for the whole plate can miss a change in one part of the plate, and higher and lower MICs can cancel out; ",
        "mic_cutoff_scan() tests every concentration.")
    if (nrow(x$strata)>1L) mdc_say("Each ",one,if (x$standardize=="equal") " counts the same." else " counts by its number of isolates.")
    left <- mdc_left_out(x$tested,sort(unique(unlist(x$grids))),if (nrow(x$strata)>1L) by)
    if (!is.null(left)) mdc_say(left)
    mdc_say("Every isolate counts as independent.")
    invisible(x)
}
