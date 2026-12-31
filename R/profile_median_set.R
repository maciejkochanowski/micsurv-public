# Invert one-sided bounded-mean tests at dilution edges. Each herd contributes
# one proportion regardless of the number of primary readings it supplied.
cluster_median_bracket <- function(left, right, cluster, weights, log_threshold) {
    id <- match(cluster, unique(cluster))
    n <- length(unique(id))
    full <- c(low=0, high=Inf)
    bets <- c(.5,.8,1)
    mix <- c(.25,.25,.5)
    log_evidence <- function(proportions) {
        terms <- log(mix) + vapply(bets, function(b)
            sum(log1p(b*(2*proportions-1))), numeric(1))
        top <- max(terms)
        top + log(sum(exp(terms-top)))
    }
    if (!n || log_evidence(rep(1,n)) < log_threshold) return(full)
    totals <- as.vector(rowsum(weights,id,reorder=FALSE))
    # Search in the direction in which evidence increases.
    boundary <- function(edges, above, fallback) {
        edges <- sort(unique(edges[is.finite(edges) & edges>0]),decreasing=above)
        lo <- 1L
        hi <- length(edges)+1L
        while (lo < hi) {
            mid <- lo+(hi-lo)%/%2L
            evidence <- if (above) left>=edges[mid] else right<=edges[mid]
            proportions <- as.vector(rowsum(weights*evidence,id,reorder=FALSE))/totals
            if (log_evidence(proportions)>=log_threshold) hi <- mid else lo <- mid+1L
        }
        if (lo>length(edges)) fallback else edges[lo]
    }
    c(low=boundary(left,TRUE,0),high=boundary(right,FALSE,Inf))
}

profile_median_set <- function(data, profiles, cluster, count, level) {
    w <- frequency_counts(if (!is.null(count)) data[[count]],nrow(data))
    id <- data[[cluster]]
    selected <- lapply(1:2,function(i) {
        exact <- rep(TRUE,nrow(data))
        for (v in names(profiles)) {
            a <- data[[v]]
            b <- profiles[[v]][i]
            if (is.factor(a) || is.factor(b)) {
                a <- as.character(a)
                b <- as.character(b)
            }
            exact <- exact & !is.na(a) & a==b
        }
        which(exact & w>0)
    })
    ids <- lapply(selected,function(at) unique(id[at]))
    brackets <- lapply(selected,function(at) {
        h <- id[at]
        bracket <- cluster_median_bracket(data$bounds$left[at],data$bounds$right[at],h,w[at],
                                          log(4/(1-level)))
        c(n=sum(w[at]),clusters=length(unique(h)),bracket)
    })
    ref <- brackets[[1]]
    cmp <- brackets[[2]]
    lower <- unname(cmp["low"]/ref["high"])
    upper <- unname(cmp["high"]/ref["low"])
    finite <- lower>0 && is.finite(upper)
    status <- if (!min(ref["clusters"],cmp["clusters"])) "unobserved_profile" else if (finite) "bounded" else
        if (lower==0 && is.infinite(upper)) "uninformative" else "one_sided"
    reason <- switch(status,bounded="Both limits supported by exact-profile readings.",
        unobserved_profile="At least one covariate profile has no observations.",
        uninformative="Exact-profile clusters and dilution limits do not bound either side of the ratio.",
        one_sided="Exact-profile clusters and dilution limits bound only one side of the ratio.")
    data.frame(target="Conditional median with equal weight per independent cluster at each exact profile",
        conf.level=level,reference_n=unname(ref["n"]),comparison_n=unname(cmp["n"]),
        reference_clusters=unname(ref["clusters"]),comparison_clusters=unname(cmp["clusters"]),
        shared_clusters=length(intersect(ids[[1]],ids[[2]])),
        reference_low=unname(ref["low"]),reference_high=unname(ref["high"]),
        comparison_low=unname(cmp["low"]),comparison_high=unname(cmp["high"]),
        ratio_low=lower,ratio_high=upper,status=status,reason=reason)
}
