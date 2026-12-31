# Population-conditional CDF bands and their simultaneous quantile inversion.
# The word population refers to the conditional expectation mixture induced
# by fixed design weights, not to an unconditional superpopulation estimand.
mdc_tighten_cdf <- function(lo,hi) {
    lo <- cummax(pmax(0,pmin(1,lo)))
    hi <- rev(cummin(rev(pmax(0,pmin(1,hi)))))
    ok <- all(lo<=hi)
    if (!ok) {
        lo <- rep(0,length(lo));hi <- rep(1,length(hi))
    }
    list(lower=lo,upper=hi,status=if(ok) "ok" else "full_domain_incompatible_band")
}

mdc_invert_cdf <- function(tab,probs) {
    # Only use tested/prespecified grid concentrations, never interpolate.
    data.frame(prob=probs,
        lower=vapply(probs,function(p) max(c(0,tab$threshold[tab$cdf_upper<p])),numeric(1)),
        upper=vapply(probs,function(p) min(c(Inf,tab$threshold[tab$cdf_lower>=p])),numeric(1)))
}

mdc_population_result <- function(tab,band,labels,probs,conf.level) {
    cdf <- data.frame(threshold=tab$threshold)
    qs <- lapply(1:2,function(a) {
        pre <- c("reference","comparison")[a]
        x <- mdc_tighten_cdf(band[[paste0(pre,"_cdf_lower")]],band[[paste0(pre,"_cdf_upper")]])
        # Retain sharp sample CDF identification bounds separately from CI.
        cdf[[paste0(pre,"_sample_cdf_lower")]] <<- 1-tab[[paste0(pre,"_upper")]]
        cdf[[paste0(pre,"_sample_cdf_upper")]] <<- 1-tab[[paste0(pre,"_lower")]]
        cdf[[paste0(pre,"_cdf_lower")]] <<- x$lower
        cdf[[paste0(pre,"_cdf_upper")]] <<- x$upper
        q <- mdc_invert_cdf(data.frame(threshold=tab$threshold,cdf_lower=x$lower,cdf_upper=x$upper),probs)
        data.frame(group=labels[a],q,conf.level=conf.level,lower_open=TRUE,upper_closed=is.finite(q$upper),
            status=if (x$status!="ok") rep(x$status,nrow(q)) else
                ifelse(q$lower>0 & is.finite(q$upper),"bounded","open_limit"))
    })
    a <- qs[[1L]];z <- qs[[2L]]
    rl <- z$lower/a$upper
    ru <- z$upper/a$lower
    # Both finite limits are strict since Q > L in both arms. Compare
    # original endpoints for direction, avoiding rounded division at one.
    invalid <- !is.finite(rl) | ru<=0 | rl>=ru |
        (rl==0 & z$lower>0 & is.finite(a$upper)) |
        (is.infinite(ru) & is.finite(z$upper) & a$lower>0)
    rl[invalid] <- 0
    ru[invalid] <- Inf
    direction <- ifelse(invalid,"unresolved",ifelse(z$lower>=a$upper,"increase",
        ifelse(z$upper<=a$lower,"decrease","unresolved")))
    status <- ifelse(rl>0 & is.finite(ru),"bounded",
        ifelse(rl==0 & is.infinite(ru),"unbounded","one_sided"))
    status[invalid] <- "numeric_limit"
    ratio <- data.frame(prob=probs,ratio_lower=rl,ratio_upper=ru,conf.level=conf.level,
        status=status,lower_open=TRUE,upper_open=TRUE,direction=direction,
        log2_width=log2(ru)-log2(rl))
    list(cdf=cdf,quantiles=do.call(rbind,qs),ratios=ratio)
}

# Intersect two consequences of the same simultaneous event. This uses
# only the marginal CDF bands and their monotonicity. It is not a full
# projection over all pairs. Endpoints outside this family stay untouched.
mdc_intersect_bands <- function(ans,thresholds,log_scale) {
    tab <- ans$table
    ca <- mdc_tighten_cdf(tab$reference_cdf_lower,tab$reference_cdf_upper)
    cb <- mdc_tighten_cdf(tab$comparison_cdf_lower,tab$comparison_cdf_upper)
    orig <- function(d) d[,c("ci_lower","ci_upper"),drop=FALSE]
    int <- ans$intervals
    audit <- list(status="ok",thresholds=orig(tab),
                  intervals=if (!is.null(int)) orig(int),tightened=0L,unmatched=0L)
    fallback <- function() {
        warning("Incompatible joint CDF limits. Retaining the direct contrasts.",call.=FALSE)
        audit$status <- "incompatible_retained_direct"
        ans$intersection <- audit
        ans
    }
    if (ca$status!="ok" || cb$status!="ok") return(fallback())
    # Account for rounding in the subtractions. Avoid declaring direction
    # from a computed difference within a few ulps of zero.
    pad <- 32*.Machine$double.eps
    tab$ci_lower <- pmax(tab$ci_lower,ca$lower-cb$upper-pad)
    tab$ci_upper <- pmin(tab$ci_upper,ca$upper-cb$lower+pad)
    if (any(tab$ci_lower>tab$ci_upper)) return(fallback())
    if (!is.null(int)) {
        edges <- int[c("left","right")]
        if (log_scale) edges <- log2(edges)
        i <- match(edges$left,thresholds)
        j <- match(edges$right,thresholds)
        ok <- !is.na(i) & !is.na(j)
        audit$unmatched <- sum(!ok)
        i <- i[ok]
        j <- j[ok]
        lower <- function(x) pmax(0,x$lower[j]-x$upper[i])
        upper <- function(x) x$upper[j]-x$lower[i]
        int$ci_lower[ok] <- pmax(int$ci_lower[ok],lower(cb)-upper(ca)-pad)
        int$ci_upper[ok] <- pmin(int$ci_upper[ok],upper(cb)-lower(ca)+pad)
        if (any(int$ci_lower>int$ci_upper)) return(fallback())
        int$direction <- ifelse(int$ci_lower>0,"increase",
                            ifelse(int$ci_upper<0,"decrease","unresolved"))
    }
    changed <- function(x,y) sum(x$ci_lower>y$ci_lower | x$ci_upper<y$ci_upper)
    audit$tightened <- changed(tab,ans$table)+changed(int,ans$intervals)
    ans$table <- tab
    ans$intervals <- int
    ans$intersection <- audit
    ans
}
