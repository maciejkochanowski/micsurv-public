# Simultaneous cluster bootstrap band for the standardized exceedance contrasts.
#
# Each draw resamples whole clusters with replacement and rebuilds the design
# weights from the resampled data, because the target is defined by the observed
# design. A duplicated cluster enters as a separate unit, so the resampled
# weights treat its copies as independent, exactly as the draw does.
#
# The band is studentized and simultaneous: for the 2k endpoint statistics
# (a lower and an upper endpoint per threshold) the critical value is the
# conf.level quantile of max_j |b*_j - b_j| / se_j across draws, so one
# quantile covers every threshold at once. Studentizing matters here because
# the endpoint variances differ by an order of magnitude between a threshold
# in the body of the distribution and one in its tail.
#
# A component with no resampling spread (every draw identical, as when no
# reading in either arm lies near the threshold) gets no information from the
# bootstrap. Those components fall back to the distribution-free bound, which
# needs no resampling, and the error budget is then split in half between the
# two parts. Nothing is reported as certain because the resampling could not
# see it.
mdc_cluster_band <- function(refit, groups, point, conf.level, threshold_weights,
                             fallback, n_boot, seed) {
    if (!is_count(n_boot) || n_boot < 2L)
        stop("Cluster bootstrap bands need n_boot of at least two draws.", call.=FALSE)
    G <- length(groups)
    if (G < 2L) stop("Cluster bootstrap bands need at least two clusters.", call.=FALSE)
    k <- nrow(point)
    if (!is.null(seed)) {
        if (!is_count(seed)) stop("seed must be a nonnegative integer.", call.=FALSE)
        had <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
        if (had) old <- get(".Random.seed", envir=.GlobalEnv)
        on.exit(if (had) assign(".Random.seed", old, envir=.GlobalEnv)
                else rm(".Random.seed", envir=.GlobalEnv), add=TRUE)
        set.seed(seed)
    }
    sizes <- lengths(groups)
    draws <- array(NA_real_, c(n_boot, k, 2L))
    errors <- rep(NA_character_, n_boot)
    for (i in seq_len(n_boot)) {
        pick <- sample.int(G, G, replace=TRUE)
        rows <- unlist(groups[pick], use.names=FALSE)
        label <- rep(seq_along(pick), sizes[pick])
        value <- tryCatch(refit(rows, as.character(label)), error=function(e) conditionMessage(e))
        if (is.character(value)) errors[i] <- value else draws[i,,] <- value
    }
    failed <- which(!is.na(errors))
    if (length(failed)) warning(sprintf("%d of %d cluster draws failed; see bootstrap$failures.",
                                        length(failed), n_boot), call.=FALSE)
    ok <- which(is.na(errors))
    if (length(ok) < 2L)
        stop("Fewer than two cluster draws succeeded; the band cannot be studentized.", call.=FALSE)
    draws <- draws[ok,,,drop=FALSE]
    se <- apply(draws, c(2L,3L), stats::sd)
    informative <- is.finite(se) & se > 0
    alpha <- 1-conf.level
    share <- if (all(informative)) 1 else 0.5
    critical <- NA_real_
    if (any(informative)) {
        centered <- sweep(draws, c(2L,3L), point)
        studentized <- sweep(abs(centered), c(2L,3L), ifelse(informative, se, NA_real_), "/")
        peak <- apply(studentized, 1L, function(z) max(z, na.rm=TRUE))
        if (any(!is.finite(peak))) stop("Nonfinite studentized bootstrap statistic.", call.=FALSE)
        critical <- unname(stats::quantile(peak, 1-alpha*share, type=7))
    }
    # With few clusters the resampling distribution of max|t| is itself too
    # short: in the package's own simulation, ten clusters gave 86.5 per cent
    # coverage at a nominal 95 per cent. The critical value is therefore the
    # larger of the bootstrap quantile and a Bonferroni-adjusted t(G-1)
    # quantile over the informative components, which is the same safeguard
    # the cluster jackknife uses and still leaves the band far inside the
    # distribution-free bound.
    components <- sum(informative)
    floor_t <- if (components) stats::qt(alpha * share / (2 * components), G - 1L,
                                        lower.tail = FALSE) else NA_real_
    critical_bootstrap <- critical
    if (is.finite(critical) && is.finite(floor_t)) critical <- max(critical, floor_t)
    low <- high <- numeric(k)
    source <- rep("cluster_bootstrap", k)
    for (i in seq_len(k)) {
        both <- informative[i,1L] && informative[i,2L]
        if (both) {
            low[i] <- point[i,1L]-critical*se[i,1L]
            high[i] <- point[i,2L]+critical*se[i,2L]
        } else {
            # One informative endpoint is not enough for a two-sided statement
            # about this threshold: use the bound that holds without resampling.
            limits <- fallback(i, alpha*(1-share)*threshold_weights[i]/sum(threshold_weights))
            low[i] <- limits[1L]
            high[i] <- limits[2L]
            source[i] <- "distribution_free_fallback"
        }
    }
    bad <- low > high
    low[bad] <- -1
    high[bad] <- 1
    list(table=data.frame(ci_lower=pmax(-1,low), ci_upper=pmin(1,high)),
         critical=critical, critical_bootstrap=critical_bootstrap, critical_t=floor_t,
         se_lower=se[,1L], se_upper=se[,2L], source=source,
         requested=as.integer(n_boot), successful=length(ok), n_clusters=G,
         bootstrap_share=share,
         failures=data.frame(replicate=failed, reason=errors[failed]))
}
