# Descriptive compatibility of two empirical (left, right] quantile cells.
# A common multiplier must belong to both ratio ranges. A touching endpoint
# is treated conservatively because sample quantiles jump between wells.
shift_cells <- function(q) {
    probs <- c(.5, .9)
    key <- paste(q$profile, q$prob)
    get_profile <- function(i) q[match(paste(i, probs), key), , drop = FALSE]
    a <- get_profile(1L)
    b <- get_profile(2L)
    cells <- data.frame(prob = probs, reference_left = a$turnbull_left,
        reference_right = a$turnbull_right, comparison_left = b$turnbull_left,
        comparison_right = b$turnbull_right,
        ratio_lower = b$turnbull_left / a$turnbull_right,
        ratio_upper = b$turnbull_right / a$turnbull_left)
    unavailable <- function(reason) list(cells = cells, pattern = "unassessable", reason = reason)
    if (any(c(a$n_matched, b$n_matched) == 0))
        return(unavailable("No observations match at least one requested design and offset."))
    if (any(c(a$turnbull_status, b$turnbull_status) == "not_converged"))
        return(unavailable("Turnbull iteration limit reached for an exact profile."))
    if (any(c(a$turnbull_status, b$turnbull_status) == "unresolved"))
        return(unavailable("A Turnbull quantile crossing is unresolved for an exact profile."))
    if (any(c(a$n_matched, b$n_matched) < 20) ||
        any(c(a$n_profile_clusters, b$n_profile_clusters) < 4, na.rm = TRUE))
        return(unavailable("Fewer than 20 observations or four recorded independent units in an exact profile."))
    if (any(!is.finite(c(cells$ratio_lower, cells$ratio_upper))) || any(cells$ratio_lower <= 0))
        return(unavailable("Censoring leaves an open ratio bound for MIC50 or MIC90."))
    separated <- max(cells$ratio_lower) > min(cells$ratio_upper) * (1 + 1e-10)
    list(cells = cells, pattern = if (separated) "separated" else "overlap_or_touch",
        reason = if (separated) "Empirical MIC50 and MIC90 ratio ranges are separated."
            else "Empirical MIC50 and MIC90 ratio ranges overlap or touch.")
}

# Infimum and supremum of sample-compatible quantile ratios; separate from NPMLE cells.
sample_quantile_ratios <- function(q) {
    probs <- c(.5,.9)
    key <- paste(q$profile,q$prob)
    a <- q[match(paste(1L,probs),key),,drop=FALSE]
    b <- q[match(paste(2L,probs),key),,drop=FALSE]
    data.frame(prob=probs,reference_lower=a$sample_quantile_lower,
        reference_upper=a$sample_quantile_upper,comparison_lower=b$sample_quantile_lower,
        comparison_upper=b$sample_quantile_upper,
        ratio_lower=b$sample_quantile_lower/a$sample_quantile_upper,
        ratio_upper=b$sample_quantile_upper/a$sample_quantile_lower)
}
