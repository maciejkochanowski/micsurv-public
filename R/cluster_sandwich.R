# Cluster-robust (sandwich) variance for the interval-censored AFT fit.
# The log likelihood of one reading is log(F(zu)-F(zl)) with zl=(log L-eta)/sigma
# and zu=(log U-eta)/sigma, so its scores are
#   d/d eta       = (f(zl)-f(zu))/((F(zu)-F(zl)) sigma)
#   d/d log sigma = (zl f(zl)-zu f(zu))/(F(zu)-F(zl)).
# An infinite standardized endpoint contributes zero to both: in each supported
# family the density decays faster than its argument grows, so z*f(z) tends to
# zero at both ends. This is the parameterization of survreg's covariance.
aft_score_family <- function(dist) {
    if (!is.character(dist) || length(dist) != 1L) stop("Invalid AFT family.", call. = FALSE)
    switch(dist,
        loglogistic = list(cdf = stats::plogis, pdf = stats::dlogis),
        lognormal = list(cdf = stats::pnorm, pdf = stats::dnorm),
        weibull = list(cdf = function(z) -expm1(-exp(z)), pdf = function(z) exp(z - exp(z))),
        stop("Cluster-robust scores cover the loglogistic, lognormal and weibull families.",
             call. = FALSE))
}

# Evaluate a density only at finite arguments; an infinite endpoint has none.
finite_density <- function(pdf, z) {
    value <- numeric(length(z))
    at <- is.finite(z)
    value[at] <- pdf(z[at])
    value
}

aft_scores <- function(model) {
    check_mic_model(model)
    if (length(model$scale) != 1L || !is.finite(model$scale) || model$scale <= 0)
        stop("Cluster-robust scores require one finite positive scale.", call. = FALSE)
    family <- aft_score_family(model$dist)
    x <- model$x
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- numeric(nrow(x))
    sigma <- model$scale
    bounds <- mic_intervals(model$y)
    eta <- drop(x %*% stats::coef(model)) + offset
    zl <- (log(bounds$left) - eta) / sigma
    zu <- (log(bounds$right) - eta) / sigma
    if (any(is.na(zl) | is.na(zu)) || any(zl >= zu))
        stop("Invalid MIC interval in the fitted analysis rows.", call. = FALSE)
    fl <- finite_density(family$pdf, zl)
    fu <- finite_density(family$pdf, zu)
    p <- family$cdf(zu) - family$cdf(zl)
    if (any(!is.finite(p)) || any(p <= 0))
        stop("The fitted model gives a reading zero probability; scores are undefined.", call. = FALSE)
    d_eta <- (fl - fu) / (p * sigma)
    d_logscale <- (ifelse(is.finite(zl), zl, 0) * fl - ifelse(is.finite(zu), zu, 0) * fu) / p
    scores <- cbind(x * d_eta, d_logscale)
    colnames(scores) <- c(colnames(x), "Log(scale)")
    scores * model_frequency(model)
}

# Meat from whole-cluster sums, bread from the model covariance, and the usual
# G/(G-1) small-sample factor. Degrees of freedom are G-1, so limits use t(G-1)
# rather than a normal quantile: with few clusters the normal quantile is the
# main source of under-coverage.
cluster_sandwich_vcov <- function(model, id) {
    scores <- aft_scores(model)
    if (length(id) != nrow(scores))
        stop("Supply one cluster ID per analysis row.", call. = FALSE)
    labels <- unique(as.character(id))
    G <- length(labels)
    if (G < 2L) stop("Cluster-robust variance requires at least two clusters.", call. = FALSE)
    totals <- rowsum(scores, match(as.character(id), labels), reorder = FALSE)
    bread <- stats::vcov(model)
    if (!identical(dim(bread), rep(ncol(scores), 2L)))
        stop("Model covariance and score dimensions disagree.", call. = FALSE)
    meat <- crossprod(totals) * (G / (G - 1))
    v <- bread %*% meat %*% bread
    dimnames(v) <- dimnames(bread)
    structure((v + t(v)) / 2, n_clusters = G, df = G - 1L)
}

mic_cluster_vcov <- function(model, cluster = NULL, type = c("CR1", "CR2")) {
    check_mic_model(model)
    type <- match.arg(type)
    if (is.null(cluster)) cluster <- model$bootstrap$cluster_id
    if (is.null(cluster))
        stop("Supply a cluster vector, or fit with cluster = <column>.", call. = FALSE)
    if (!is.atomic(cluster) || !is.null(dim(cluster)) || anyNA(cluster) ||
        any(!nzchar(as.character(cluster))))
        stop("Each analysis row needs a nonmissing cluster ID.", call. = FALSE)
    if (identical(type, "CR1")) cluster_sandwich_vcov(model, cluster)
    else cluster_cr2_vcov(model, cluster)
}
