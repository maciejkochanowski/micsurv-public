# Bias-reduced cluster-robust variance (CR2) with Satterthwaite degrees of freedom.
#
# The CR1 sandwich in cluster_sandwich.R scales the meat by G/(G-1). That factor
# is the same for every cluster, so it cannot repair the part of the bias that
# comes from the design: a cluster whose readings carry much of the information
# about a contrast has its own score sum shrunk hardest by the fitting, and the
# shrinkage differs from cluster to cluster. CR2 removes that part. Writing I_g
# for the observed information of cluster g and A for their sum, the adjustment
#
#   C_g = I_g^(1/2) (I - I_g^(1/2) A^(-1) I_g^(1/2))^(-1/2) I_g^(-1/2)
#
# makes E[C_g s_g s_g' C_g'] = I_g when the working model Var(s_g) = I_g holds,
# which is the cluster-level analogue of the Bell-McCaffrey adjustment for least
# squares. The variance of a contrast c is then sum_g (c' A^(-1) C_g s_g)^2.
#
# The second ingredient is the degrees of freedom. With few clusters, or with a
# comparison group present in only some of them, the variance estimate behaves
# like a scaled chi-square on far fewer than G-1 degrees of freedom, and that,
# not the standard error, is what leaves the t(G-1) interval short. The number
# here is the Satterthwaite approximation under the same working model.
#
# Both quantities need I_g, so this file carries the analytic second derivatives
# of the interval log likelihood. With l = log(F(zu)-F(zl)), zl = (log L-eta)/sigma
# and zu = (log U-eta)/sigma, and writing p for F(zu)-F(zl),
#
#   d2p/deta2        = (f'(zu)-f'(zl))/sigma^2
#   d2p/deta dlambda = (zu f'(zu)-zl f'(zl)-f(zl)+f(zu))/sigma
#   d2p/dlambda2     = zu f(zu)-zl f(zl)+zu^2 f'(zu)-zl^2 f'(zl)
#
# with lambda = log(sigma), and d2l = d2p/p - (dp)(dp)/p^2. An infinite
# standardized endpoint contributes nothing to any of them: in each supported
# family f, z f and z^2 f' all tend to zero at both ends.

# f'(z) for the three families whose scores aft_score_family supplies.
aft_density_slope <- function(dist) {
    switch(dist,
        loglogistic = function(z) stats::dlogis(z) * (1 - 2 * stats::plogis(z)),
        lognormal = function(z) -z * stats::dnorm(z),
        weibull = function(z) exp(z - exp(z)) * (1 - exp(z)),
        stop("Cluster-robust information covers the loglogistic, lognormal and weibull families.",
             call. = FALSE))
}

# Per-reading pieces shared by the score and the information.
aft_reading_terms <- function(model) {
    check_mic_model(model)
    if (length(model$scale) != 1L || !is.finite(model$scale) || model$scale <= 0)
        stop("Cluster-robust information requires one finite positive scale.", call. = FALSE)
    family <- aft_score_family(model$dist)
    slope <- aft_density_slope(model$dist)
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
    p <- family$cdf(zu) - family$cdf(zl)
    if (any(!is.finite(p)) || any(p <= 0))
        stop("The fitted model gives a reading zero probability; the information is undefined.",
             call. = FALSE)
    zero_at_infinity <- function(value, z) ifelse(is.finite(z), value, 0)
    fl <- finite_density(family$pdf, zl)
    fu <- finite_density(family$pdf, zu)
    sl <- finite_density(slope, zl)
    su <- finite_density(slope, zu)
    list(x = x, sigma = sigma, p = p, weight = model_frequency(model),
         zl = zl, zu = zu, fl = fl, fu = fu, sl = sl, su = su,
         zfl = zero_at_infinity(zl * fl, zl), zfu = zero_at_infinity(zu * fu, zu),
         z2sl = zero_at_infinity(zl^2 * sl, zl), z2su = zero_at_infinity(zu^2 * su, zu),
         zsl = zero_at_infinity(zl * sl, zl), zsu = zero_at_infinity(zu * su, zu))
}

# Observed information of each cluster, in survreg's (beta, log scale) ordering.
# The sum over clusters is the model's own observed information, which the tests
# check against solve(vcov(model)).
cluster_information <- function(model, id) {
    t <- aft_reading_terms(model)
    n <- nrow(t$x)
    if (length(id) != n) stop("Supply one cluster ID per analysis row.", call. = FALSE)
    labels <- unique(as.character(id))
    G <- length(labels)
    if (G < 2L) stop("Cluster-robust variance requires at least two clusters.", call. = FALSE)
    index <- match(as.character(id), labels)
    sigma <- t$sigma
    p <- t$p
    # First derivatives of p.
    p_eta <- (t$fl - t$fu) / sigma
    p_lam <- t$zfl - t$zfu
    # Second derivatives of p.
    p_eta2 <- (t$su - t$sl) / sigma^2
    p_etalam <- (t$zsu - t$zsl - t$fl + t$fu) / sigma
    p_lam2 <- t$zfu - t$zfl + t$z2su - t$z2sl
    # Second derivatives of the log likelihood.
    l_eta2 <- p_eta2 / p - (p_eta / p)^2
    l_etalam <- p_etalam / p - (p_eta * p_lam) / p^2
    l_lam2 <- p_lam2 / p - (p_lam / p)^2
    x <- t$x
    k <- ncol(x)
    size <- k + 1L
    names_all <- c(colnames(x), "Log(scale)")
    w <- t$weight
    blocks <- vector("list", G)
    for (g in seq_len(G)) {
        rows <- which(index == g)
        xg <- x[rows, , drop = FALSE]
        wg <- w[rows]
        I <- matrix(0, size, size, dimnames = list(names_all, names_all))
        I[1:k, 1:k] <- -crossprod(xg, xg * (wg * l_eta2[rows]))
        cross <- -colSums(xg * (wg * l_etalam[rows]))
        I[1:k, size] <- cross
        I[size, 1:k] <- cross
        I[size, size] <- -sum(wg * l_lam2[rows])
        blocks[[g]] <- (I + t(I)) / 2
    }
    names(blocks) <- labels
    blocks
}

# Symmetric matrix square root, or its inverse on the positive eigenvalues.
# A cluster that carries no information about some direction leaves a zero
# eigenvalue, and the observed information of one cluster can also have negative
# eigenvalues; both are left out of the roots. cr2_parts() keeps the score of the
# cluster in those directions as it is.
symmetric_root <- function(M, inverse = FALSE, tol = 1e-10) {
    M <- (M + t(M)) / 2
    e <- eigen(M, symmetric = TRUE)
    values <- e$values
    scale <- max(abs(values), .Machine$double.xmin)
    keep <- values > tol * scale
    d <- numeric(length(values))
    d[keep] <- if (inverse) 1 / sqrt(values[keep]) else sqrt(values[keep])
    structure(e$vectors %*% (d * t(e$vectors)), rank = sum(keep))
}

# The CR2 pieces: one adjustment per cluster, the adjusted cluster score sums,
# and the inverse total information used as the bread.
#
# The adjustment exists only in the directions in which the observed information
# of the cluster is positive. A negative direction is common where a cluster lies
# far from the fitted curve, for example a laboratory with a high level in a model
# without a level for each laboratory, and such a cluster has a large score there.
# half %*% inv_half projects on the positive directions; the last term leaves the
# score in the others unadjusted. Without that term the score would be lost and
# the variance too small.
cr2_parts <- function(model, id) {
    blocks <- cluster_information(model, id)
    scores <- aft_scores(model)
    if (length(id) != nrow(scores)) stop("Supply one cluster ID per analysis row.", call. = FALSE)
    labels <- names(blocks)
    totals <- rowsum(scores, match(as.character(id), labels), reorder = FALSE)
    A <- Reduce(`+`, blocks)
    Ai <- tryCatch(solve(A), error = function(e)
        stop("The total information is singular; a cluster-robust variance is unavailable.",
             call. = FALSE))
    size <- ncol(A)
    adjust <- lapply(blocks, function(I) {
        half <- symmetric_root(I)
        inv_half <- symmetric_root(I, inverse = TRUE)
        middle <- diag(size) - half %*% Ai %*% half
        half %*% symmetric_root(middle, inverse = TRUE) %*% inv_half + diag(size) - half %*% inv_half
    })
    list(blocks = blocks, adjust = adjust, totals = totals, A = A, Ai = Ai,
         labels = labels, G = length(labels))
}

# Variance of one contrast and its Satterthwaite degrees of freedom. The variance
# estimate is z'Pz for the cluster score sums z, so df = tr(P W)^2 / tr(P W P W)
# for a covariance W of those sums, computed from the matrix whose crossproduct
# is P W. Under the working model W holds each cluster's information. When the
# contrast itself varies between clusters (a change that is larger in some
# laboratories than in others) the cluster contributions are more unequal than
# the working model expects and the working degrees of freedom are too many. The
# variance of that variation is therefore estimated by moments, from the excess
# of the variance estimate over its working expectation, and enters W as one
# further term per cluster along the contrast (the same idea as degrees of
# freedom under an estimated random-effects covariance). The result is never
# above the working degrees of freedom, and equals them with no excess.
cr2_contrast <- function(parts, gradient) {
    gradient <- as.numeric(gradient)
    if (length(gradient) != ncol(parts$A))
        stop("Contrast gradient and model dimensions disagree.", call. = FALSE)
    G <- parts$G
    size <- ncol(parts$A)
    base <- parts$Ai %*% gradient
    contributions <- vapply(seq_len(G), function(g)
        drop(crossprod(base, parts$adjust[[g]] %*% parts$totals[g, ])), numeric(1))
    variance <- sum(contributions^2)
    # Contribution g is the sum over clusters h of m_gh' z_h, with m_gh = w_g - v_g for
    # h = g and -v_g otherwise. The sums over all pairs g, h are written out in w and v:
    # a loop over the pairs took 12 seconds for 400 herds in compare_micsurv_dist().
    w <- vapply(seq_len(G), function(g) drop(crossprod(parts$adjust[[g]], base)), numeric(size))
    v <- vapply(seq_len(G), function(g) drop(parts$Ai %*% (parts$blocks[[g]] %*% w[, g])), numeric(size))
    satterthwaite <- function(roots) {
        # K = D - U'v - v'U + v'Sv has the traces of P W and P W P W
        W <- lapply(roots, crossprod)
        S <- Reduce(`+`, W)
        U <- vapply(seq_len(G), function(g) drop(W[[g]] %*% w[, g]), numeric(size))
        D <- colSums(w * U)
        low <- rbind(U, v)
        M <- rbind(cbind(matrix(0, size, size), -diag(size)), cbind(-diag(size), S))
        MP <- M %*% tcrossprod(low)
        inner <- colSums(low * (M %*% low))
        denominator <- sum(D^2) + 2 * sum(D * inner) + sum(MP * t(MP))
        expected <- sum(D) + sum(inner)
        list(df = if (denominator > 0) expected^2 / denominator else NA_real_, expected = expected)
    }
    half <- lapply(parts$blocks, symmetric_root)
    working <- satterthwaite(half)
    df <- working$df
    between <- 0
    direction <- gradient / sum(gradient^2)
    if (is.finite(df) && all(is.finite(direction))) {
        shift <- vapply(parts$blocks, function(I) drop(I %*% direction), numeric(size))
        # m_gh' shift_h for all pairs. Where one cluster alone carries the contrast all of
        # them are zero but for rounding, and nothing can be said about its variation.
        pairs <- crossprod(v, shift)
        diag(pairs) <- colSums((v - w) * shift)
        gain <- sum(pairs^2)
        if (is.finite(gain) && gain > 1e-24 * (sum(v^2) + sum(w^2)) * sum(shift^2))
            between <- max(0, (variance - working$expected) / gain)
        if (between > 0) {
            varying <- satterthwaite(lapply(seq_len(G), function(h)
                symmetric_root(parts$blocks[[h]] + between * tcrossprod(shift[, h]))))
            # never more than the working ones: the allowance only widens
            if (is.finite(varying$df)) df <- min(df, varying$df)
        }
    }
    list(variance = variance, df = df, df_working = working$df, between = between,
         contributions = contributions)
}

# A full CR2 covariance matrix, for inspection and for tests. Degrees of freedom
# depend on the contrast, so this matrix carries none: intervals come from
# cr2_contrast through the uncertainty methods.
cluster_cr2_vcov <- function(model, id) {
    parts <- cr2_parts(model, id)
    adjusted <- t(vapply(seq_len(parts$G), function(g)
        drop(parts$adjust[[g]] %*% parts$totals[g, ]), numeric(ncol(parts$A))))
    v <- parts$Ai %*% crossprod(adjusted) %*% parts$Ai
    dimnames(v) <- dimnames(parts$A)
    structure((v + t(v)) / 2, n_clusters = parts$G)
}
