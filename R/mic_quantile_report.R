# Compare like-for-like: each empirical distribution uses the retained
# observations with exactly this fitted design and offset.
mic_quantile_report <- function(model, newdata = NULL, probs = c(0.5, 0.9),
                                conf.level = 0.95, uncertainty = "auto",
                                tol = 1e-7, max_iter = 10000L,
                                algorithm = c("em", "em_icm")) {
    algorithm <- match.arg(algorithm)
    check_mic_model(model)
    check_conf_level(conf.level)
    if (!is_numeric_vector(probs) || !length(probs) || any(!is.finite(probs) | probs <= 0 | probs >= 1))
        stop("Supply probabilities strictly between zero and one.", call. = FALSE)
    if (!is_numeric_vector(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 ||
        !is_count(max_iter) || max_iter < 1L)
        stop("Use a positive tolerance and iteration limit.", call. = FALSE)
    design <- prediction_design(model, newdata)
    report <- quantiles_with_design(model, design, probs, conf.level, default_uncertainty(model, uncertainty))
    training <- if (is.null(newdata)) design else prediction_design(model, NULL)
    fitted_keys <- profile_keys(training$x, training$offset)
    observed_keys <- unique(fitted_keys)
    groups <- split(seq_along(fitted_keys), factor(fitted_keys, levels = observed_keys))
    profile_id <- match(profile_keys(design$x, design$offset), observed_keys, nomatch = 0L)
    requested <- unique(profile_id)
    probabilities <- unique(probs)
    bounds <- mic_intervals(model$y)
    frequency <- model_frequency(model)
    cluster_id <- model$bootstrap$cluster_id
    panels <- model$panel_range
    detail <- lapply(requested, function(id) {
        rows <- if (id > 0L) groups[[id]] else integer()
        quantile_profile_support(rows, bounds, frequency, cluster_id, panels,
                                 probabilities, tol, max_iter, algorithm)
    })
    detail <- do.call(rbind, detail)
    # Index by profile and probability; prediction can repeat both for each
    # requested method. Joining on value or assuming row order loses records.
    index <- (match(profile_id[report$profile], requested) - 1) * length(probabilities) +
        match(report$prob, probabilities)
    result <- cbind(report, detail[index, , drop = FALSE])
    rownames(result) <- NULL
    result$panel_status <- "no_matching_profile"
    matched <- result$n_matched > 0
    result$panel_status[matched & result$range_basis == "observed"] <- "no_documented_panel"
    result$panel_status[matched & result$range_basis == "mixed"] <- "partial_panel_information"
    known <- matched & result$range_basis == "panel"
    result$panel_status[known & result$extrapolated] <- "aft_outside_panel_range"
    result$panel_status[known & !result$extrapolated & result$panel_span_fraction == 0] <-
        "aft_between_panel_ranges"
    result$panel_status[known & result$panel_span_fraction > 0] <- "aft_within_panel_range"
    if (any(result$turnbull_status == "not_converged"))
        warning("Turnbull iteration limit reached; affected empirical quantile bounds are unavailable.",
                call. = FALSE)
    result <- quantile_table(add_predictor_support(model,newdata,result),model,newdata)
    # The calculated value must lie in the interval that the MICs allow
    result$agrees_with_data <- result$estimate > result$sample_quantile_lower*(1-1e-9) &
        result$estimate <= result$sample_quantile_upper*(1+1e-9)
    result
}

quantile_profile_support <- function(rows, bounds, frequency, cluster_id, panels, probs, tol, max_iter,
                                     algorithm = "em") {
    out <- data.frame(n_matched = rep(0, length(probs)),
        n_profile_clusters = if (is.null(cluster_id)) NA_integer_ else length(unique(cluster_id[rows])),
        observed_low = NA_real_, observed_high = NA_real_,
        documented_panel_low = NA_real_, documented_panel_high = NA_real_,
        frac_left = NA_real_, frac_right = NA_real_,
        sample_quantile_lower = NA_real_, sample_quantile_upper = NA_real_, mic_from_data = NA_character_,
        turnbull_left = NA_real_, turnbull_right = NA_real_, turnbull_converged = NA,
        turnbull_iterations = NA_integer_, turnbull_gap = NA_real_,
        turnbull_status = "no_matching_profile", turnbull_algorithm = NA_character_,
        turnbull_possible_left = NA_real_, turnbull_possible_right = NA_real_,
        turnbull_first_cell = NA_integer_, turnbull_last_cell = NA_integer_, turnbull_mic = NA_character_,
        stringsAsFactors = FALSE)
    if (!length(rows)) return(out)
    b <- bounds[rows, , drop = FALSE]
    w <- frequency[rows]
    endpoints <- c(b$left[b$left > 0], b$right[is.finite(b$right)])
    out$n_matched <- sum(w)
    out$observed_low <- min(endpoints)
    out$observed_high <- max(endpoints)
    if (!is.null(panels)) {
        p <- panels[rows, , drop = FALSE]
        known <- is.finite(p$panel_min) & is.finite(p$panel_max)
        if (any(known)) {
            out$documented_panel_low <- min(p$panel_min[known])
            out$documented_panel_high <- max(p$panel_max[known])
        }
    }
    out$frac_left <- stats::weighted.mean(b$left == 0, w)
    out$frac_right <- stats::weighted.mean(is.infinite(b$right), w)
    sharp <- mic_quantile_bounds(b, probs, w)
    out$sample_quantile_lower <- sharp$lower
    out$sample_quantile_upper <- sharp$upper
    out$mic_from_data <- sharp$mic
    fit <- turnbull_mass(b, tol, max_iter, w, probs, algorithm)
    out$turnbull_converged <- fit$converged
    out$turnbull_iterations <- fit$iterations
    out$turnbull_gap <- fit$gap
    out$turnbull_algorithm <- fit$algorithm
    cells <- turnbull_quantile_cells(fit$support, probs, fit$converged, b[w > 0, , drop = FALSE])
    out[paste0("turnbull_", names(cells))] <- cells
    out
}
