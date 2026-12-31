is_count <- function(x) {
    is_numeric_vector(x) && length(x) == 1L && is.finite(x) &&
        x >= 0 && x <= .Machine$integer.max && x == floor(x)
}

bootstrap_aft <- function(model, id, n_boot, seed) {
    if (anyNA(id) || any(!nzchar(as.character(id)))) {
        stop("Each included observation needs a nonmissing cluster ID.", call. = FALSE)
    }
    levels <- unique(as.character(id))
    groups <- split(seq_along(id), factor(as.character(id), levels = levels))
    group_columns <- vapply(model$model[-1L], function(v) is.factor(v) || is.character(v) ||
        is.logical(v) || (is_numeric_vector(v) && length(unique(v))==2L), logical(1))
    frequency <- model_frequency(model)
    group_counts <- lapply(model$model[-1L][group_columns], function(v) {
        counts <- stats::xtabs(frequency ~ v + cluster, data=data.frame(frequency=frequency,v=v,cluster=id))
        class(counts) <- "table"
        counts
    })
    design <- cluster_design(model, as.character(id))
    if (!is.null(seed)) {
        if (!is_count(seed)) stop("seed must be a nonnegative integer.", call. = FALSE)
        had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
        if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
        on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
                else rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
        set.seed(seed)
    }
    coefficients <- stats::coef(model)
    draws <- matrix(NA_real_, n_boot, length(coefficients) + 1L,
                    dimnames = list(NULL, c(names(coefficients), "Log(scale)")))
    errors <- rep(NA_character_, n_boot)
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- rep(0, length(id))
    predictors <- model$model[-1L]
    for (i in seq_len(n_boot)) {
        # Each draw is one copy of a whole cluster. Duplicates retain every row.
        selected <- sample.int(length(groups), length(groups), replace = TRUE)
        rows <- unlist(groups[selected], use.names = FALSE)
        refit_data <- data.frame(shift = offset[rows])
        refit_data$design <- model$x[rows, , drop = FALSE]
        refit_data$outcome <- model$y[rows, , drop = FALSE]
        parameters <- tryCatch({
            refit <- fit_aft_engine(outcome ~ design - 1 + offset(shift), refit_data,
                                    model$dist, stats::na.fail, predictors[rows, , drop=FALSE], frequency=frequency[rows])
            c(unname(stats::coef(refit)), log(refit$scale))
        }, error = function(e) conditionMessage(e))
        if (is.character(parameters)) errors[i] <- parameters else draws[i, ] <- parameters
    }
    failed <- which(!is.na(errors))
    if (length(failed)) warning(sprintf("%d of %d cluster refits failed; see bootstrap$failures.",
                                        length(failed), n_boot), call. = FALSE)
    list(requested = n_boot, successful = n_boot - length(failed), n_clusters = length(groups),
         design=design, group_counts=group_counts, cluster_sizes = vapply(groups,function(rows) sum(frequency[rows]),numeric(1)), cluster_id = as.character(id), seed = seed,
         draws = draws, failures = data.frame(replicate = failed, reason = errors[failed]))
}

# Transform percentile limits after computing quantiles on the fitted log scale.
bootstrap_limits <- function(values, conf.level) {
    if (length(values) < 2L) return(c(NA_real_, NA_real_))
    alpha <- (1 - conf.level) / 2
    unname(stats::quantile(values, c(alpha, 1 - alpha), type = 7))
}

check_conf_level <- function(conf.level) {
    if (!is_numeric_vector(conf.level) || length(conf.level) != 1L ||
        !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1) {
        stop("conf.level must be one finite number strictly between 0 and 1.", call. = FALSE)
    }
}

wald_critical <- function(conf.level) {
    if (conf.level < sqrt(.Machine$double.eps)) conf.level * sqrt(pi / 2)
    else stats::qnorm((1 - conf.level) / 2, lower.tail = FALSE)
}
