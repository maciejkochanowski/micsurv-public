# Fit the same location-scale model on raw MIC for all supported families.
fit_micsurv <- function(formula, data, dist = c("loglogistic", "lognormal", "weibull"),
                        na.action = stats::na.fail, cluster = NULL, n_boot = 0L, seed = NULL, count = NULL) {
    dist <- match.arg(dist)
    input <- prepare_mic_fit(formula, data, na.action, input_mapping(substitute(count),data,parent.frame()),
                             input_mapping(substitute(cluster),data,parent.frame()), n_boot)
    fit <- fit_prepared_mic(input, dist, n_boot, seed)
    fit$call <- match.call()
    fit
}

input_mapping <- function(expr,data,enclosure) {
    if (is.symbol(expr) && as.character(expr) %in% names(data)) return(as.character(expr))
    eval(expr,data,enclosure)
}

resolve_column <- function(value, data) {
    if (is.character(value) && length(value)==1L && value %in% names(data)) data[[value]] else value
}

frequency_counts <- function(count, n) {
    if (is.null(count)) return(rep(1, n))
    if (!is_numeric_vector(count) || length(count)!=n)
        stop("Supply a numeric frequency count per input row.", call.=FALSE)
    bad <- which(!is.finite(count) | count < 0 | count != floor(count))
    if (length(bad)) stop(sprintf("Invalid frequency count at row %d: use a finite nonnegative integer.",
                                  bad[1L]), call.=FALSE)
    if (sum(as.double(count)) > 2^53-1) stop("Total frequency exceeds exact integer precision.")
    as.double(count)
}

model_frequency <- function(model) {
    if (is.null(model$frequency)) rep(1,nrow(model$x)) else model$frequency
}

nobs.micsurv <- function(object, ...) sum(model_frequency(object))

# Evaluate a direct converter on aligned readings and panel lists before the parser
# validates them. A zero-weight row supplies no measurement, even when malformed.
response_for_rows <- function(formula, data, rows) {
    expr <- formula[[2L]]
    env <- environment(formula)
    if (length(rows) == nrow(data)) return(eval(expr,data,env))
    if (is.call(expr) && identical(eval(expr[[1L]],data,env),mic_to_interval)) {
        arguments <- as.list(match.call(mic_to_interval,expr))[-1L]
        arguments <- lapply(arguments,eval,envir=data,enclos=env)
        if (length(arguments$x) != nrow(data))
            stop("Supply one MIC reading per original row.")
        arguments$x <- arguments$x[rows]
        if (is.list(arguments$panel)) {
            if (length(arguments$panel) != nrow(data))
                stop("Supply one panel per original row.")
            arguments$panel <- arguments$panel[rows]
        }
        return(do.call(mic_to_interval,arguments))
    }
    bounds <- eval(expr,data[rows,,drop=FALSE],env)
    if (is.data.frame(bounds) && nrow(bounds) == nrow(data)) bounds <- bounds[rows,,drop=FALSE]
    bounds
}

prepare_mic_fit <- function(formula, data, na.action, count, cluster, n_boot) {
    if (!inherits(formula, "formula") || length(formula)!=3L || !is.data.frame(data))
        stop("Supply a two-sided MIC formula and a data frame.", call.=FALSE)
    if (!is_count(n_boot) || n_boot==1) stop("n_boot must be zero or at least two.", call.=FALSE)
    id <- resolve_column(cluster,data)
    if (is.null(id) && n_boot>0)
        stop("Supply a cluster column name or one cluster ID per input row. Frequency counts cannot identify clusters.",call.=FALSE)
    if (!is.null(id) && (!is.atomic(id) || !is.null(dim(id)) || length(id)!=nrow(data)))
        stop("Supply a cluster column name or one cluster ID per input row.",call.=FALSE)
    frequency <- frequency_counts(resolve_column(count,data),nrow(data))
    positive <- which(frequency>0)
    if (!length(positive)) stop("At least one cell with positive frequency is required.")
    cells <- data[positive,,drop=FALSE]
    bounds <- response_for_rows(formula, data, positive)
    response <- mic_surv_response(bounds,nrow(cells))
    # Frequency/cluster columns used only as metadata do not enter dot expansion.
    metadata <- unique(c(if (is.character(count) && length(count)==1L) count,
                         if (is.character(cluster) && length(cluster)==1L) cluster))
    engine <- stats::formula(stats::terms(formula,data=cells[setdiff(names(cells),metadata)]))
    name <- utils::tail(make.unique(c(names(cells),".micsurv_response")),1L)
    engine[[2L]] <- as.name(name)
    cells[[name]] <- response
    frame <- stats::model.frame(engine,cells,na.action=na.action,drop.unused.levels=TRUE)
    if (!nrow(frame)) stop("No complete analysis rows with positive frequency.")
    idx <- match(rownames(frame),rownames(cells))
    rows <- positive[idx]
    terms <- attr(frame,"terms")
    frozen <- terms
    # Reuse the evaluated variables (including offsets and fitted basis functions).
    attr(frozen,"predvars") <- as.call(c(list(quote(list)),lapply(names(frame),as.name)))
    list(formula=formula,frame=frame,
         raw_predictors=cells[idx,intersect(all.vars(stats::delete.response(terms)),names(cells)),drop=FALSE],
         terms=terms,frozen=frozen,rows=rows,input_n=nrow(data),
         frequency=frequency[rows],counted=!is.null(count),id=if (!is.null(id)) id[rows],
         panel_range=if (all(c("panel_min","panel_max") %in% names(bounds)))
             bounds[idx,c("panel_min","panel_max"),drop=FALSE])
}

fit_prepared_mic <- function(input, dist, n_boot, seed) {
    fit <- fit_aft_engine(input$frozen,input$frame,dist,stats::na.fail,frequency=input$frequency)
    fit$terms <- input$terms
    fit$raw_predictors <- input$raw_predictors
    fit$model <- input$frame
    fit$na.action <- attr(input$frame,"na.action")
    fit$analysis_rows <- input$rows
    fit$input_n <- input$input_n
    fit$panel_range <- input$panel_range
    fit$formula <- input$formula
    fit$frequency <- input$frequency
    fit$frequency_table <- input$counted
    fit$cluster_status <- if (is.null(input$id)) "no_cluster_id" else "cluster_id_supplied"
    # which ratios the plate fixes does not depend on the family: once for all of them
    fit$plate_check <- if (is.null(input$plate_check)) model_plates(fit) else input$plate_check
    class(fit) <- c("micsurv",class(fit))
    if (!is.null(input$id)) fit$bootstrap <- bootstrap_aft(fit,input$id,as.integer(n_boot),seed)
    else if (!is.null(seed)) warning("n_boot is zero; confidence intervals use model-based uncertainty.",call.=FALSE)
    fit
}

fit_aft_engine <- function(formula, data, dist, na.action, predictors=NULL, frequency=NULL) {
    args <- list(formula=formula,data=data,dist=dist,na.action=na.action,model=TRUE,x=TRUE)
    if (!is.null(frequency) && any(frequency!=1)) args$weights <- frequency
    fit <- tryCatch(withCallingHandlers(
        do.call("survreg",args,envir=asNamespace("survival")),
        warning = function(w) {
            if (grepl("did not converge|ran out of iterations|failed to converge",
                      conditionMessage(w), ignore.case = TRUE)) {
                stop(conditionMessage(w), call. = FALSE)
            }
        }
    ), error = function(e) {
        # survreg can fail before returning x and y on a boundary. Recover
        # the retained design to distinguish a scale problem from that error.
        diagnosis <- tryCatch({
            frame <- stats::model.frame(formula, data, na.action=na.action)
            matrix <- stats::model.matrix(attr(frame,"terms"),frame)
            check_location_boundary(matrix, stats::model.response(frame))
            check_scale_boundary(matrix,
                                 stats::model.response(frame), stats::model.offset(frame),
                                 frame[-1L], dist, if (is.null(frequency)) rep(1,nrow(frame)) else
                                 frequency[match(rownames(frame),rownames(data))])
            NULL
        }, error=identity)
        if (inherits(diagnosis,c("micsurv_scale_boundary","micsurv_scale_unresolved",
                                     "micsurv_location_unbounded","micsurv_location_unresolved")))
            stop(diagnosis)
        stop(e)
    })
    fit$frequency <- stats::model.weights(fit$model)
    fit$model[["(weights)"]] <- NULL
    if (is.null(predictors)) predictors <- fit$model[-1L]
    check_aft_information(fit,predictors)
    if (!is.null(fit$fail) || any(!is.finite(stats::coef(fit))) ||
        any(!is.finite(fit$var)) || any(diag(fit$var) <= 0) ||
        any(!is.finite(fit$scale) | fit$scale <= 0) ||
        !is.finite(as.numeric(stats::logLik(fit)))) {
        stop("The AFT fit is singular or has non-finite estimates.", call. = FALSE)
    }
    if (length(fit$scale) != 1L || !is.null(fit$naive.var) || inherits(fit, "survreg.penal")) {
        stop("Use ordinary predictors for this common-scale, model-based AFT fit.", call. = FALSE)
    }
    fit
}

mic_surv_response <- function(bounds, n) {
    scale <- attr(bounds, "scale", exact = TRUE)
    if (!is.data.frame(bounds) || !all(c("left", "right", "censoring", "issue") %in% names(bounds)) ||
        !is_numeric_vector(bounds$left) || !is_numeric_vector(bounds$right) ||
        !identical(attr(bounds, "unit", exact = TRUE), "mg/L") ||
        !(identical(scale, "raw") || identical(scale, "log2"))) {
        stop("Use a complete mic_to_interval() result with its scale and unit as the response.",
             call. = FALSE)
    }
    if (nrow(bounds) != n || n == 0L) {
        stop("The MIC response must contain one row per data row and at least one observation.",
             call. = FALSE)
    }
    kind <- bounds$censoring
    invalid <- which(kind %in% "invalid" | !is.na(bounds$issue))
    if (length(invalid)) {
        i <- invalid[1L]
        stop(sprintf("Invalid MIC row %d (%s).", i, bounds$issue[i]), call. = FALSE)
    }
    left <- bounds$left
    right <- bounds$right
    if (identical(scale, "log2")) {
        left <- 2 ^ left
        right <- 2 ^ right
        lost <- function(input, output) is.finite(input) & (!is.finite(output) | output == 0)
        if (any(lost(bounds$left, left) | lost(bounds$right, right))) {
            stop("Finite log2 MIC bounds must remain positive and finite on the raw scale.",
                 call. = FALSE)
        }
    }
    # In interval2, a missing endpoint denotes one-sided censoring. A pair
    # of missing endpoints denotes a missing observation.
    valid <- (kind == "missing" & is.na(left) & is.na(right)) |
        (kind == "left" & left == 0 & is.finite(right) & right > 0) |
        (kind == "right" & is.finite(left) & left > 0 & right == Inf) |
        (kind == "interval" & is.finite(left) & left > 0 & is.finite(right) & right > left)
    if (!isTRUE(all(valid))) {
        stop("MIC bounds are inconsistent with the censoring type.", call. = FALSE)
    }
    left[kind == "left"] <- NA_real_
    right[kind == "right"] <- NA_real_
    survival::Surv(left, right, type = "interval2")
}

# Detect simple non-identifiable fits for which survreg can return finite
# coefficients and standard errors without a convergence warning.
check_aft_information <- function(fit, predictors = fit$model[-1L]) {
    y <- fit$y
    x <- fit$x
    # the same order as after an error of survreg(), so that the reason does not depend on the version of survival
    check_location_boundary(x, y)
    check_scale_boundary(x,y,stats::model.offset(fit$model),predictors,fit$dist,model_frequency(fit))
}

logLik.micsurv <- function(object, ...) {
    ans <- NextMethod()
    attr(ans,"nobs") <- stats::nobs(object)
    ans
}
