# The primary family and profile order are analytical choices made before fitting.
mic_contrast_report <- function(imported, formula, profiles, organism, antibiotic,
        dist = c("loglogistic", "lognormal", "weibull"), uncertainty = "auto",
        cluster = NULL, count = imported$count_column, n_boot = 0L, seed = NULL,
        conf.level = .95, exclude = NULL, organism_col = NULL, antibiotic_col = NULL,
        single_pair = FALSE, median_breaks_log2 = NULL) {
    dist <- match.arg(dist)
    check_conf_level(conf.level)
    data <- imported$data
    if (!is.data.frame(data) || !all(c("bounds", ".mic_row") %in% names(data)) ||
        !is.data.frame(imported$problems) || anyDuplicated(data$.mic_row))
        stop("Supply the result of import_mic_table().", call. = FALSE)
    if (!inherits(formula, "formula") || length(formula) != 3L ||
        !identical(formula[[2L]], as.name("bounds")) || "." %in% all.names(formula))
        stop("Use bounds as the response and name the predictors explicitly.", call. = FALSE)
    variables <- all.vars(formula[[3L]])
    if (!is.data.frame(profiles) || nrow(profiles) != 2L ||
        !setequal(names(profiles), variables) || anyDuplicated(names(profiles)) ||
        !all(variables %in% names(data)))
        stop("Provide two rows with the formula predictors: reference first, comparison second.")
    different <- variables[vapply(profiles[variables], function(v)
        length(unique(v))==2L, logical(1))]
    if (!length(different)) stop("The two profiles must differ.")
    label <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
    if (!label(organism) || !label(antibiotic)) stop("Name the organism and antibiotic.")
    for (column in list(count, cluster)) {
        if (!is.null(column) && (!label(column) || !column %in% names(data)))
            stop("count and cluster must name input columns.")
    }
    methods <- c("model", "cluster_bootstrap", "cluster_jackknife_t", "cluster_cr2")
    # Laboratories are the units by default, by resampling only when refits are asked for
    automatic <- identical(uncertainty, "auto")
    if (automatic) uncertainty <- if (is.null(cluster)) "model" else
        if (is_count(n_boot) && n_boot > 0L) "cluster_bootstrap" else "cluster_cr2"
    if (!length(uncertainty) || !all(uncertainty %in% methods) || anyDuplicated(uncertainty))
        stop("Choose distinct uncertainty methods, or auto alone.")
    if (!is_count(n_boot) || n_boot == 1L) stop("n_boot must be zero or at least two.")
    if (!is.null(cluster) && "cluster_bootstrap" %in% uncertainty && n_boot == 0L)
        stop("Supply n_boot >= 2 for a clustered percentile interval, or use uncertainty = \"cluster_cr2\".")
    if (n_boot > 0 && (is.null(cluster) || !"cluster_bootstrap" %in% uncertainty))
        stop("Bootstrap draws require a cluster column and the cluster_bootstrap method.")
    if (is.null(antibiotic_col)) antibiotic_col <- imported$antibiotic_col
    reviewed <- review_mic_cohort(imported,organism,antibiotic,organism_col,antibiotic_col,
        single_pair,count,exclude,variables,cluster,model_based="model" %in% uncertainty)
    data <- reviewed$data
    audit <- reviewed$audit
    selection <- reviewed$selection
    # One laboratory is no unit: its isolates are, as without the column. Where an isolate was
    # tested more than once that would count it twice, and the report gives no interval.
    one <- NULL
    if (automatic && identical(uncertainty, "cluster_cr2")) {
        counted <- if (is.null(count)) rep(TRUE, nrow(data)) else data[[count]] > 0
        if (length(unique(as.character(data[[cluster]][counted]))) < 2L) {
            if (!reviewed$paired) one <- cluster
            uncertainty <- if (reviewed$paired) "cluster_bootstrap" else "model"
            if (!reviewed$paired) cluster <- NULL
        }
    }
    cmp <- tryCatch(do.call(compare_micsurv_dist, list(formula = formula, data = data,
        profiles = profiles, count = count, cluster = cluster, n_boot = n_boot, seed = seed,
        conf.level = conf.level)), error = function(e) {
            # A requested categorical level can disappear after source review or
            # zero-frequency removal, before a model matrix can be constructed.
            absent_profile_comparison(data, formula, profiles, count, cluster, n_boot, e)
        })
    primary <- cmp$models[[dist]]
    families <- cmp$table[cmp$table$profile == 2L, , drop = FALSE]
    row <- families[families$family == dist, , drop = FALSE]
    used <- data[cmp$analysis_rows, , drop = FALSE]
    group <- if (length(different) == 1L) different else NULL
    ids <- if (!is.null(cluster)) as.character(used[[cluster]])
    clusters <- c(total = NA_integer_, reference = NA_integer_, comparison = NA_integer_, shared = NA_integer_)
    if (!is.null(ids)) {
        clusters["total"] <- length(unique(ids))
        if (length(group)) {
            a <- unique(ids[match(used[[group]],profiles[[group]]) %in% 1L])
            b <- unique(ids[match(used[[group]],profiles[[group]]) %in% 2L])
            clusters[2:4] <- c(length(a), length(b), length(intersect(a, b)))
        }
    }
    labels <- vapply(1:2, function(i) paste(paste(names(profiles),
        vapply(profiles, function(v) as.character(v[i]), character(1)), sep = "="),
        collapse = ", "), character(1))
    table <- data.frame(organism, antibiotic, unit = "mg/L", reference_label = labels[1L],
        comparison_label = labels[2L], held_fixed = row$held_fixed,
        formula = paste(deparse(formula), collapse = " "), family = dist,
        ratio = row$ratio, conf.low = NA_real_, conf.high = NA_real_, log2_shift = log2(row$ratio),
        log2.low = NA_real_, log2.high = NA_real_, conf.level = conf.level, method = uncertainty,
        status = row$ratio_status, reason = row$ratio_reason, ci_note = row$ratio_ci_note,
        n = row$n, n_reference_profile = row$n_reference_profile,
        n_comparison_profile = row$n_comparison_profile, cluster_column = if (is.null(cluster)) NA_character_ else cluster,
        n_clusters = unname(clusters[1]), n_reference_clusters = unname(clusters[2]),
        n_comparison_clusters = unname(clusters[3]), n_shared_clusters = unname(clusters[4]),
        pivotal_clusters = NA_character_, n_contributing = NA_integer_, n_requested = NA_integer_,
        n_successful = NA_integer_, profile_support = row$profile_support,
        reference_predictor_support = row$reference_predictor_support,
        reference_predictor_ranges = row$reference_predictor_ranges,
        comparison_predictor_support = row$comparison_predictor_support,
        comparison_predictor_ranges = row$comparison_predictor_ranges,
        fixed_by_plate = NA, plate_note = NA_character_)
    deletions <- data.frame()
    # Reuse each leave-one-cluster fit for both the ratio and the four
    # profile quantiles. The cache holds only coefficients or a failure.
    cache <- lapply(cmp$models, function(m) new.env(parent=emptyenv()))
    contrasts <- Map(function(m, saved) {
        if (!is.null(m)) cluster_contrast_impl(m, profiles, uncertainty = uncertainty,
                                              conf.level = conf.level, cache = saved)
    }, cmp$models, cache)
    profile_tables <- Map(function(m, saved) {
        if (!is.null(m)) report_quantiles(m, profiles, uncertainty, conf.level, saved)
    }, cmp$models, cache)
    if (!is.null(primary)) {
        result <- contrasts[[dist]]
        fields <- c("ratio", "conf.low", "conf.high", "log2_shift", "log2.low", "log2.high",
                    "status", "reason", "ci_note", "pivotal_clusters", "n_contributing",
                    "n_requested", "n_successful", "fixed_by_plate", "plate_note")
        table[fields] <- result$table[fields]
        deletions <- result$deletions
        quantiles <- profile_tables[[dist]]
    } else {
        quantiles <- observed_report_quantiles(cmp, used$bounds, ids, uncertainty, conf.level, row$reason)
    }
    shape <- shift_cells(quantiles)
    for (i in 1:2) {
        prefix <- c("reference_", "comparison_")[i]
        for (prob in c(.5, .9)) {
            q <- quantiles[quantiles$profile == i & quantiles$prob == prob, ]
            qp <- paste0(prefix, "MIC", 100*prob, "_")
            table[[paste0(qp, "ci_status")]] <- q$status
            for (field in c("estimate", "conf.low", "conf.high", "turnbull_left", "turnbull_right",
                            "turnbull_status", "sample_quantile_lower", "sample_quantile_upper",
                            "panel_status", "panel_span_fraction")) {
                table[[paste0(qp, field)]] <- q[[field]]
            }
            if (prob == .5) for (field in c("frac_left", "frac_right", "n_profile_clusters")) {
                table[[paste0(prefix, field)]] <- q[[field]]
            }
        }
    }
    # Expose family-specific contrast uncertainty using exactly the requested methods.
    # Per-profile AFT quantiles (including method and bounds) live in family_quantiles.
    family_rows <- lapply(seq_len(nrow(families)), function(i) {
        f <- families[i, ]
        z <- contrasts[[f$family]]$table
        data.frame(family=f$family, fit_status=f$fit_status, AIC=f$AIC, BIC=f$BIC,
            ratio=f$ratio, method=uncertainty, conf.level=conf.level,
            conf.low=if (is.null(z)) NA_real_ else z$conf.low,
            conf.high=if (is.null(z)) NA_real_ else z$conf.high,
            status=if (is.null(z)) f$ratio_status else z$status,
            reason=if (is.null(z)) f$reason else z$reason)
    })
    family_quantiles <- do.call(rbind, lapply(names(profile_tables), function(f) {
        if (!is.null(profile_tables[[f]])) data.frame(family=f, profile_tables[[f]])
    }))
    families <- do.call(rbind, family_rows)
    row_ratio <- families$ratio[!duplicated(families$family)]
    ratios <- row_ratio[is.finite(row_ratio) & row_ratio > 0]
    table$n_families_estimated <- sum(is.finite(row_ratio) & row_ratio > 0)
    table$family_range_log2 <- if (length(ratios) >= 2L) diff(range(log2(ratios))) else NA_real_
    table$shape_status <- if (shape$pattern == "unassessable") shape$pattern else "descriptive_only"
    table$shape_pattern <- shape$pattern
    table$shape_reason <- shape$reason
    table$shape_note <- "Cell ranges are descriptive. Overlap has low sensitivity to an isolated upper-tail change."
    table$interpretation <- ifelse(is.na(table$ratio), "Adjusted ratio unavailable.",
        "AFT ratio of modelled medians under a common distribution shift.")
    retained <- audit$row %in% used$.mic_row
    audit$stage[audit$stage == "eligible" & !retained] <- "omitted_in_model"
    audit$reason[audit$stage == "omitted_in_model"] <- "Omitted in model preparation."
    audit$stage[retained] <- if (is.null(primary)) "fit_unavailable" else "model"
    if (is.null(primary)) audit$reason[retained] <- row$reason
    in_model <- audit$stage=="model"
    stages <- list(source=rep(TRUE,nrow(audit)), selected_pair=audit$selected_pair,
                   analysis=retained, fitted=in_model)
    flow <- data.frame(stage=names(stages),records=vapply(stages,sum,integer(1)),
        observations=vapply(stages,function(i) sum(audit$observations[i]),numeric(1)),row.names=NULL)
    table$organism_source_column <- if (is.null(selection$organism_col)) NA_character_ else selection$organism_col
    table$antibiotic_source_column <- if (is.null(selection$antibiotic_col)) NA_character_ else selection$antibiotic_col
    for (i in seq_len(nrow(flow))) {
        table[[paste0("records_",flow$stage[i])]] <- flow$records[i]
        table[[paste0("observations_",flow$stage[i])]] <- flow$observations[i]
    }
    table$n_unique_isolates <- if (length(imported$measurement$isolate))
        length(unique(audit$isolate_key[retained])) else NA_integer_
    table$n_duplicate_imports <- sum(!is.na(audit$duplicate_of))
    table$n_distinct_source_readings <- if (length(imported$measurement$measurement))
        sum(audit$observations[audit$selected_pair & is.na(audit$duplicate_of)]) else NA_real_
    table$n_secondary_tests <- sum(audit$stage=="technical_repeat")
    panels <- panel_comparability(imported,used,profiles,different,count)
    table$panel_comparison <- panels$note
    excluded <- audit[!retained,c("row","reason"),drop=FALSE]
    out <- structure(list(publication = short_contrast_table(table,families), table = table, cohort_flow = flow,
        row_audit = audit, panel_comparison = panels$cells, families = families, family_quantiles = family_quantiles, quantiles = quantiles, empirical_ratios = shape$cells,
        sample_quantile_ratios = sample_quantile_ratios(quantiles),
        deletions = deletions, import_problems = imported$problems, exclusions = excluded,
        analysis_rows = used$.mic_row, analysis_data = used, bootstrap_failures = primary$bootstrap$failures,
        design = list(panels = imported$panels, panel = imported$panel_column,
                      cluster = cluster, one_unit = one, count = count, predictors = variables,
                      lab = imported$measurement$lab, method = imported$measurement$method,
                      terms = stats::terms(formula), different = different),
        comparison = cmp), class = "mic_contrast_report")
    if (!is.null(primary)) out$plate_bounds <- contrasts[[dist]]$plate_bounds
    out$words <- if (is.null(cmp$words)) pair_words(profiles) else cmp$words
    out$group_words <- group_words(profiles, 1:2, group)
    # Observed against fitted readings for the primary family, on the panels the
    # import dictionary documents. A fit that failed has nothing to compare.
    if (!is.null(primary)) {
        fit_table <- tryCatch(mic_fit_table(primary,imported$panels,
                                            if (length(different)==1L) different else NULL),
                              error=function(e) conditionMessage(e))
        if (inherits(fit_table,"mic_fit_table")) {
            out$fit_table <- fit_table$table
            out$fit_summary <- fit_table$summary
        } else out$fit_table_status <- fit_table
    }
    if (!is.null(cluster)) {
        evidence <- profile_median_set(used,profiles,cluster,count,conf.level)
        out$profile_median_set <- cbind(reference=labels[1L],comparison=labels[2L],evidence)
        out$publication$profile_median_set_status <- evidence$status
        out$publication$limitation <- paste(out$publication$limitation,evidence$reason)
    }
    if (!is.null(median_breaks_log2)) out <- append_median_comparison(out,median_breaks_log2)
    out
}

absent_profile_comparison <- function(data, formula, profiles, count, cluster, n_boot, error) {
    input <- prepare_mic_fit(formula, data, stats::na.fail, count, cluster, n_boot)
    terms <- stats::delete.response(input$terms)
    target <- stats::model.frame(terms, profiles, na.action=stats::na.fail)
    observed <- input$frame[names(target)]
    missing <- unlist(lapply(names(target), function(name) {
        v <- observed[[name]]
        if (!is.factor(v) && !is.character(v)) return(character())
        new <- setdiff(as.character(target[[name]]), as.character(v))
        if (length(new)) paste(name, new, sep="=") else character()
    }), use.names=FALSE)
    if (!length(missing)) stop(error)
    why <- paste("No retained observations for requested factor level(s):", paste(missing, collapse=", "))
    vars <- all.vars(terms)
    train <- input$raw_predictors
    matched <- lapply(1:2, function(i) {
        same <- rep(TRUE, nrow(observed))
        for (name in names(target)) {
            v <- observed[[name]]
            if (is.matrix(v)) {
                same <- same & rowSums(sweep(v, 2L, target[[name]][i, ], "!=")) == 0L
            } else if (is.factor(v) || is.factor(target[[name]])) {
                same <- same & as.character(v) == as.character(target[[name]][i])
            } else {
                same <- same & v == target[[name]][i]
            }
        }
        which(same)
    })
    matches <- vapply(matched, function(i) sum(input$frequency[i]), numeric(1))
    fixed <- vars[vapply(profiles[vars], function(v) length(unique(v))==1L, logical(1))]
    families <- c("loglogistic","lognormal","weibull")
    tab <- data.frame(family=families, profile=2L, n=sum(input$frequency),
        ratio=NA_real_, AIC=NA_real_, BIC=NA_real_, ratio_status="unobserved_factor_level",
        reason=why, ratio_reason=why, ratio_ci_note=why, fit_status="not_evaluated",
        held_fixed=paste(fixed, collapse=", "), n_reference_profile=matches[1],
        n_comparison_profile=matches[2], profile_support="unobserved_factor_level")
    ranges <- contrast_ranges(train, profiles, vars)
    for (name in names(ranges)) tab[[name]] <- ranges[[name]]
    list(table=tab, analysis_rows=input$rows, frequency=input$frequency, contrast_rows=matched,
         models=stats::setNames(vector("list",3L),families), profiles=profiles)
}

# A failed AFT fit still has a reviewed cohort and identifiable empirical cells.
observed_report_quantiles <- function(comparison, bounds, ids, methods, level, reason) {
    probabilities <- c(.5, .9)
    intervals <- mic_intervals(mic_surv_response(bounds, nrow(bounds)))
    panels <- if (all(c("panel_min","panel_max") %in% names(bounds))) bounds[c("panel_min","panel_max")]
    by_profile <- lapply(seq_along(comparison$contrast_rows), function(i) {
        support <- quantile_profile_support(comparison$contrast_rows[[i]], intervals,
            comparison$frequency, ids, panels, probabilities, 1e-7, 10000L)
        data.frame(profile=i, prob=probabilities, estimate=NA_real_, conf.low=NA_real_,
            conf.high=NA_real_, conf.level=level, status="fit_unavailable", reason=reason,
            panel_status=ifelse(support$n_matched > 0, "fit_unavailable", "no_matching_profile"),
            panel_span_fraction=NA_real_, support)
    })
    empirical <- do.call(rbind, by_profile)
    do.call(rbind, lapply(methods, function(method)
        data.frame(empirical, method=if (method=="model") "delta" else method)))
}

report_quantiles <- function(model, profiles, methods, level, cache) {
    # Obtain empirical cells once. Each row subsequently retains its own CI method.
    clustered <- !is.null(model$bootstrap)
    ordinary <- intersect(methods, c("model", "cluster_bootstrap"))
    available <- ordinary[ordinary == "model" | clustered]
    method <- if (length(available) == 2L) "both" else if (length(available)) available else
        if (clustered && identical(methods, "cluster_cr2")) methods else "model"
    base <- mic_quantile_report(model, profiles, conf.level = level, uncertainty = method)
    design <- prediction_design(model, profiles)
    parts <- lapply(methods, function(m) {
        tag <- if (m == "model") "delta" else m
        if (m %in% available || m == method) return(base[base$method == tag, , drop = FALSE])
        if (m == "cluster_cr2" && clustered)
            return(mic_quantile_report(model, profiles, conf.level = level, uncertainty = m))
        q <- base[!duplicated(base[c("profile", "prob")]), , drop = FALSE]
        q$method <- m
        q$std.error_log <- q$conf.low <- q$conf.high <- NA_real_
        q$ci_outside_range <- q$degenerate_refits <- NA
        q$n_requested <- q$n_successful <- q$n_contributing <- q$n_essential <- NA_integer_
        q$max_design_share <- NA_real_
        q$pivotal_clusters <- q$failure_reasons <- ""
        q$status <- "no_cluster_id"
        q$reason <- "Cluster uncertainty requires observed cluster IDs."
        if (clustered) {
            for (i in seq_len(nrow(q))) {
                k <- q$profile[i]
                dx <- design$x[k, , drop = FALSE]
                z <- mic_error_quantile(q$prob[i], model$dist)
                id <- model$bootstrap$cluster_id
                support <- contrast_support(model$bootstrap$design, dx, z != 0)
                del <- contrast_deletions(model, id, dx, design$offset[k], log(q$estimate[i]), z, cache)
                g <- nrow(del)
                ok <- is.finite(del$estimate)
                q$n_requested[i] <- q$n_clusters[i] <- g
                q$n_successful[i] <- sum(ok)
                q$n_contributing[i] <- support$contributing
                q$n_essential[i] <- support$essential
                q$max_design_share[i] <- support$max_share
                q$pivotal_clusters[i] <- support$pivotal
                q$status[i] <- "deletion_failed"
                q$reason[i] <- paste(unique(del$reason[!ok]), collapse = " / ")
                if (nzchar(support$pivotal)) {
                    q$status[i] <- "cluster_dependent_location"
                    q$reason[i] <- paste("Omission leaves the location unbounded:", support$pivotal)
                } else if (support$essential > 0 || support$contributing < 2L) {
                    q$status[i] <- "unreplicated"
                    q$reason[i] <- "Independent replication is missing for this quantile."
                } else if (nzchar(support$uncertain) || support$unresolved) {
                    q$status[i] <- "location_unresolved"
                    q$reason[i] <- "Support after cluster deletion is unresolved."
                } else if (all(ok)) {
                    values <- del$estimate
                    if (diff(range(values)) <= sqrt(.Machine$double.eps) * max(1, abs(values))) {
                        q$status[i] <- "degenerate_draws"
                        q$reason[i] <- "Cluster deletions give effectively identical estimates."
                    } else {
                        se <- sqrt((g-1)/g * sum((values-mean(values))^2))
                        margin <- se * stats::qt((1-level)/2, g-1L, lower.tail=FALSE)
                        q$std.error_log[i] <- se
                        q$conf.low[i] <- q$estimate[i]*exp(-margin)
                        q$conf.high[i] <- q$estimate[i]*exp(margin)
                        q$ci_outside_range[i] <- q$conf.low[i] < q$range_low[i] || q$conf.high[i] > q$range_high[i]
                        q$status[i] <- "ok"
                        q$reason[i] <- ""
                    }
                }
            }
        }
        q$ci_note <- ci_interpretation(m, q$status, q$reason, q$n_contributing)
        q
    })
    do.call(rbind, parts)
}

print.mic_contrast_report <- function(x, ...) {
    t <- x$table
    i <- leading_row(t$method, t$conf.low, t$conf.high)
    r <- t[i, , drop = FALSE]
    words <- if (is.null(x$words)) c(r$reference_label, r$comparison_label) else x$words
    cat(r$organism, " / ", r$antibiotic, "\n", sep = "")
    # the MIC50 and MIC90 belong to the whole profile, also to the laboratory held equal
    whole <- if (is.null(x$comparison$profiles)) words else pair_words(x$comparison$profiles)
    unit <- if (!is.na(r$cluster_column)) r$cluster_column
    say(ratio_words(words, r$ratio, r$conf.low, r$conf.high, r$conf.level, r$reason, r$held_fixed,
                    plate_columns(x$plate_bounds)$plate_note, unit))
    # an MIC50 or MIC90 beyond the plate is the curve of the model, not a measurement
    beyond <- c("aft_outside_panel_range", "aft_between_panel_ranges")
    for (p in c("MIC50", "MIC90")) {
        out <- c(r[[paste0("reference_", p, "_panel_status")]], r[[paste0("comparison_", p, "_panel_status")]]) %in% beyond
        if (any(out)) say(sprintf("The %s calculated by the model lies outside the tested range for %s%s.", p,
            paste(whole[out], collapse = " and for "), if (p == "MIC50") ", so it is not a measured value" else ""))
    }
    one <- if (is.finite(r$conf.low)) x$design$one_unit
    say(if (!is.null(one)) one_unit_words(one) else unit_words(r$method, unit, r$n_clusters,
        c(r$n_reference_clusters, r$n_comparison_clusters, r$n_shared_clusters),
        if (is.null(x$group_words)) words else x$group_words, r$n_contributing,
        r$n_successful, is.finite(r$conf.low)))
    print_plain(data.frame(uncertainty = t$method, ratio = with_limits(t$ratio, t$conf.low, t$conf.high),
        dilutions = with_limits(t$log2_shift, t$log2.low, t$log2.high, plain_dilutions), status = t$status,
        stringsAsFactors = FALSE))
    # tested concentrations are written as on the plate: 32, <=1, >32
    alone <- function(lo, hi) {
        text <- function(v) vapply(v, format, character(1), trim = TRUE, drop0trailing = TRUE)
        ifelse(is.na(lo) | is.na(hi), "-", ifelse(lo == 0, paste0("<=", text(hi)), ifelse(is.infinite(hi), paste0(">", text(lo)),
            ifelse(hi / lo < 2.2, text(hi), paste0(">", text(lo), " to ", text(hi))))))
    }
    rows <- lapply(seq_len(nrow(t)), function(k) do.call(rbind, lapply(1:2, function(g) {
        side <- c("reference_", "comparison_")[g]
        do.call(rbind, lapply(c("MIC50", "MIC90"), function(p) {
            field <- function(f) t[[paste0(side, p, "_", f)]][k]
            data.frame(group = whole[g], at = p, by_model = plain_number(field("estimate"), 4L),
                low = plain_number(field("conf.low"), 4L), high = plain_number(field("conf.high"), 4L),
                uncertainty = t$method[k], from_MICs = alone(field("turnbull_left"), field("turnbull_right")),
                stringsAsFactors = FALSE)
        }))
    })))
    say(paste0("MIC50 and MIC90 in mg/L: calculated by the model with ", plain_level(r$conf.level),
               " interval, and from the MICs alone:"))
    print_plain(do.call(rbind, rows))
    say(sprintf("From the MICs alone uses the isolates with exactly these characteristics: %s with %s and %s with %s.",
        format(r$n_reference_profile, big.mark = ","), whole[1L], format(r$n_comparison_profile, big.mark = ","), whole[2L]))
    say(sprintf("Model: %s, %s distribution.", r$formula, r$family),
        if (isTRUE(r$n_families_estimated > 1L)) sprintf("Over %d distributions the ratio runs from %s to %s.",
            r$n_families_estimated, plain_number(min(x$families$ratio, na.rm = TRUE)),
            plain_number(max(x$families$ratio, na.rm = TRUE))))
    if (!is.null(x$cohort_flow)) say(sprintf("MIC results in the file, with this organism and antibiotic, and in the model: %s.",
        paste(format(x$cohort_flow$observations[c(1, 2, 4)], big.mark = ",", trim = TRUE), collapse = ", ")))
    if (any(c(r$reference_predictor_support, r$comparison_predictor_support) != "observed"))
        say(sprintf("Are the characteristics of the two groups found in the data? %s: %s; %s: %s.", whole[1L],
            gsub("_", " ", r$reference_predictor_support), whole[2L], gsub("_", " ", r$comparison_predictor_support)))
    if (identical(r$shape_pattern, "separated"))
        say("From the MICs alone the ratio at the MIC50 and the ratio at the MIC90 differ, so one ratio does not describe the whole distribution.")
    if (isTRUE(is.finite(r$ratio))) say("One ratio for the whole distribution assumes that all MICs of a group are shifted by the same number of dilutions.")
    if (!is.null(r$panel_comparison) && !is.na(r$panel_comparison)) say(paste0(sub("[.]$", "", r$panel_comparison), "."))
    invisible(x)
}

plot.mic_contrast_report <- function(x, ...) {
    cells <- x$empirical_ratios
    r <- x$table$ratio[1L]
    limits <- c(1, r, cells$ratio_lower, cells$ratio_upper)
    limits <- range(limits[is.finite(limits) & limits > 0]) * c(.8, 1.25)
    graphics::plot(limits, c(.6, 2.4), type="n", log="x", yaxt="n", ylab="",
        xlab="Ratio of MICs, comparison / reference (log scale)", ...)
    graphics::axis(2, at=1:2, labels=c("MIC50", "MIC90"), las=1)
    if (is.finite(r)) graphics::abline(v=r, lty=2)
    if (nrow(cells)) {
        lo <- pmax(cells$ratio_lower, limits[1])
        hi <- pmin(cells$ratio_upper, limits[2])
        graphics::segments(lo, 1:2, hi, 1:2, lwd=2)
        graphics::points(lo, 1:2, pch=ifelse(cells$ratio_lower == 0, "<", "("))
        graphics::points(hi, 1:2, pch=ifelse(is.infinite(cells$ratio_upper), ">", ")"))
    }
    graphics::title(sub = "Bars: from the MICs alone; dashed line: calculated by the model", cex.sub=.8)
    invisible(cells)
}
