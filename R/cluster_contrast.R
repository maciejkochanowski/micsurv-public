# The coefficient basis can lose an unrelated level after a cluster deletion.
# Retain an independent set and verify the requested contrast in that basis.
deletion_basis <- function(x, contrast) {
    size <- apply(abs(x), 2L, max)
    size[size == 0] <- 1
    scaled <- sweep(x, 2L, size, "/")
    dec <- qr(scaled)
    if (dec$rank == ncol(x)) return(seq_len(ncol(x)))
    keep <- dec$pivot[seq_len(dec$rank)]
    if (length(keep)) {
        mapping <- qr.coef(qr(scaled[, keep, drop=FALSE]), scaled)
        target <- as.numeric(contrast) / size
        residual <- target - drop(target[keep] %*% mapping)
        if (max(abs(residual)) <= 1e-8 * max(abs(target))) return(keep)
    }
    stop(errorCondition("The selected contrast is not estimable after this deletion.",
                        class="micsurv_contrast_lost"))
}

# Compress repeated binary-group interval cells before the G deletion fits.
# Row and frequency input then use the same short likelihood calculation.
contrast_deletion_data <- function(model, id) {
    x <- model$x
    y <- model$y
    w <- model_frequency(model)
    offset <- stats::model.offset(model$model)
    if (is.null(offset)) offset <- numeric(length(w))
    predictors <- model$model[-1L]
    labs <- unique(id)
    group_index <- match(id, labs)
    cells <- NULL
    if (ncol(predictors) == 1L && ncol(x) <= 2L && length(unique(predictors[[1L]])) == 2L) {
        key <- profile_keys(cbind(x, unclass(y)), offset)
        key_index <- match(key, unique(key))
        n_cells <- max(key_index)
        if (n_cells < length(w) && as.double(n_cells) * length(labs) <= 1e6) {
            # Rows are distinct predictor/offset/MIC cells, columns are clusters.
            cells <- matrix(0, n_cells, length(labs))
            position <- key_index + (group_index - 1L) * n_cells
            totals <- rowsum(w, position, reorder=FALSE)
            cells[as.integer(rownames(totals))] <- totals[,1L]
            take <- !duplicated(key_index)
            x <- x[take,,drop=FALSE]
            y <- y[take,,drop=FALSE]
            offset <- offset[take]
            predictors <- predictors[take,,drop=FALSE]
            w <- rowSums(cells)
        }
    }
    list(labs=labs, id=group_index, cells=cells, x=x, y=y, offset=offset,
         predictors=predictors, frequency=w)
}

contrast_deletions <- function(model, id, dx, shift, point, scale_multiple = 0, cache = NULL) {
    deletion <- data.frame(cluster=unique(id), estimate=rep(NA_real_,length(unique(id))),
                           status=rep("ok",length(unique(id))),
                           reason=rep("",length(unique(id))), stringsAsFactors=FALSE)
    if (nrow(deletion)) {
        if (is.null(cache)) cache <- new.env(parent = emptyenv())
        if (is.null(cache$data)) cache$data <- contrast_deletion_data(model, id)
        d <- cache$data
        for (i in seq_len(nrow(deletion))) {
            if (is.null(d$cells)) {
                rows <- d$id != i
                frequency <- d$frequency[rows]
            } else {
                retained <- d$frequency - d$cells[,i]
                rows <- retained > 0
                frequency <- retained[rows]
            }
            if (!any(rows)) {
                deletion$status[i] <- "nonestimable"
                deletion$reason[i] <- "No observations remain after this deletion."
                next
            }
            result <- tryCatch({
                x <- d$x[rows,,drop=FALSE]
                basis <- deletion_basis(x, dx)
                # The retained column basis depends on the rows, while membership
                # of a particular target in its span is checked above each time.
                key <- as.character(i)
                fit <- cache[[key]]
                if (is.null(fit)) {
                    frame <- data.frame(shift=d$offset[rows])
                    frame$design <- x[,basis,drop=FALSE]
                    frame$outcome <- d$y[rows,,drop=FALSE]
                    fit <- tryCatch({
                        refit <- fit_aft_engine(outcome ~ design - 1 + offset(shift), frame,
                                                model$dist, stats::na.fail,
                                                d$predictors[rows,,drop=FALSE], frequency)
                        list(beta=stats::coef(refit), scale=refit$scale)
                    }, error=identity)
                    cache[[key]] <- fit
                }
                if (inherits(fit, "error")) stop(fit)
                sum(as.numeric(dx)[basis] * fit$beta) + shift + scale_multiple * fit$scale
            }, error=identity)
            if (inherits(result,"error")) {
                deletion$status[i] <- if (inherits(result,"micsurv_contrast_lost")) "nonestimable"
                                      else if (inherits(result,"micsurv_location_unbounded")) "unbounded_location"
                                      else if (inherits(result,"micsurv_scale_boundary")) "scale_boundary"
                                      else if (inherits(result,"micsurv_scale_unresolved")) "scale_unresolved"
                                      else "fit_failed"
                deletion$reason[i] <- conditionMessage(result)
            } else {
                deletion$estimate[i] <- result
            }
        }
    }
    deletion$ratio <- exp(deletion$estimate)
    deletion$log2_shift <- deletion$estimate / log(2)
    deletion$change_log_ratio <- deletion$estimate - point
    deletion$change_log2 <- deletion$change_log_ratio / log(2)
    # Treat a fitted ratio indistinguishable from one as neutral.
    direction <- function(x) ifelse(abs(x) <= sqrt(.Machine$double.eps), 0, sign(x))
    deletion$direction_changed <- direction(deletion$estimate) * direction(point) < 0
    deletion$largest_influence <- rep(NA, nrow(deletion))
    ok <- is.finite(deletion$change_log_ratio)
    if (any(ok)) {
        changes <- abs(deletion$change_log_ratio[ok])
        largest <- max(changes)
        deletion$largest_influence[ok] <- abs(changes-largest) <=
            sqrt(.Machine$double.eps) * max(1,largest)
    }
    deletion
}

contrast_group_counts <- function(model, profiles, pair, group, id) {
    ans <- c(reference=NA_integer_, comparison=NA_integer_, shared=NA_integer_)
    if (is.null(group)) return(ans)
    if (!is.character(group) || length(group)!=1L || is.na(group) ||
        !group %in% names(model$model[-1L]) || !group %in% names(profiles)) {
        stop("group must name one fitted predictor column also present in profiles.", call.=FALSE)
    }
    observed <- model$model[[group]]
    if (!is.atomic(observed) || !is.null(dim(observed)))
        stop("group must name a vector of observed group labels.", call.=FALSE)
    labels <- profiles[[group]][pair]
    if (anyNA(labels) || anyDuplicated(labels))
        stop("The selected profiles must identify two distinct group values.", call.=FALSE)
    if (!length(id)) return(ans)
    arm <- match(observed,labels)
    a <- unique(id[which(arm==1L)])
    b <- unique(id[which(arm==2L)])
    c(reference=length(a), comparison=length(b), shared=length(intersect(a,b)))
}

infer_contrast_group <- function(model, profiles, pair) {
    eligible <- intersect(names(model$model[-1L]), names(profiles))
    changed <- vapply(eligible, function(name) {
        v <- model$model[[name]]
        if (!is.atomic(v) || !is.null(dim(v))) return(FALSE)
        if (!(is.factor(v) || is.character(v) || is.logical(v) ||
              (is_numeric_vector(v) && length(unique(v)) == 2L))) return(FALSE)
        p <- profiles[[name]][pair]
        !anyNA(p) && length(unique(p))==2L
    }, logical(1))
    if (sum(changed)==1L) eligible[changed] else NULL
}

# Names of the two profiles on the predictors that differ between them. In a model without an
# interaction between these and the predictors held fixed, the ratio is the same at every level
# of the predictors held fixed, so a report need not name that level. With such an interaction
# the ratio belongs to the level given, and the full labels are kept.
contrast_short_labels <- function(model, profiles, contrast) {
    full <- profile_labels(profiles, contrast)
    pair <- profiles[contrast, , drop=FALSE]
    differs <- vapply(pair, function(v) length(unique(as.character(v)))>1L, logical(1))
    if (!any(differs) || all(differs)) return(full)
    moving <- names(pair)[differs]
    fixed <- names(pair)[!differs]
    f <- attr(stats::delete.response(model$terms), "factors")
    if (is.matrix(f)) for (j in seq_len(ncol(f))) {
        used <- unique(unlist(lapply(rownames(f)[f[,j]>0], function(e) all.vars(parse(text=e)))))
        if (any(used %in% moving) && any(used %in% fixed)) return(full)
    }
    profile_labels(pair[moving], seq_len(2L))
}

cluster_contrast <- function(model, profiles, contrast=c(1L,2L), group=NULL,
                             uncertainty="auto", conf.level=.95) {
    cluster_contrast_impl(model, profiles, contrast, group, uncertainty, conf.level)
}

cluster_contrast_impl <- function(model, profiles, contrast=c(1L,2L), group=NULL,
                                  uncertainty="auto", conf.level=.95, cache=NULL) {
    check_mic_model(model)
    check_conf_level(conf.level)
    if (!is.data.frame(profiles) || !is_numeric_vector(contrast) || length(contrast)!=2L ||
        any(!is.finite(contrast)) || any(contrast!=floor(contrast) | contrast<1 |
        contrast>nrow(profiles)) || anyDuplicated(contrast))
        stop("Supply profiles and two distinct row indices: reference, comparison.", call.=FALSE)
    allowed <- c("auto","cluster_bootstrap","cluster_jackknife_t","cluster_sandwich","cluster_cr2","model")
    if (!is.character(uncertainty) || !length(uncertainty) || any(!uncertainty %in% allowed) ||
        anyDuplicated(uncertainty) || ("auto" %in% uncertainty && length(uncertainty)>1L))
        stop("Use auto alone or a vector of distinct explicit uncertainty methods.", call.=FALSE)
    id <- as.character(model$bootstrap$cluster_id)
    labs <- unique(id)
    G <- length(labs)
    if (is.null(group)) group <- infer_contrast_group(model,profiles,contrast)
    counts <- contrast_group_counts(model, profiles, contrast, group, id)
    design <- prediction_design(model, profiles[contrast,,drop=FALSE])
    dx <- design$x[2L,,drop=FALSE] - design$x[1L,,drop=FALSE]
    shift <- unname(diff(design$offset))
    point <- unname(drop(dx %*% stats::coef(model))) + shift
    deletions <- contrast_deletions(model, id, dx, shift, point, cache=cache)
    ok <- is.finite(deletions$estimate)
    # A shared cluster is removed from both arms in a single deletion.
    deletions$n_omitted <- if (G) as.numeric(rowsum(model_frequency(model),
        match(id,labs),reorder=FALSE)) else numeric()
    deletions$shared <- rep(NA,G)
    if (G && !is.null(group)) {
        arm <- match(model$model[[group]],profiles[[group]][contrast])
        deletions$shared <- labs %in% intersect(id[which(arm==1L)],id[which(arm==2L)])
    }
    uncertainty <- default_uncertainty(model,uncertainty)
    if (identical(uncertainty,"auto")) uncertainty <- if (G) "cluster_bootstrap" else "model"
    if (G) {
        fitted_design <- model$bootstrap$design
        if (!isTRUE(fitted_design$checked_location)) fitted_design <- cluster_design(model,id)
        support <- contrast_support(fitted_design,dx,FALSE)
    }
    labels <- profile_labels(profiles,contrast)
    short <- contrast_short_labels(model,profiles,contrast)
    influential <- deletions[which(deletions$largest_influence),,drop=FALSE]
    same_direction <- nrow(influential)>0L && length(unique(sign(influential$change_log2)))==1L
    peak <- if (nrow(influential)) which.max(abs(influential$change_log2))
    baseline <- data.frame(reference=contrast[1L],comparison=contrast[2L],
        reference_label=labels[1L],comparison_label=labels[2L],
        reference_short=short[1L],comparison_short=short[2L],
        group=if (is.null(group)) NA_character_ else group,
        group_count_note=if (!G) "No observed cluster IDs." else if (is.null(group))
            "No single differing categorical or binary predictor; specify group for counts." else "",
        n_clusters=G,n_reference_clusters=unname(counts[1L]),n_comparison_clusters=unname(counts[2L]),
        n_shared_clusters=unname(counts[3L]),n_contributing=if (G) support$contributing else NA_integer_,
        n_essential=if (G) support$essential else NA_integer_,
        pivotal_clusters=if (G) support$pivotal else "",
        max_design_share=if (G) support$max_share else NA_real_,
        estimate=point,ratio=exp(point),fold_change=exp(point),log2_shift=point/log(2),
        std.error=NA_real_,conf.low=NA_real_,conf.high=NA_real_,log2.low=NA_real_,log2.high=NA_real_,
        df=NA_integer_,df_working=NA_real_,n_requested=NA_integer_,n_successful=NA_integer_,deletions_ok=sum(ok),
        deletions_failed=G-sum(ok),min_deletion_ratio=if (any(ok)) min(deletions$ratio[ok]) else NA_real_,
        max_deletion_ratio=if (any(ok)) max(deletions$ratio[ok]) else NA_real_,
        largest_influence_clusters=paste(influential$cluster,collapse=", "),
        max_abs_change_log2=if (length(peak)) abs(influential$change_log2[peak]) else NA_real_,
        largest_change_log2=if (same_direction) influential$change_log2[peak] else NA_real_,
        ratio_after_largest=if (same_direction) influential$ratio[peak] else NA_real_,
        largest_influence_details=paste(sprintf("%s: %.8g -> %.8g (%+.8g log2)",
            influential$cluster,exp(point),influential$ratio,influential$change_log2),collapse="; "),
        direction_changes=if (any(ok)) sum(deletions$direction_changed[ok]) else NA_integer_,
        conf.level=conf.level,method="",status="ok",reason="",stringsAsFactors=FALSE)
    matched <- matched_design_rows(model$x, stats::model.offset(model$model), design)
    baseline <- cbind(baseline, contrast_profile_support(matched, model_frequency(model), profiles[contrast,,drop=FALSE],
        all.vars(stats::delete.response(model$terms))))
    variables <- all.vars(stats::delete.response(model$terms))
    train <- if (is.null(model$raw_predictors)) model$model else model$raw_predictors
    baseline <- cbind(baseline, contrast_ranges(train,profiles[contrast,,drop=FALSE],variables))
    result <- lapply(uncertainty,function(method) {
        row <- baseline
        row$method <- method
        if (method!="model" && !G) {
            row$status <- "no_cluster_id"
            row$reason <- "Cluster uncertainty requires observed cluster IDs."
            return(row)
        }
        if (method=="cluster_jackknife_t") {
            row$n_requested <- G
            row$n_successful <- sum(ok)
            if (nzchar(support$pivotal)) {
                row$status <- "cluster_dependent_location"
                row$reason <- paste("Omitting any listed cluster leaves this target unbounded:", support$pivotal)
            } else if (nzchar(support$uncertain)) {
                row$status <- "location_unresolved"
                row$reason <- paste("Unresolved location after omission of:", support$uncertain)
            } else if (G<2L || support$essential>0L || support$contributing<2L) {
                row$status <- "unreplicated"
                row$reason <- "Independent replication is missing for this contrast."
            } else if (!all(ok)) {
                row$status <- "deletion_failed"
                row$reason <- "One or more cluster deletions failed; inspect the deletions table."
            } else {
                values <- deletions$estimate
                centered <- values-mean(values)
                if (diff(range(values)) <= sqrt(.Machine$double.eps) * max(1,abs(values-shift))) {
                    row$status <- "degenerate_draws"
                    row$reason <- "Cluster deletions give effectively identical estimates."
                } else {
                    row$std.error <- sqrt((G-1)/G * sum(centered^2))
                    row$df <- G-1L
                    critical <- if (conf.level < sqrt(.Machine$double.eps)) {
                        conf.level / (2 * stats::dt(0,row$df))
                    } else {
                        stats::qt((1-conf.level)/2,row$df,lower.tail=FALSE)
                    }
                    margin <- critical * row$std.error
                    row$conf.low <- exp(point-margin)
                    row$conf.high <- exp(point+margin)
                    row$log2.low <- (point-margin)/log(2)
                    row$log2.high <- (point+margin)/log(2)
                }
            }
        } else {
            effect <- target_uncertainty(model,dx,shift,0,0,conf.level,method,"wald")
            row[c("std.error","status","reason","n_requested","n_successful")] <-
                effect[c("std.error","status","reason","n_requested","n_successful")]
            row$conf.low <- exp(effect$low)
            row$conf.high <- exp(effect$high)
            row$log2.low <- effect$low/log(2)
            row$log2.high <- effect$high/log(2)
            # The CR1 sandwich interval uses t(G-1), the same df as the jackknife;
            # CR2 reports the Satterthwaite value that target_uncertainty computed.
            if (method=="cluster_sandwich" && row$status=="ok") row$df <- G-1L
            if (method=="cluster_cr2" && row$status=="ok") {
                row$df <- effect$df
                row$df_working <- effect$df_working
            }
        }
        row
    })
    influential$full_ratio <- rep(exp(point),nrow(influential))
    table <- do.call(rbind,result)
    table$ci_note <- vapply(seq_len(nrow(table)),function(i)
        ci_interpretation(table$method[i],table$status[i],table$reason[i],
                          table$n_contributing[i],counts), character(1))
    # what the readings fix of the ratio without the model, for mic_identification_report()
    plate_bounds <- tryCatch(identification_auto_bounds(model,profiles,contrast),error=function(e) NULL)
    table <- cbind(table,plate_columns(plate_bounds))
    main <- c("reference_label","comparison_label","held_fixed","n_reference_profile",
              "n_comparison_profile","profile_support","reference_predictor_support",
              "comparison_predictor_support","reference_predictor_ranges","comparison_predictor_ranges","ratio","conf.low","conf.high",
              "conf.level","method","n_clusters","n_reference_clusters","n_comparison_clusters",
              "n_shared_clusters","n_contributing","status","ci_note")
    failures <- data.frame(stage=rep("deletion",sum(!ok)),cluster=deletions$cluster[!ok],
        replicate=rep(NA_integer_,sum(!ok)),reason=deletions$reason[!ok])
    bad <- model$bootstrap$failures
    if (!is.null(bad) && nrow(bad)) {
        failures <- rbind(failures,data.frame(stage="bootstrap",cluster=NA_character_,
            replicate=bad$replicate,reason=bad$reason))
    }
    structure(list(table=table[c(main,setdiff(names(table),main))],deletions=deletions,
        influence=influential,failures=failures,plate_bounds=plate_bounds,
        words=profile_words(model,profiles,contrast),group_words=group_words(profiles,contrast,group),
        unit=if (G) unit_name(model$call$cluster)),class=c("cluster_contrast","list"))
}

print.cluster_contrast <- function(x, ...) {
    t <- x$table
    i <- leading_row(t$method,t$conf.low,t$conf.high)
    r <- t[i,,drop=FALSE]
    words <- if (is.null(x$words)) c(r$reference_label,r$comparison_label) else x$words
    say(ratio_words(words,r$ratio,r$conf.low,r$conf.high,r$conf.level,r$reason,r$held_fixed,r$plate_note,x$unit))
    # the laboratories were counted by the predictor that differs, not by those held equal
    say(unit_words(r$method,x$unit,r$n_clusters,
        c(r$n_reference_clusters,r$n_comparison_clusters,r$n_shared_clusters),
        if (is.null(x$group_words)) words else x$group_words,
        r$n_contributing,r$n_successful,is.finite(r$conf.low)))
    if (isTRUE(r$n_clusters>2L) && isTRUE(r$deletions_failed==0L))
        say(sprintf("Leaving out one %s at a time gives ratios from %s to %s.",if (is.null(x$unit)) unnamed_unit else x$unit,
                    plain_number(r$min_deletion_ratio),plain_number(r$max_deletion_ratio)))
    print_plain(data.frame(uncertainty=t$method,ratio=with_limits(t$ratio,t$conf.low,t$conf.high),
        dilutions=with_limits(t$log2_shift,t$log2.low,t$log2.high,plain_dilutions),status=t$status,
        stringsAsFactors=FALSE))
    invisible(x)
}
