# A column mapping identifies a measurement in the source, independently of
# the dilution grid. An explicit single-pair declaration covers absent fields.
cohort_column <- function(data, column, aliases, field, single_pair) {
    if (is.null(column)) {
        hits <- names(data)[tolower(names(data)) %in% aliases]
        if (length(hits) > 1L)
            stop("Several possible ", field, " columns. Specify ", field, "_col.", call.=FALSE)
        if (!length(hits)) {
            if (single_pair) return(NULL)
            stop("Map ", field, "_col or confirm a preselected source with single_pair=TRUE.", call.=FALSE)
        }
        column <- hits
    }
    if (!is.character(column) || length(column)!=1L || is.na(column) || !column %in% names(data))
        stop("Invalid ", field, "_col.", call.=FALSE)
    v <- data[[column]]
    if (!is.atomic(v) || !is.null(dim(v))) stop("Expected one ",field," code per source row.")
    column
}

antibiotic_column <- function(data, column, single_pair) {
    cohort_column(data, column, c("antibiotic","antibiotic_code","drug","drug_source"),
                  "antibiotic", single_pair)
}

report_cohort <- function(data, organism, antibiotic, organism_col, antibiotic_col, single_pair, count, exclude) {
    if (!is.logical(single_pair) || length(single_pair)!=1L || is.na(single_pair))
        stop("single_pair must be TRUE or FALSE.")
    organism_col <- cohort_column(data, organism_col, c("organism","organism_code","organism_source"),
                                  "organism", single_pair)
    antibiotic_col <- antibiotic_column(data, antibiotic_col, single_pair)
    if (!is.null(organism_col) && identical(organism_col,antibiotic_col))
        stop("Organism and antibiotic must map to different source columns.")
    raw <- function(col) if (is.null(col)) rep(NA_character_, nrow(data)) else as.character(data[[col]])
    a <- raw(organism_col)
    b <- raw(antibiotic_col)
    matches <- function(v, target, col)
        if (is.null(col)) rep(TRUE,length(v)) else !is.na(v) & trimws(v)==trimws(target)
    pair <- matches(a, organism, organism_col) & matches(b, antibiotic, antibiotic_col)
    if (!any(pair)) stop("No source records match the requested organism and antibiotic. Check raw codes and mappings.")
    w <- frequency_counts(if (!is.null(count)) data[[count]], nrow(data))
    audit <- data.frame(row=data$.mic_row,source_organism=a,source_antibiotic=b,observations=w,
                        selected_pair=pair,stage=ifelse(pair,"eligible","outside_pair"),
                        reason=ifelse(pair,"","Source organism or antibiotic differs from the selection."),
                        exclusion_note="",stringsAsFactors=FALSE)
    unknown <- (!is.null(organism_col) & (is.na(a) | trimws(a)=="")) |
               (!is.null(antibiotic_col) & (is.na(b) | trimws(b)==""))
    audit$stage[unknown] <- "missing_pair_code"
    audit$reason[unknown] <- "Source organism or antibiotic code is missing."
    if (length(exclude)) {
        keys <- names(exclude)
        if (!is.character(exclude) || is.null(keys) || anyDuplicated(keys) ||
            !all(keys %in% as.character(audit$row)) || anyNA(exclude) || any(!nzchar(trimws(exclude))))
            stop("Name each exclusion reason with an original .mic_row number.")
        i <- match(keys, as.character(audit$row))
        audit$exclusion_note[i] <- unname(exclude)
        j <- i[pair[i]]
        audit$stage[j] <- "user_excluded"
        audit$reason[j] <- audit$exclusion_note[j]
    }
    zero <- audit$stage=="eligible" & w==0
    audit$stage[zero] <- "zero_frequency"
    audit$reason[zero] <- "Frequency is zero."
    if (!any(audit$stage=="eligible")) stop("No positive-frequency selected records remain.")
    list(audit=audit, organism_col=organism_col, antibiotic_col=antibiotic_col)
}

short_contrast_table <- function(t,families) {
    number <- function(x) ifelse(is.na(x),"unavailable",formatC(x, digits=4, format="g", flag="-"))
    fmt <- function(x) trimws(number(x))
    profile <- function(prefix) {
        field <- function(k) t[[paste0(prefix,"_MIC90_",k)]]
        lo <- field("turnbull_left")
        hi <- field("turnbull_right")
        cell <- ifelse(is.na(lo) | is.na(hi), paste0("unavailable (",field("turnbull_status"),")"),
            paste0("(",fmt(lo),", ",fmt(hi),ifelse(is.infinite(hi),")","]")))
        ci <- ifelse(is.na(field("conf.low")) | is.na(field("conf.high")),
            paste0("unavailable (",field("ci_status"),")"),
            paste(fmt(field("conf.low")), "to", fmt(field("conf.high"))))
        paste0("model ",fmt(field("estimate")),", CI ",ci,". Exact profile Turnbull cell ",cell," mg/L",
            " (",t[[paste0("n_",prefix,"_profile")]]," readings).")
    }
    family_note <- vapply(t$method,function(m) {
        f <- families[families$method == m,,drop=FALSE]
        points <- f$ratio[is.finite(f$ratio)]
        finite <- is.finite(f$conf.low) & is.finite(f$conf.high)
        includes <- sum(f$conf.low[finite] <= 1 & f$conf.high[finite] >= 1)
        extent <- if (length(points)) paste(fmt(range(points)),collapse=" to ") else "unavailable"
        paste0("AFT median ratios ",extent," (",length(points),"/",nrow(f)," families). ",
               includes,"/",sum(finite)," finite ",m," intervals include 1.")
    }, character(1),USE.NAMES=FALSE)

    note <- vapply(seq_len(nrow(t)), function(i) {
        pieces <- character()
        if (nzchar(t$reason[i])) pieces <- t$reason[i]
        if (t$method[i]=="model") pieces <- c(pieces,"CI assumes independent observations")
        else if (!length(pieces)) pieces <- t$ci_note[i]
        if (any(c(t$reference_predictor_support[i],t$comparison_predictor_support[i])!="observed"))
            pieces <- c(pieces,paste("predictor support (reference/comparison)",
                t$reference_predictor_support[i],"/",t$comparison_predictor_support[i]))
        ps <- c(t$reference_MIC50_panel_status[i],t$comparison_MIC50_panel_status[i])
        if (any(ps %in% c("aft_outside_panel_range","aft_between_panel_ranges")))
            pieces <- c(pieces,"model median outside tested panel spans")
        if (t$shape_pattern[i] %in% c("unassessable","separated") && is.finite(t$ratio[i])) pieces <- c(pieces,t$shape_reason[i])
        if (is.finite(t$ratio[i])) pieces <- c(pieces,"median ratio assumes a common distribution shift")
        pieces <- c(pieces,t$panel_comparison[i])
        paste(sub("[.]$","",unique(pieces)), collapse="; ")
    }, character(1))
    units <- ifelse(is.na(t$cluster_column), "Unavailable (no cluster IDs)",
        sprintf("%s: %s total, %s reference, %s comparison, %s shared", t$cluster_column,
                t$n_clusters, t$n_reference_clusters, t$n_comparison_clusters, t$n_shared_clusters))
    recorded <- !is.na(t$reference_n_profile_clusters) & !is.na(t$comparison_n_profile_clusters)
    units[recorded] <- paste(units[recorded],sprintf("exact profiles %s reference, %s comparison",
        t$reference_n_profile_clusters[recorded],t$comparison_n_profile_clusters[recorded]),sep="; ")
    identities <- ifelse(is.na(t$n_unique_isolates),"unique isolates unverified",
        paste(t$n_unique_isolates,"unique isolates"))
    units <- paste(identities,units,sep="; ")
    known <- !is.na(t$n_distinct_source_readings)
    units[known] <- paste(units[known],paste(t$n_distinct_source_readings[known],
        "distinct source readings in pair"),sep="; ")
    data.frame(organism=t$organism,antibiotic=t$antibiotic,
        comparison=t$comparison_label,reference=t$reference_label,
        adjusted_model=paste0(t$formula," (",t$family,")"),
        MIC_ratio=t$ratio,CI_low=t$conf.low,CI_high=t$conf.high,
        CI=paste(format(100*t$conf.level,digits=12,trim=TRUE),"%",t$method),
        shift_doublings=t$log2_shift,n=t$n,
        matched_reference=t$n_reference_profile,matched_comparison=t$n_comparison_profile,
        independent_units=units,status=t$status,limitation=note,
        reference_MIC90=profile("reference"),comparison_MIC90=profile("comparison"),
        family_sensitivity=family_note,stringsAsFactors=FALSE)
}

# Shared review for AFT and MDC; source rows and exclusions have identical semantics.
review_mic_cohort <- function(imported,organism,antibiotic,organism_col,antibiotic_col,
        single_pair,count,exclude,variables,cluster,model_based) {
    data <- imported$data
    selection <- report_cohort(data, organism, antibiotic, organism_col, antibiotic_col,
                               single_pair, count, exclude)
    audit <- audit_measurements(imported,selection$audit,variables,cluster,count)
    if (!is.null(imported$ge_audit) && nrow(imported$ge_audit)) {
        decisions <- imported$ge_audit
        match_row <- match(audit$row,decisions$row)
        for (k in c("sop","revision","status","left","right"))
            audit[[paste0("ge_",k)]] <- decisions[[k]][match_row]
    }
    eligible <- audit$stage=="eligible"
    unverified <- unverified_ge_rows(imported, audit$row[eligible], selection$antibiotic_col)
    if (length(unverified))
        stop("Re-import with a documented source antibiotic at original row(s): ",
             paste(unverified, collapse=", "), call.=FALSE)
    paired <- length(imported$measurement$within) && anyDuplicated(audit$isolate_key[eligible])>0L
    if (paired) {
        if (is.null(cluster) || model_based)
            stop("Repeated design conditions require whole-cluster intervals preserving each isolate.")
        nesting <- split(as.character(data[[cluster]][eligible]),audit$isolate_key[eligible])
        if (any(vapply(nesting,function(x) length(unique(x))!=1L || anyNA(x),logical(1))))
            stop("Each repeated isolate must belong to one independent cluster.")
    }
    data <- data[eligible, , drop=FALSE]
    pending <- intersect(imported$problems$row, data$.mic_row)
    if (length(pending))
        stop("Resolve import problems or document exclusions at original row(s): ",
             paste(pending, collapse = ", "), call. = FALSE)
    list(data=data,audit=audit,selection=selection,paired=paired)
}
