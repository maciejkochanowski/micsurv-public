# A key can contain several columns (for example source system and record ID).
# Integer component codes preserve delimiters in original identifiers.
identity_key <- function(d, cols, rows) {
    if (!length(cols)) return(NULL)
    components <- lapply(d[rows,cols,drop=FALSE],function(x) {
        v <- trimws(as.character(x))
        missing <- which(is.na(v) | !nzchar(v))
        if (length(missing)) stop("Missing identity at source row(s): ",
                                  paste(d$.mic_row[rows[missing]],collapse=", "),call.=FALSE)
        match(v,unique(v))
    })
    do.call(paste,c(unname(components),sep="/"))
}

measurement_design <- function(data, isolate_id, measurement_id, laboratory, test_method, primary, repeat_within) {
    resolve <- function(x, alias, composite=FALSE) {
        if (is.null(x)) {
            x <- names(data)[tolower(names(data)) %in% alias]
            if (length(x)>1L) stop("Ambiguous measurement metadata; map columns explicitly.")
        }
        if (!length(x)) return(NULL)
        if (!is.character(x) || anyNA(x) || anyDuplicated(x) || !all(x %in% names(data)) ||
            (!composite && length(x)!=1L)) stop("Invalid or ambiguous measurement metadata column mapping.")
        for (v in data[x]) if (!is.atomic(v) || !is.null(dim(v))) stop("Expected scalar measurement metadata.")
        x
    }
    iso <- resolve(isolate_id,"isolate_id",TRUE)
    assay <- resolve(measurement_id,"measurement_id",TRUE)
    if (length(assay) && length(iso) && all(assay %in% iso))
        stop("The measurement key must distinguish tests within an isolate.")
    pr <- resolve(primary,character())
    if (length(pr) && (!length(iso) || !is.logical(data[[pr]])))
        stop("Supply an isolate ID and a logical predesignated primary-test flag.")
    within <- resolve(repeat_within,character(),TRUE)
    if (length(within) && !length(iso)) stop("repeat_within requires an isolate identifier.")
    list(within=within,isolate=iso,measurement=assay,lab=resolve(laboratory,"laboratory"),
         method=resolve(test_method,"test_method"),primary=pr)
}

audit_measurements <- function(imported, audit, variables, cluster, count) {
    d <- imported$data
    meta <- imported$measurement
    rows <- which(audit$selected_pair & audit$observations>0)
    audit$duplicate_of <- NA_integer_
    audit$technical_repeat <- FALSE
    audit$isolate_key <- NA_character_
    audit$measurement_key <- NA_character_
    # Retain human-readable original identifiers alongside the grouping codes.
    fields <- unique(c(meta$isolate,meta$measurement,meta$lab,meta$method,meta$primary,meta$within))
    for (field in fields) audit[[paste0("source_id_",field)]] <- d[[field]]
    if (!length(meta$isolate) && !length(meta$measurement)) {
        ambiguous <- names(d)[tolower(names(d)) %in% c("id","record_id","worksheet_row")]
        for (nm in ambiguous) if (anyDuplicated(d[[nm]][rows])) {
            stop("Repeated source identifiers in ",nm,". Map isolate_id and/or measurement_id before fitting.")
        }
        return(audit)
    }
    if (length(meta$isolate) && any(audit$observations[rows]!=1))
        stop("An isolate identifier requires individual observations; a frequency row represents several readings.")
    iso <- identity_key(d,meta$isolate,rows)
    if (length(iso)) audit$isolate_key[rows] <- iso
    if (length(meta$measurement)) {
        key <- identity_key(d,unique(c(meta$isolate,meta$measurement)),rows)
        audit$measurement_key[rows] <- key
        first <- match(key,key)
        copies <- which(first!=seq_along(rows))
        if (length(copies)) {
            # Include all analytical inputs, even when file/batch metadata differ.
            payload <- unique(c(imported$input_fields,variables,cluster,count,fields))
            same <- rep(TRUE,length(copies))
            for (nm in payload) {
                a <- d[[nm]][rows[copies]]
                b <- d[[nm]][rows[first[copies]]]
                same <- same & ((is.na(a)&is.na(b)) | (!is.na(a)&!is.na(b)&a==b))
            }
            if (any(!same)) stop("Conflicting records for a measurement key at source row(s): ",
                paste(unique(c(rows[first[copies[!same]]],rows[copies[!same]])),collapse=", "),
                ". Resolve at source; include laboratory or source in local keys.",call.=FALSE)
            j <- rows[copies]
            audit$duplicate_of[j] <- audit$row[rows[first[copies]]]
            # An explicitly excluded measurement stays excluded in every import.
            excluded <- rows[audit$stage[rows]=="user_excluded"]
            k <- rows[key %in% audit$measurement_key[excluded] & audit$stage[rows]=="eligible"]
            if (length(k)) {
                src <- excluded[match(audit$measurement_key[k],audit$measurement_key[excluded])]
                audit$stage[k] <- "user_excluded"
                audit$reason[k] <- audit$reason[src]
            }
            j <- j[audit$stage[j]=="eligible"]
            audit$stage[j] <- "duplicate_import"
            audit$reason[j] <- paste("Reimport of source row",audit$duplicate_of[j])
        }
    }
    rows <- which(audit$stage=="eligible")
    if (length(iso)) {
        key <- identity_key(d,unique(c(meta$isolate,meta$within)),rows)
        repeated <- duplicated(key) | duplicated(key,fromLast=TRUE)
        if (any(repeated) && !length(meta$primary))
            stop("Repeated isolate at source row(s): ",paste(utils::head(rows[repeated],12),collapse=", "),
                 ". Map distinct measurement IDs and a predesignated primary-test flag; or document exclusions.",
                 call.=FALSE)
        if (length(meta$primary)) {
            primary <- d[[meta$primary]][rows]
            if (anyNA(primary) || any(tapply(as.integer(primary),key,sum)!=1L))
                stop("Require exactly one predesignated primary test per retained isolate and design condition.")
            j <- rows[!primary]
            audit$technical_repeat[j] <- TRUE
            audit$stage[j] <- "technical_repeat"
            audit$reason[j] <- "Secondary determination; prespecified primary test represents the isolate."
        }
    }
    audit
}

panel_comparability <- function(imported,d,profiles,different,count) {
    if (!nrow(d) || is.null(imported$panel_column)) return(list(cells=data.frame(),note="Panel comparison unavailable."))
    meta <- imported$measurement
    group <- if (length(different)==1L) different else names(profiles)
    match_group <- function(i) Reduce(`&`,lapply(group,function(v)
        d[[v]] %in% profiles[[v]][i]))
    grids <- lapply(imported$panels,function(x) paste(format(x,trim=TRUE,scientific=FALSE,digits=15),collapse=", "))
    field <- function(col) {
        if (is.null(col)) return(rep("unrecorded",nrow(d)))
        x <- as.character(d[[col]])
        x[is.na(x)|!nzchar(trimws(x))] <- "unrecorded"
        x
    }
    panel <- as.character(d[[imported$panel_column]])
    records <- data.frame(panel=panel,wells_mg_L=unname(unlist(grids[panel])),laboratory=field(meta$lab),
        test_method=field(meta$method),stringsAsFactors=FALSE)
    w <- frequency_counts(if (!is.null(count)) d[[count]],nrow(d))
    cells <- lapply(1:2,function(i) {
        at <- which(match_group(i))
        if (!length(at)) return(NULL)
        z <- stats::aggregate(list(n=w[at]),records[at,,drop=FALSE],sum)
        data.frame(profile=c("reference","comparison")[i],z)
    })
    tab <- do.call(rbind,cells)
    if (any(vapply(cells,is.null,logical(1)))) return(list(cells=tab,note="Panel comparison unavailable for an unobserved group."))
    sides <- function(col) lapply(cells,function(x) unique(x[[col]]))
    g <- sides("wells_mg_L")
    labels <- sides("panel")
    msg <- if (setequal(g[[1]],g[[2]])) {
        if (setequal(labels[[1]],labels[[2]])) "Same tested concentrations in both groups"
        else "Panel versions differ with the same tested concentrations"
    } else paste0("Tested grids differ (reference / comparison, mg/L): ",
                  paste(g[[1]],collapse=" | ")," / ",paste(g[[2]],collapse=" | "))
    if (!length(intersect(labels[[1]],labels[[2]]))) msg <- paste(msg,"no shared panel version",sep="; ")
    methods <- sides("test_method")
    if ("unrecorded" %in% unlist(methods)) msg <- paste(msg,"test method incompletely documented",sep="; ")
    else if (!setequal(methods[[1]],methods[[2]])) msg <- paste(msg,"test methods differ between groups",sep="; ")
    else msg <- paste(msg,paste(unlist(methods[[1]]),collapse=", "),sep="; ")
    list(cells=tab,note=msg)
}
