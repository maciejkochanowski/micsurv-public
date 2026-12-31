# Panel concentrations are expressed in mg/L. The input columns stay untouched.
import_mic_table <- function(data, panels, value, panel, operator=NULL, unit=NULL,
                             default_unit=NULL, source=c("generic","FDA"),
                             ge=c("error","previous"), ge_reference=NULL, by=panel, count=NULL,
                             isolate_id=NULL, measurement_id=NULL, laboratory=NULL,
                             test_method=NULL, primary=NULL, repeat_within=NULL,
                             antibiotic_col=NULL, ge_panel_wide=FALSE) {
    source <- match.arg(source)
    ge <- match.arg(ge)
    if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)))
        stop("Supply a nonempty laboratory data frame with unique column names.")
    if (!is.list(panels) || !length(panels) || is.null(names(panels)) ||
        anyNA(names(panels)) || any(!nzchar(names(panels))) || anyDuplicated(names(panels)))
        stop("Supply a named list of distinct panel IDs and concentration grids in mg/L.")
    validate_panels(unname(panels),length(panels))
    column <- function(name) {
        if (!is.character(name) || length(name)!=1L || is.na(name) || !name %in% names(data))
            stop("Unknown or invalid input column: ",paste(name,collapse=", "))
        v <- data[[name]]
        if (!is.atomic(v) || !is.null(dim(v))) stop("Expected an atomic column: ",name)
        v
    }
    if (any(c(".mic_row","bounds") %in% names(data))) stop("Reserved output column: .mic_row or bounds.")
    if (length(by) && (!is.character(by) || anyDuplicated(by) || !all(by %in% names(data))))
        stop("by must specify distinct grouping columns.")
    if (length(intersect(by,c("cells","observations","valid","left","right","interval","invalid","missing",
                               "frac_left","frac_right","frac_interval"))))
        stop("A grouping column conflicts with a summary column.")
    if (is.null(unit)==is.null(default_unit)) stop("Specify a unit column or a single default_unit.")
    if (!is.null(default_unit) && (!is.character(default_unit) || length(default_unit)!=1L))
        stop("default_unit must be a single unit label.")
    freq <- frequency_counts(if (!is.null(count)) column(count),nrow(data))
    raw <- as.character(column(value))
    id <- as.character(column(panel))
    units <- if (is.null(unit)) rep(default_unit,nrow(data)) else as.character(column(unit))
    raw_op <- if (is.null(operator)) rep("",nrow(data)) else as.character(column(operator))
    # Extract at most one sign from a combined reading.
    val <- trimws(raw)
    pat <- "^(<=|>=|[=<>\u2264\u2265])"
    inline <- !is.na(val) & grepl(pat,val,perl=TRUE)
    sign <- trimws(raw_op)
    separate <- !is.na(sign) & nzchar(sign)
    sign[inline & !separate] <- sub(paste0(pat,".*$"),"\\1",val[inline & !separate],perl=TRUE)
    val[inline] <- trimws(sub(pat,"",val[inline],perl=TRUE))
    sign <- gsub("\u2265",">=",gsub("\u2264","<=",sign,fixed=TRUE),fixed=TRUE)
    wh <- seq_len(nrow(data))
    problems <- list()
    flag <- function(bad, reason) {
        rows <- which(bad)
        if (length(rows)) problems[[length(problems)+1L]] <<- data.frame(
            row=rows,panel_id=id[rows],raw_value=raw[rows],raw_operator=raw_op[rows],
            raw_unit=units[rows],reason=reason,stringsAsFactors=FALSE)
    }
    flag(!id %in% names(panels),"unknown_panel")
    flag(!trimws(units) %in% mic_units(),"unsupported_unit")
    flag(inline & separate,"two_operator_fields")
    flag(is.na(sign) & !inline,"missing_operator")
    flag(!is.na(sign) & !sign %in% c("","=",">","<=",">="),"unsupported_operator")
    flag(sign=="=" & source!="FDA","undocumented_equal")
    normalized <- sign
    normalized[sign %in% "="] <- ""
    measurement <- measurement_design(data,isolate_id,measurement_id,laboratory,test_method,primary,repeat_within)
    candidates <- which(sign == ">=")
    if (!is.null(antibiotic_col) || (ge == "previous" && !is.null(ge_reference)))
        antibiotic_col <- antibiotic_column(data, antibiotic_col, TRUE)
    decision <- match_ge_rules(data, panels, id, val, candidates, ge, ge_reference,
                               antibiotic_col, measurement, ge_panel_wide)
    flag(wh %in% decision$row[decision$status == "ambiguous_ge"], "ambiguous_ge")
    flag(wh %in% decision$row[decision$status == "conflicting_ge_rules"], "conflicting_ge_rules")
    empty <- is.na(val) | !nzchar(val)
    flag(empty,"missing_value")
    # Guard against a second embedded sign before passing to the interval parser.
    flag(!empty & grepl(pat,val,perl=TRUE),"two_operators")
    label <- paste0(normalized,val)
    panels <- one_label(panels)
    known <- which(id %in% names(panels) & !is.na(normalized) & !empty)
    bounds <- mic_to_interval(rep(NA_character_,nrow(data)),invalid="report")
    if (length(known)) {
        parsed <- mic_to_interval(label[known],panel=unname(panels[id[known]]),ge="previous",invalid="report")
        bounds[known,] <- parsed
        for (issue in unique(stats::na.omit(parsed$issue))) {
            flag(wh %in% known[which(parsed$issue==issue)],issue)
        }
    }
    bounds$raw <- ifelse(separate,paste0(raw_op,raw),raw)
    issues <- data.frame(row=integer(),panel_id=character(),raw_value=character(),
                         raw_operator=character(),raw_unit=character(),reason=character(),explanation=character())
    if (length(problems)) {
        issues <- do.call(rbind,problems)
        issues <- issues[order(issues$row),,drop=FALSE]
        rownames(issues) <- NULL
        issues$explanation <- import_reason(issues$reason)
        invalid <- unique(issues$row[issues$reason!="missing_value"])
        bounds$censoring[invalid] <- "invalid"
        bounds$issue[invalid] <- issues$reason[match(invalid,issues$row)]
        bounds$left[invalid] <- bounds$right[invalid] <- NA_real_
    }
    keys <- lapply(by,function(k) {v <- column(k); match(v,unique(v))})
    # Preserve missing IDs for audit. Matching keys use native values,
    # even when two distinct doubles print as the same group.
    group_audit <- data.frame(field=by,
        levels=vapply(by,function(k) length(unique(column(k)[!is.na(column(k))])),integer(1)),
        missing=vapply(by,function(k) sum(is.na(column(k))),integer(1)),
        display_collision=vapply(by,function(k) {
            v <- unique(column(k))
            is.numeric(v) && anyDuplicated(as.character(v))>0L
        },logical(1)),row.names=NULL)
    groups <- if (length(keys)) do.call(paste,keys) else rep("all",nrow(data))
    parts <- lapply(split(wh,factor(groups,levels=unique(groups))),function(i) {
        cats <- c("left","interval","right","missing","invalid")
        n <- vapply(cats,function(s) sum(freq[i][bounds$censoring[i]==s]),numeric(1))
        valid <- sum(n[1:3])
        out <- data.frame(cells=length(i), observations=sum(freq[i]),valid=valid,as.list(n))
        out[paste0("frac_",cats[1:3])] <- as.list(if (valid>0) n[1:3]/valid else rep(NA_real_,3))
        cbind(data[i[1L],by,drop=FALSE],out)
    })
    summary <- do.call(rbind,parts)
    rownames(summary) <- NULL
    decision$raw_value <- raw[candidates]
    decision$raw_operator <- raw_op[candidates]
    decision$raw_unit <- units[candidates]
    decision$left <- bounds$left[candidates]
    decision$right <- bounds$right[candidates]
    bad <- !is.na(bounds$issue[candidates])
    decision$status[bad] <- bounds$issue[candidates][bad]
    data$.mic_row <- wh
    data$bounds <- bounds
    attr(data,"mic_outcome_fields") <- unique(c(value,operator))
    # Count isolates, not rows: one row of a count table stands for several
    first <- issues[!duplicated(issues$row) & !issues$row %in% issues$row[issues$reason=="missing_value"],,drop=FALSE]
    if (nrow(first)) {
        why <- vapply(unique(first$explanation),function(e) sprintf("%s (row%s %s)",e,if (sum(first$explanation==e)>1L) "s" else "",
            shown_rows(first$row[first$explanation==e])),character(1))
        lost <- sum(freq[first$row])
        warning(if (is.null(count)) sprintf("%d of %d MIC results could not be read: ",nrow(first),nrow(data)) else
            if (lost==0) sprintf("%d of %d rows could not be read, but %s for 0 isolates: ",nrow(first),nrow(data),
                                 if (nrow(first)==1L) "it stands" else "they stand") else
            sprintf("%s of %s (%d of %d rows) could not be read: ",pw_number(lost),pw_isolates(sum(freq)),
                    nrow(first),nrow(data)),paste(why,collapse="; "),". See problems in the result.",call.=FALSE)
    }
    structure(list(data=data,problems=issues,summary=structure(summary,class=c("mic_import_summary","data.frame")),group_audit=group_audit,panels=panels,source=source,ge=ge,
         ge_reference=ge_reference, ge_audit=decision, ge_panel_wide=ge_panel_wide, default_unit=default_unit,count_column=count,measurement=measurement,
         outcome_fields=unique(c(value,operator)),
         panel_column=panel,antibiotic_col=antibiotic_col,input_fields=unique(c(value,panel,operator,unit))),
         class=c("mic_import","list"))
}

# The reason codes serve programs; the reader of a warning gets words.
import_reason <- function(code) unname(c(
    unknown_panel="the plate is not in the list of plates",
    unsupported_unit="the unit is not mg/L or an equal unit",
    two_operator_fields="a sign both in the MIC and in the column of signs",
    missing_operator="the sign is missing",
    unsupported_operator="a sign that cannot be interpreted (only <=, > and =)",
    undocumented_equal="the sign = needs source=\"FDA\"",
    ambiguous_ge="the sign >= is ambiguous without a rule of the laboratory",
    conflicting_ge_rules="two rules for the sign >= contradict each other",
    missing_value="no MIC was recorded",
    two_operators="two signs in one MIC",
    off_panel="a concentration that is not on the plate",
    no_previous=">= the lowest concentration has no lower concentration on the plate",
    panel_required="the concentrations of the plate are needed",
    bounds_precision="the concentrations are too close to be told apart",
    invalid_format="the text is not an MIC",
    nonpositive_or_nonfinite="the MIC must be a number above 0")[code])

shown_rows <- function(rows) paste0(paste(utils::head(rows,5L),collapse=", "),if (length(rows)>5L) " and others")

print.mic_import <- function(x, ...) {
    s <- as.data.frame(x$summary)
    thing <- if (is.null(x$count_column)) "MIC result" else "isolate"
    total <- sum(s$observations)
    valid <- sum(s$valid)
    plates <- length(unique(stats::na.omit(as.character(x$data[[x$panel_column]]))))
    inside <- sum(s$interval)
    place <- paste(if (is.null(x$count_column)) {if (inside<=1) "lies" else "lie"} else
        if (inside<=1) "has an MIC" else "have an MIC","inside the tested range of the plate")
    # Limits are mentioned only if an isolate has one
    first <- if (valid==0) paste("No",thing,if (is.null(x$count_column)) "is readable." else "has a readable MIC.") else
        if (inside==valid) paste0(if (valid==1) paste("The only",thing) else paste0("All ",pw_number(valid)," ",thing,"s")," ",place,".") else
        if (inside==0) paste0(if (valid==1) paste("The only",thing,"does not") else paste0("None of the ",pw_number(valid)," ",thing,"s"),
            " ",if (valid==1) sub("^lies","lie",sub("^has","have",place)) else place,"; only a limit is known (<= or >).") else
        paste0(pw_number(inside)," of ",pw_number(valid)," ",thing,"s (",pw_percent(100*inside/valid),") ",place,
               "; for the others only a limit is known (<= or >).")
    pw_say(first," The table has ",nrow(x$data)," row",if (nrow(x$data)!=1L) "s"," and ",plates," plate",if (plates!=1L) "s",".")
    empty <- length(unique(x$problems$row))
    bad <- total-valid
    if (bad>0) {
        n <- c(if (sum(s$invalid)>0) paste(pw_number(sum(s$invalid)),"could not be read"),
               if (sum(s$missing)>0) paste(pw_number(sum(s$missing)),if (is.null(x$count_column)) {
                   if (sum(s$missing)==1) "is missing" else "are missing"} else
                   if (sum(s$missing)==1) "has no MIC" else "have no MIC"))
        # The reports stop at such rows, they do not drop them
        pw_say("Of ",pw_number(total)," ",thing,if (total!=1) "s",", ",pw_list(n),". Correct these rows, or exclude them with a reason ",
               "(argument exclude of the reports), before groups are compared.")
    } else if (empty) {
        pw_say(empty,if (empty==1L) " row" else " rows"," without a readable MIC ",if (empty==1L) "stands" else "stand"," for 0 isolates.")
    } else pw_say("No MIC is missing or unreadable.")
    cat("\n")
    print(x$summary,...)
    p <- x$problems
    p <- p[!duplicated(p$row),,drop=FALSE]
    if (nrow(p)) {
        cat("\n")
        n <- if (!is.null(x$count_column)) x$data[[x$count_column]][p$row]
        value <- ifelse(is.na(p$raw_value) | !nzchar(p$raw_value),"no value",
                        paste0("\"",ifelse(is.na(p$raw_operator),"",p$raw_operator),p$raw_value,"\""))
        for (i in seq_len(min(nrow(p),10L)))
            pw_say("row ",p$row[i],": ",value[i]," on plate ",p$panel_id[i],if (!is.null(n)) paste0(" (",pw_isolates(n[i]),")"),
                   " - ",import_reason(p$reason[i]))
        if (nrow(p)>10L) pw_say(nrow(p)-10L," more rows are in problems.")
    }
    invisible(x)
}

print.mic_import_summary <- function(x, ..., row.names=FALSE) {
    fixed <- c("cells","observations","valid","left","interval","right","missing","invalid",
               "frac_left","frac_interval","frac_right")
    # Columns or rows chosen by the user are shown as a plain table
    if (!all(fixed %in% names(x)) || !nrow(x)) {
        print(as.data.frame(x),...,row.names=row.names)
        return(invisible(x))
    }
    d <- as.data.frame(x)
    share <- function(k) vapply(seq_len(nrow(d)),function(i) pw_share(d[[k]][i],d$valid[i]),character(1))
    pw_table(pw_columns(c(as.list(d[setdiff(names(d),fixed)]),list(rows=d$cells,isolates=pw_number(d$observations),
        "at or below lowest"=share("left"),"inside range"=share("interval"),"above highest"=share("right")),
        if (any(d$missing>0)) list("no MIC"=pw_number(d$missing)),
        if (any(d$invalid>0)) list(unreadable=pw_number(d$invalid)))),...)
    pw_say("Isolates with an MIC at or below the lowest concentration of the plate (<=), inside its tested range, and above the ",
        "highest concentration (>); percentages of the isolates with a readable MIC. Without a count column every row counts as one isolate.")
    invisible(x)
}

# Plates that write one twofold dilution differently (0.12 and 0.125) get one
# value for it, the one that most of them write, so that the laboratories are
# compared at the same concentrations.
one_label <- function(panels) {
    v <- unlist(panels, use.names = FALSE)
    key <- canonical_dilution(v)
    to <- vapply(split(v, key), function(x) {
        u <- unique(x)
        u[which.max(tabulate(match(x, u), length(u)))]
    }, numeric(1))
    lapply(panels, function(p) {
        k <- canonical_dilution(p)
        if (anyDuplicated(k)) p else unname(to[match(k, as.numeric(names(to)))])
    })
}

# One decision per >= source row. A rule is valid only on its recorded dilution grid.
match_ge_rules <- function(data, panels, id, val, rows, ge, rules, drug_col, measurement, panel_wide) {
    if (!is.logical(panel_wide) || length(panel_wide) != 1L || is.na(panel_wide))
        stop("ge_panel_wide must be TRUE or FALSE.")
    reading <- parse_readings(val[rows])
    drug <- if (is.null(drug_col)) rep(NA_character_, nrow(data)) else
        trimws(as.character(data[[drug_col]]))
    audit <- data.frame(row=rows, panel_id=id[rows], operator=rep(">=",length(rows)),
        antibiotic=drug[rows], mg_L=reading$value, sop=rep(NA_character_,length(rows)), revision=rep(NA_character_,length(rows)),
        status=rep("ambiguous_ge",length(rows)), stringsAsFactors=FALSE)
    if (ge != "previous" || is.null(rules)) return(audit)
    if (is.character(rules)) {
        if (is.null(names(rules))) {
            if (length(rules) != 1L) stop("Name panel-specific documentation references.")
            ref <- rep(rules, length(rows))
        } else {
            if (anyDuplicated(names(rules)) || !all(names(rules) %in% names(panels)))
                stop("Invalid panel IDs in ge_reference.")
            ref <- unname(rules[id[rows]])
        }
        if (panel_wide) {
            # A historical panel-only reference cannot distinguish two drugs on one plate.
            single_drug <- vapply(split(drug, id), function(x)
                !anyNA(x) && all(nzchar(x)) && length(unique(x)) == 1L, logical(1))
            matched <- !is.na(ref) & nzchar(trimws(ref)) & id[rows] %in% names(single_drug)[single_drug]
            audit$sop[matched] <- ref[matched]
            audit$status[matched] <- "documented_panel_wide"
        }
        return(audit)
    }
    required <- c("panel_id","mg_L","sop","revision")
    optional <- c("antibiotic","laboratory","test_method")
    if (!is.data.frame(rules) || !all(required %in% names(rules)) ||
        anyDuplicated(names(rules)) || !all(names(rules) %in% c(required,optional)) || panel_wide)
        stop("Use a scoped ge_reference table with panel_id, mg_L, sop and revision.")
    for (field in setdiff(names(rules),"mg_L")) {
        x <- rules[[field]]
        if (!is.atomic(x) || !is.null(dim(x)) || anyNA(x) || any(!nzchar(trimws(as.character(x)))))
            stop("Missing or invalid ge_reference value in ", field, ".")
        rules[[field]] <- trimws(as.character(x))
    }
    if (!all(rules$panel_id %in% names(panels)) || !is_numeric_vector(rules$mg_L) ||
        any(!is.finite(rules$mg_L)) || any(rules$mg_L <= 0))
        stop("Each rule needs a known panel and a positive tested concentration in mg/L.")
    fields <- list(laboratory=measurement$lab,test_method=measurement$method)
    fields <- fields[intersect(names(fields),names(rules))]
    if (any(lengths(fields) != 1L)) stop("Map each source column used to scope ge_reference.")
    hits <- integer(length(rows))
    for (i in seq_len(nrow(rules))) {
        grid <- panels[[rules$panel_id[i]]]
        target <- panel_position(rules$mg_L[i],grid)
        if (is.na(target) || target == 1L) stop("The rule must name a tested well with a predecessor.")
        if (!"antibiotic" %in% names(rules) || is.null(drug_col)) next
        eligible <- which(audit$panel_id == rules$panel_id[i] & audit$antibiotic == rules$antibiotic[i] &
                          is.na(reading$issue) & !reading$missing)
        for (f in names(fields)) {
            value <- trimws(as.character(data[[fields[[f]]]][rows[eligible]]))
            eligible <- eligible[which(value == rules[[f]][i])]
        }
        position <- vapply(audit$mg_L[eligible],panel_position,integer(1),grid=grid)
        matched <- eligible[which(position == target)]
        hits[matched] <- hits[matched]+1L
        audit$sop[matched] <- rules$sop[i]
        audit$revision[matched] <- rules$revision[i]
    }
    audit$status[hits == 1L] <- "documented"
    audit$status[hits > 1L] <- "conflicting_ge_rules"
    audit$sop[hits > 1L] <- audit$revision[hits > 1L] <- NA_character_
    audit
}

# Old saved imports may hold an accepted boundary without a recorded source drug.
unverified_ge_rows <- function(imported, eligible, drug_col) {
    if (!identical(imported$ge, "previous")) return(integer())
    d <- imported$data
    decisions <- imported$ge_audit
    if (is.null(decisions)) {
        previous <- grepl("^(>=|\u2265)", trimws(d$bounds$raw)) & !is.na(d$bounds$left)
        return(intersect(eligible, d$.mic_row[previous]))
    }
    applied <- decisions[decisions$row %in% eligible &
        decisions$status %in% c("documented", "documented_panel_wide"), , drop=FALSE]
    if (!nrow(applied)) return(integer())
    at <- match(applied$row, d$.mic_row)
    if ("antibiotic" %in% names(applied)) {
        if (is.null(drug_col)) return(applied$row)
        drug <- trimws(as.character(d[[drug_col]][at]))
        return(applied$row[is.na(drug) | is.na(applied$antibiotic) | drug != applied$antibiotic])
    }
    # Replay scoped 0.4.9 decisions against the original rows and the report mapping.
    values <- rep(NA_real_, nrow(d))
    values[at] <- applied$mg_L
    checked <- match_ge_rules(d, imported$panels, as.character(d[[imported$panel_column]]),
        values, at, imported$ge, imported$ge_reference, drug_col, imported$measurement,
        isTRUE(imported$ge_panel_wide))
    same_rule <- checked$status == applied$status & checked$sop == applied$sop &
        (applied$status == "documented_panel_wide" | checked$revision == applied$revision)
    applied$row[!(same_rule %in% TRUE)]
}
