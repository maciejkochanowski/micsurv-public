# From a file of a laboratory to import_mic_table(): the file is read so that no row is lost without a message.
# The app and the R code that it writes call read_mic_table(), so both read a file in the same way.

# A text file in UTF-8, whatever its encoding was: UTF-8 and UTF-16 are recognised, any other file is read as encoding.
mic_utf8_copy <- function(path, encoding) {
    raw <- readBin(path, "raw", file.size(path))
    if (!length(raw)) stop("The file ", basename(path), " is empty.", call. = FALSE)
    start <- function(...) length(raw) >= length(c(...)) && all(raw[seq_along(c(...))] == as.raw(c(...)))
    from <- NULL
    if (start(0xEF, 0xBB, 0xBF)) raw <- raw[-(1:3)]
    else if (start(0xFF, 0xFE)) { raw <- raw[-(1:2)]; from <- "UTF-16LE" }
    else if (start(0xFE, 0xFF)) { raw <- raw[-(1:2)]; from <- "UTF-16BE" }
    if (is.null(from) && any(raw == as.raw(0))) stop("The file ", basename(path), " is not a text file or an Excel workbook.", call. = FALSE)
    text <- if (is.null(from)) rawToChar(raw)
    if (is.null(from) && !validUTF8(text)) from <- encoding
    if (!is.null(from)) {
        text <- iconv(list(raw), from, "UTF-8")
        if (is.na(text)) stop("The characters of ", basename(path), " could not be read as ", from, "; name its encoding in encoding.", call. = FALSE)
    }
    text <- gsub("\r\n?", "\n", text, useBytes = TRUE)
    out <- tempfile(fileext = ".txt")
    con <- file(out, "wb")
    on.exit(close(con))
    writeBin(charToRaw(text), con)
    if (raw[length(raw)] != as.raw(10) || !is.null(from)) writeBin(as.raw(10), con)
    out
}

# One table of text cells from a CSV, semicolon or tab separated file or an Excel workbook.
mic_read_file <- function(path, sheet = 1, encoding = "windows-1250") {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path))
        stop("The file ", paste(path, collapse = ", "), " was not found.", call. = FALSE)
    if (grepl("[.]xls[xm]?$", path, ignore.case = TRUE)) {
        if (!requireNamespace("readxl", quietly = TRUE))
            stop("Reading an Excel workbook needs the package readxl: install.packages(\"readxl\").", call. = FALSE)
        d <- as.data.frame(readxl::read_excel(path, sheet = sheet, col_types = "text", .name_repair = "minimal"),
                           stringsAsFactors = FALSE, check.names = FALSE)
        # Excel holds 0.06 as the nearest binary number: show the number that was typed
        d[] <- lapply(d, function(v) {
            num <- suppressWarnings(as.numeric(v))
            k <- !is.na(num) & grepl("[.eE]", v)
            v[k] <- vapply(num[k], function(z) format(z, digits = 12, scientific = FALSE, trim = TRUE), "")
            v
        })
    } else {
        copy <- mic_utf8_copy(path, encoding)
        on.exit(unlink(copy))
        first <- readLines(copy, n = 2L, warn = FALSE, encoding = "UTF-8")
        skip <- 0L
        sep <- NULL
        if (grepl("^sep=.$", first[1L])) { sep <- substring(first[1L], 5L); skip <- 1L; first <- first[-1L] }
        if (is.null(sep)) {
            head <- gsub("\"[^\"]*\"", "", first[1L])
            n <- vapply(c("\t", ";", ","), function(s) lengths(regmatches(head, gregexpr(s, head, fixed = TRUE))), 1L)
            sep <- if (any(n > 0L)) names(n)[which.max(n)] else ","
        }
        fields <- utils::count.fields(copy, sep = sep, quote = "\"", skip = skip, blank.lines.skip = FALSE, comment.char = "")
        if (is.na(fields[length(fields)])) stop("The file ", basename(path), " ends inside a quoted text: a quotation mark is not closed.", call. = FALSE)
        long <- which(fields > fields[1L])
        if (length(long)) stop(sprintf("Line %d of %s has %d columns, but the first line names %d. A decimal comma in a file separated by commas must stand in quotation marks.",
                                       long[1L] + skip, basename(path), fields[long[1L]], fields[1L]), call. = FALSE)
        d <- withCallingHandlers(utils::read.table(copy, header = TRUE, sep = sep, quote = "\"", colClasses = "character", check.names = FALSE,
                                                   fill = TRUE, comment.char = "", encoding = "UTF-8", skip = skip,
                                                   na.strings = character(), blank.lines.skip = TRUE),
                                 warning = function(w) stop("The file ", basename(path), " could not be read: ", if (grepl("incomplete|EOF", conditionMessage(w))) "a quotation mark is not closed." else conditionMessage(w), call. = FALSE))
        # a cell that holds a whole line of the file: two quotation marks left open have swallowed the rows between them
        commas <- function(v) lengths(regmatches(v, gregexpr(sep, v, fixed = TRUE)))
        if (any(vapply(d, function(v) any(grepl("\n", v, fixed = TRUE) & commas(v) >= ncol(d) - 1L & ncol(d) > 1L), TRUE)))
            stop("The file ", basename(path), " could not be read: a quotation mark is not closed.", call. = FALSE)
    }
    mic_text_table(d, basename(path))
}

# Trimmed text; the work is done on bytes, so that it does not depend on the locale.
mic_trim <- function(v) {
    v <- enc2utf8(as.character(v))
    v <- gsub("^[ \t\r\n]+|[ \t\r\n]+$", "", gsub("\u00a0", " ", v, fixed = TRUE, useBytes = TRUE), useBytes = TRUE)
    Encoding(v) <- "UTF-8"
    v
}

# Cells as trimmed text, empty cells as NA, without rows and columns that hold nothing.
mic_text_table <- function(d, what = "the table") {
    d[] <- lapply(d, function(v) { v <- mic_trim(v); v[!is.na(v) & (v == "" | v == "NA")] <- NA_character_; v })
    names(d) <- mic_trim(names(d))
    named <- !is.na(names(d)) & nzchar(names(d))
    hold <- vapply(d, function(v) any(!is.na(v)), TRUE)
    if (any(!named & hold)) stop("A column of ", what, " has no name in the first row.", call. = FALSE)
    d <- d[named]
    if (anyDuplicated(names(d))) stop("Two columns of ", what, " have the name ", names(d)[anyDuplicated(names(d))], ".", call. = FALSE)
    d <- d[rowSums(!is.na(d)) > 0L, , drop = FALSE]
    if (!nrow(d)) stop("There is no data in ", what, ".", call. = FALSE)
    rownames(d) <- NULL
    d
}

# The numbers in one cell, such as "0.25 0.5 1", "0.25, 0.5, 1" or "0,25; 0,5; 1".
mic_cell_numbers <- function(s) {
    s <- trimws(s)
    if (grepl("[[:space:];]", s)) s <- gsub("([0-9]),([0-9])", "\\1.\\2", s)
    suppressWarnings(as.numeric(strsplit(s, "[[:space:];,]+")[[1L]]))
}

# The tested concentrations as a table with plate, antibiotic (NA: every antibiotic of the plate) and mg_L.
mic_plate_table <- function(plates, sheet, encoding) {
    p <- if (is.character(plates)) mic_read_file(plates, sheet, encoding) else mic_text_table(plates, "the table of plates")
    low <- gsub("[^a-z]+", "_", tolower(names(p)))
    find <- function(wanted) { k <- which(low %in% wanted); if (length(k)) p[[k[1L]]] }
    mg <- find(c("mg_l", "concentration", "conc"))
    if (is.null(mg)) stop("The table of plates needs the column mg_L with the tested concentrations, and plate when there are several plates.", call. = FALSE)
    plate <- find(c("plate", "panel", "panel_id")); drug <- find(c("antibiotic", "antimicrobial", "drug", "agent"))
    out <- data.frame(plate = if (is.null(plate)) rep("plate", nrow(p)) else plate, antibiotic = if (is.null(drug)) rep(NA_character_, nrow(p)) else drug, stringsAsFactors = FALSE)
    num <- lapply(mg, function(v) if (is.na(v)) NA_real_ else if (grepl("^[0-9]+,[0-9]+$", v)) as.numeric(sub(",", ".", v, fixed = TRUE)) else mic_cell_numbers(v))
    bad <- which(vapply(num, function(v) anyNA(v) || any(!is.finite(v) | v <= 0), TRUE) | is.na(out$plate))
    if (length(bad)) stop(sprintf("Row %d of the table of plates does not give a plate and a concentration in mg/L: %s.", bad[1L], paste(stats::na.omit(unlist(p[bad[1L], ])), collapse = ", ")),
                          call. = FALSE)
    out <- out[rep(seq_along(num), lengths(num)), , drop = FALSE]
    out$mg_L <- unlist(num)
    rownames(out) <- NULL
    out
}

# The signs < and >= at the ends of a plate. "<0.25" where 0.25 mg/L is the lowest concentration is read as <=0.25: that
# range holds the MIC whether the sign means below or at most. ">=8", read only on request, means growth at every
# concentration below 8 mg/L: above the highest one tested below it. The text of the file is kept in mic_as_recorded.
mic_end_signs <- function(d, grid, value, panel, operator, ge) {
    text <- if (is.null(operator)) d[[value]] else paste0(d[[operator]], d[[value]])
    number <- suppressWarnings(as.numeric(sub(",", ".", sub("^ *[<>]=? *([0-9]+([.,][0-9]+)?).*$", "\\1", text), fixed = TRUE)))
    on <- !is.na(number) & number > 0 & !is.na(d[[value]]) & d[[panel]] %in% names(grid)
    plate <- as.character(d[[panel]])
    end <- function(i, which) vapply(plate[i], function(p) which(grid[[p]]), 1)
    low <- which(on & grepl("^ *< *[0-9]", text))
    low <- low[abs(log2(number[low] / end(low, min))) < .1]
    high <- if (ge == "previous") which(on & grepl("^ *>= *[0-9]", text)) else integer()
    below <- vapply(high, function(i) { lower <- grid[[plate[i]]][log2(grid[[plate[i]]] / number[i]) < -.1]; if (length(lower)) max(lower) else NA_real_ }, 1)
    # only where the concentration is the last one of the plate or the next dilution above it
    steps <- log2(number[high] / end(high, max))
    ok <- !is.na(below) & (abs(steps) < .1 | abs(steps - 1) < .1)
    high <- high[ok]; below <- below[ok]
    if (!length(low) && !length(high)) return(d)
    if ("mic_as_recorded" %in% names(d)) stop("The data may not hold a column named mic_as_recorded: results with the sign < or >= are kept there.", call. = FALSE)
    d$mic_as_recorded <- text
    write <- function(i, sign, v) {
        v <- vapply(v, function(z) format(z, scientific = FALSE, digits = 12), "")
        if (is.null(operator)) d[[value]][i] <<- paste0(sign, v) else { d[[operator]][i] <<- rep(sign, length(i)); d[[value]][i] <<- v }
    }
    if (length(low)) write(low, "<=", number[low])
    if (length(high)) write(high, ">", below)
    d
}

read_mic_table <- function(file, plates = NULL, value = "mic", panel = NULL, antibiotic = NULL, laboratory = NULL, count = NULL,
                           operator = NULL, wide = NULL, sheet = 1, plate_sheet = 1, encoding = "windows-1250", ge = c("error", "previous")) {
    ge <- match.arg(ge)
    d <- if (is.data.frame(file)) mic_text_table(file) else mic_read_file(file, sheet, encoding)
    need <- function(name, what) if (!is.null(name) && (!is.character(name) || length(name) != 1L || !name %in% names(d)))
        stop(sprintf("%s: there is no column %s. The columns are %s.", what, paste(name, collapse = ", "), paste(names(d), collapse = ", ")), call. = FALSE)
    need(panel, "panel"); need(laboratory, "laboratory"); need(count, "count"); need(operator, "operator")
    if (!is.null(wide)) {
        # one column per antibiotic: one row per isolate and antibiotic; an empty cell means not tested
        if (!is.character(wide) || !length(wide) || !all(wide %in% names(d))) stop("wide must name the columns that hold the MICs of one antibiotic each.", call. = FALSE)
        if (!is.null(operator)) stop("operator is used with one column of MICs, not with wide.", call. = FALSE)
        if (any(c("antibiotic", "mic") %in% setdiff(names(d), wide))) stop("With wide, the other columns may not be named antibiotic or mic.", call. = FALSE)
        keep <- d[setdiff(names(d), wide)]
        d <- do.call(rbind, lapply(wide, function(w) { k <- !is.na(d[[w]]); cbind(keep[k, , drop = FALSE], antibiotic = rep(w, sum(k)), mic = d[[w]][k], stringsAsFactors = FALSE) }))
        if (!nrow(d)) stop("The columns named in wide hold no MIC.", call. = FALSE)
        rownames(d) <- NULL
        value <- "mic"; antibiotic <- "antibiotic"
    }
    need(value, "value"); need(antibiotic, "antibiotic")
    if (!is.null(count)) {
        n <- suppressWarnings(as.numeric(d[[count]]))
        bad <- which(is.na(n) | n < 0 | n != floor(n))
        if (length(bad)) stop(sprintf("The column %s must hold whole numbers of isolates; row %d of the data has %s.", count, bad[1L],
                                      if (is.na(d[[count]][bad[1L]])) "none" else d[[count]][bad[1L]]), call. = FALSE)
        d[[count]] <- as.integer(n)
    }
    if (!is.null(operator)) { s <- d[[operator]]; s[is.na(s) | s == "="] <- ""; d[[operator]] <- s }

    # the signs as ASCII, so that they are read the same in every locale
    for (k in c(value, operator)) {
        v <- gsub("\u2265", ">=", gsub("\u2264", "<=", d[[k]], fixed = TRUE, useBytes = TRUE), fixed = TRUE, useBytes = TRUE)
        Encoding(v) <- "UTF-8"
        d[[k]] <- v
    }

    if (is.null(plates)) {
        if (is.null(panel)) stop("Give the tested concentrations: in plates, or as a list in the column named in panel.", call. = FALSE)
        ids <- unique(stats::na.omit(d[[panel]]))
        grid <- lapply(stats::setNames(nm = ids), mic_cell_numbers)
        bad <- names(grid)[vapply(grid, function(v) !length(v) || anyNA(v) || any(!is.finite(v) | v <= 0), TRUE)]
        if (length(bad)) stop(sprintf("The plate %s does not list concentrations. Give a table of plates with the columns plate and mg_L.", bad[1L]), call. = FALSE)
    } else if (is.list(plates) && !is.data.frame(plates)) {
        grid <- plates
        if (is.null(panel)) stop("panel must name the column of plates.", call. = FALSE)
    } else {
        p <- mic_plate_table(plates, plate_sheet, encoding)
        if (is.null(panel)) {
            if (length(unique(p$plate)) > 1L) stop("The table of plates holds several plates: name the column of plates in panel.", call. = FALSE)
            panel <- "plate_used"
            d[[panel]] <- p$plate[1L]
        }
        if (any(!is.na(p$antibiotic))) {
            # the tested range depends on the antibiotic: one grid per plate and antibiotic
            if (is.null(antibiotic)) stop("The table of plates gives concentrations per antibiotic: name the column of antibiotics in antibiotic.", call. = FALSE)
            plate <- d[[panel]]; drug <- d[[antibiotic]]
            used <- unique(data.frame(plate = plate, drug = drug, stringsAsFactors = FALSE))
            used <- used[!is.na(used$plate) & !is.na(used$drug), , drop = FALSE]
            grid <- lapply(seq_len(nrow(used)), function(i) {
                on <- p$plate == used$plate[i]
                own <- on & !is.na(p$antibiotic) & tolower(p$antibiotic) == tolower(used$drug[i])
                p$mg_L[if (any(own)) own else on & is.na(p$antibiotic)]
            })
            names(grid) <- paste(used$plate, used$drug, sep = ", ")
            grid <- grid[lengths(grid) > 0L]
            panel <- "plate_and_antibiotic"
            d[[panel]] <- ifelse(is.na(plate) | is.na(drug), NA, paste(plate, drug, sep = ", "))
        } else grid <- split(p$mg_L, p$plate)
    }
    grid <- lapply(grid, function(v) sort(unique(as.numeric(v))))
    if (!length(grid)) stop("No plate of the data is in the table of plates.", call. = FALSE)
    d <- mic_end_signs(d, grid, value, panel, operator, ge)
    import_mic_table(d, grid, value = value, panel = panel, operator = operator, default_unit = "mg/L", count = count, laboratory = laboratory)
}
