# Convert dilution-panel readings to mathematical bounds on the MIC.
mic_to_interval <- function(x, scale = c("raw", "log2"), dilution_factor = NULL,
                            panel = NULL, ge = c("error", "previous"),
                            invalid = c("error", "report")) {
    scale <- match.arg(scale)
    ge <- match.arg(ge)
    invalid <- match.arg(invalid)
    if (!is.null(dilution_factor) &&
        !(is_numeric_vector(dilution_factor) && length(dilution_factor) == 1L &&
          is.finite(dilution_factor) && dilution_factor > 1)) {
        stop("dilution_factor must be a finite number greater than 1.", call. = FALSE)
    }
    parsed <- parse_readings(x)
    n <- nrow(parsed)
    panels <- validate_panels(panel, n)
    value <- parsed$value
    operator <- parsed$operator
    issue <- parsed$issue
    previous <- rep(NA_real_, n)
    first <- rep(FALSE, n)
    needs_previous <- operator %in% c("", ">=")
    valid <- !parsed$missing & is.na(issue)

    if (!is.null(panel)) {
        for (i in which(valid)) {
            grid <- panels[[i]]
            pos <- panel_position(value[i], grid)
            if (is.na(pos)) {
                issue[i] <- "off_panel"
            } else {
                value[i] <- grid[pos]
                first[i] <- pos == 1L
                if (!first[i]) previous[i] <- grid[pos - 1L]
            }
        }
    } else if (!is.null(dilution_factor)) {
        previous[valid & needs_previous] <- value[valid & needs_previous] / dilution_factor
    }

    valid <- valid & is.na(issue)
    ge_rows <- valid & operator %in% ">="
    if (ge == "error") issue[ge_rows] <- "ambiguous_ge"
    if (ge == "previous") issue[ge_rows & first] <- "no_previous"
    no_previous <- valid & needs_previous & !first & is.na(issue) & is.na(previous)
    issue[no_previous] <- "panel_required"

    # Even finite values can underflow when the preceding dilution is inferred.
    unusable <- !is.na(previous) & (previous <= 0 | previous >= value)
    issue[valid & is.na(issue) & needs_previous & unusable] <- "bounds_precision"

    valid <- valid & is.na(issue)
    left_rows <- valid & (operator %in% "<=" | (operator %in% "" & first))
    right_rows <- valid & operator %in% c(">", ">=")
    between <- valid & !left_rows & !right_rows
    left <- previous
    right <- value
    left[left_rows] <- 0
    above <- valid & operator %in% ">"
    left[above] <- value[above]
    right[right_rows] <- Inf
    left[!valid] <- right[!valid] <- NA_real_

    if (scale == "log2") {
        left <- log2(left)
        right <- log2(right)
        collapsed <- between & left >= right
        issue[collapsed] <- "bounds_precision"
        left[collapsed] <- right[collapsed] <- NA_real_
    }
    censoring <- rep("missing", n)
    censoring[left_rows] <- "left"
    censoring[right_rows] <- "right"
    censoring[between] <- "interval"
    censoring[!is.na(issue)] <- "invalid"
    if (invalid == "error" && any(!is.na(issue))) {
        i <- which(!is.na(issue))[1L]
        stop(sprintf("MIC row %d: %s (%s).", i, issue[i], dQuote(parsed$raw[i])),
             call. = FALSE)
    }
    result <- data.frame(raw = parsed$raw, left = left, right = right,
                         censoring = censoring, issue = issue, stringsAsFactors = FALSE)
    result$panel_min <- if (is.null(panel)) rep(NA_real_, n) else vapply(panels, min, numeric(1))
    result$panel_max <- if (is.null(panel)) rep(NA_real_, n) else vapply(panels, max, numeric(1))
    attr(result, "scale") <- scale
    attr(result, "unit") <- "mg/L"
    result
}

is_numeric_vector <- function(x) {
    typeof(x) %in% c("double", "integer") && is.null(dim(x)) && !is.object(x)
}

validate_panels <- function(panel, n) {
    if (is.null(panel)) return(NULL)
    shared <- !is.list(panel)
    panels <- if (shared) list(panel) else panel
    if (!shared && (!is.null(dim(panel)) || is.object(panel) || length(panel) != n)) {
        stop("Supply one numeric panel or a list with one panel per MIC row.", call. = FALSE)
    }
    for (i in seq_along(panels)) {
        grid <- panels[[i]]
        if (!is_numeric_vector(grid) || !length(grid) || any(!is.finite(grid)) ||
            any(grid <= 0) || is.unsorted(grid, strictly = TRUE)) {
            stop(sprintf("Invalid panel %d: supply strictly increasing, finite, positive concentrations.", i),
                 call. = FALSE)
        }
    }
    if (shared) rep(panels, n) else panels
}

panel_position <- function(value, grid) {
    pos <- match(value, grid)
    if (!is.na(pos)) return(pos)
    # Permit round-off such as 0.1 + 0.2 versus 0.3, never a nearest-dilution guess.
    close <- which(abs(grid - value) <= 4 * .Machine$double.eps * value)
    if (!length(close)) close <- which(canonical_dilution(grid) == canonical_dilution(value))
    if (length(close) == 1L) close else NA_integer_
}

# Laboratories and standards write the twofold dilutions below 0.25 mg/L in
# rounded form (0.12 or 0.125, 0.06, 0.064 or 0.0625). Each of these labels
# stands for one power of two; every other value stands for itself.
canonical_dilution <- function(x) {
    label <- c(0.12, 0.125, 0.06, 0.063, 0.064, 0.0625, 0.03, 0.031, 0.032, 0.03125,
               0.015, 0.016, 0.015625, 0.008, 0.0078, 0.0078125, 0.004, 0.0039, 0.00390625,
               0.002, 0.00195, 0.001953125, 0.001, 0.00098, 0.0009765625)
    power <- 2^-c(3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 7, 7, 7, 8, 8, 8, 9, 9, 9, 10, 10, 10)
    at <- vapply(x, function(v) {
        k <- which(abs(label - v) <= 1e-9 * v)
        if (length(k)) k[1L] else NA_integer_
    }, integer(1))
    ifelse(is.na(at), x, power[at])
}

parse_readings <- function(x) {
    numeric_input <- is_numeric_vector(x)
    if (!is.null(dim(x)) || !(numeric_input || is.character(x) || is.factor(x) ||
        inherits(x, "mic") || (is.logical(x) && all(is.na(x))))) {
        stop("x must be a vector of numeric, character, factor or MIC readings.", call. = FALSE)
    }
    raw <- unname(as.character(x))
    issue <- rep(NA_character_, length(raw))
    if (numeric_input) {
        missing <- is.na(x) & !is.nan(x)
        value <- as.double(x)
        operator <- rep("", length(x))
    } else {
        normalized <- gsub("[\u00a0\u202f]", " ", enc2utf8(raw), perl = TRUE)
        normalized <- gsub("\u2264", "<=", normalized, fixed = TRUE)
        normalized <- gsub("\u2265", ">=", normalized, fixed = TRUE)
        normalized <- trimws(normalized)
        missing <- is.na(normalized) | normalized == ""
        number <- "[+-]?(?:(?:[0-9]+(?:[.,][0-9]*)?|[.,][0-9]+)(?:[eE][+-]?[0-9]+)?|Inf(?:inity)?|NaN)"
        unit <- "[[:alpha:]\u00b5\u03bc]+/[[:alpha:]]+"
        pattern <- paste0("^(<=|>=|>)?\\s*(", number, ")\\s*(", unit, ")?$")
        fields <- utils::strcapture(pattern, normalized,
                                   list(operator = "", number = "", unit = ""), perl = TRUE)
        issue[!missing & is.na(fields$number)] <- "invalid_format"
        unit_ok <- fields$unit %in% c("", mic_units())
        issue[!is.na(fields$unit) & !unit_ok] <- "unsupported_unit"
        operator <- fields$operator
        value <- as.numeric(chartr(",", ".", fields$number))
    }
    issue[!missing & is.na(issue) & (!is.finite(value) | value <= 0)] <-
        "nonpositive_or_nonfinite"
    data.frame(raw = raw, operator = operator, value = value, missing = missing,
               issue = issue, stringsAsFactors = FALSE)
}

mic_units <- function() c("mg/L", "mg/l", "ug/mL", "ug/ml",
                                      "\u00b5g/mL", "\u00b5g/ml", "\u03bcg/mL", "\u03bcg/ml")
