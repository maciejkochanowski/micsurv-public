# Wording shared by the printed reports: MIC50 and MIC90 instead of
# probabilities, limits written as a laboratory writes them, percentages with
# one decimal. A function that prints for a microbiologist starts with a
# sentence, so the helpers return plain text.
pw_quantile <- function(prob) paste0("MIC", signif(100 * prob, 6))

pw_number <- function(x, digits = 10L) vapply(x, function(v) {
    if (is.na(v)) return("-")
    if (is.infinite(v)) return("no limit")
    size <- abs(v)
    format(signif(v, digits), digits = 15L, trim = TRUE, scientific = size >= 1e6 || (size > 0 && size < 1e-5))
}, character(1), USE.NAMES = FALSE)

# An MIC known to lie above lower and at or below upper. One step of the plate is
# written as its upper concentration, as in a laboratory report: (4, 8] is 8. A
# plate can also lack a dilution between the two (0.25, 0.5, 1, 4): seen says that
# an isolate has exactly this interval, so the laboratory wrote the upper value.
pw_mic <- function(lower, upper, seen = FALSE) {
    seen <- rep_len(seen, length(lower))
    vapply(seq_along(lower), function(i) {
        lo <- lower[i]
        hi <- upper[i]
        if (is.na(lo) || is.na(hi)) return(NA_character_)
        if (lo <= 0 && is.infinite(hi)) return("not known")
        if (lo <= 0) return(paste0("<=", pw_number(hi)))
        if (is.infinite(hi)) return(paste0(">", pw_number(lo)))
        step <- canonical_dilution(hi) / canonical_dilution(lo)
        if (seen[i] || abs(step - 2) < 1e-6) return(pw_number(hi))
        paste0(">", pw_number(lo), " to ", pw_number(hi))
    }, character(1))
}

pw_unit <- function(mic)
    ifelse(is.na(mic), "not calculated", ifelse(mic %in% "not known", mic, paste(mic, "mg/L")))

pw_range_note <- "\">2 to 8\" means above 2 and at or below 8 mg/L"

# Signs that need a word of explanation, given once below the values
pw_mic_notes <- function(mic) {
    c(if (any(grepl("^<=|^>[^ ]*$", mic)))
          "With <= or > only this limit is known: the plate had no lower or no higher concentration.",
      if (any(grepl(" to ", mic, fixed = TRUE)))
          paste0(pw_range_note, ": the MICs do not fix the value more closely."),
      if ("not known" %in% mic) "Not known: the plates leave every value possible.")
}

# Has an isolate exactly the interval (lower, upper]?
pw_seen <- function(left, right, lower, upper)
    vapply(seq_along(lower), function(i) any(left == lower[i] & right == upper[i], na.rm = TRUE), logical(1))

pw_curve <- function(dist) c(lognormal = "log-normal curve", loglogistic = "log-logistic curve",
                             weibull = "Weibull curve")[[dist]]

pw_percent <- function(x) ifelse(is.na(x), "-", sprintf("%.1f%%", x))

# Differences in percentage points; a range when the MICs leave one
pw_points <- function(lower, upper = lower) {
    one <- function(v) sprintf("%+.1f", ifelse(abs(v) < .05, 0, v))
    ifelse(one(lower) == one(upper), one(lower), paste(one(lower), "to", one(upper)))
}

pw_list <- function(x, last = " and ") {
    x <- as.character(x)
    if (length(x) < 2L) return(paste(x, collapse = ""))
    paste0(paste(x[-length(x)], collapse = ", "), last, x[length(x)])
}

# "All 2 values" is no English
pw_all <- function(k, thing) if (k == 1L) paste("The", thing) else if (k == 2L) paste0("Both ", thing, "s") else
    paste0("All ", k, " ", thing, "s")

pw_isolates <- function(n) paste(pw_number(n), if (n == 1) "isolate" else "isolates")

pw_share <- function(k, n) paste0(pw_number(k), " (", pw_percent(if (n > 0) 100 * k / n else NA_real_), ")")

pw_say <- function(...) {
    text <- paste0(...)
    writeLines(strwrap(text, width = getOption("width", 80L), exdent = 2L))
}

# A table from its columns. A column of the user may have the same name as a
# heading of the report, so nothing is assigned by name.
pw_columns <- function(columns) {
    tab <- do.call(data.frame, c(unname(columns), list(stringsAsFactors = FALSE)))
    names(tab) <- names(columns)
    tab
}

# The table of a report. Arguments of the caller are kept, except the row names,
# which carry no information here.
pw_table <- function(tab, ...) {
    given <- list(...)
    given$row.names <- FALSE
    do.call(print, c(list(as.data.frame(tab)), given))
}
