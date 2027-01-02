# Summary of the runs of sim_operating.R: share of p < 0.05 for each method, with its Monte Carlo
# standard error, and the coverage and median width (log2) of the model and CR2 intervals of the ratio.
# Usage: Rscript sim_summary.R SCENARIO_FILE RUN_DIR OUT_CSV
args <- commandArgs(TRUE)
sc <- utils::read.csv(args[1], stringsAsFactors = FALSE)
files <- list.files(args[2], "^sim_[0-9]+_[0-9]+[.]csv$", full.names = TRUE)
d <- do.call(rbind, lapply(files, function(f) { x <- utils::read.csv(f, stringsAsFactors = FALSE)
    for (k in c("model_low", "model_high", "aft_cr2", "cr2_low", "cr2_high", "cr2_df", "lmm")) if (!k %in% names(x)) x[[k]] <- NA_real_
    x }))
methods <- c("scan_within", "scan_lab", "scan_pooled", "category", "rank", "aft_model", "aft_cr2", "lmm")
out <- do.call(rbind, lapply(split(d, d$row), function(x) {
    s <- sc[sc$row == x$row[1], ]
    r <- data.frame(s, reps = nrow(x))
    for (m in methods) {
        p <- x[[m]]; k <- !is.na(p)
        r[[paste0("reject_", m)]] <- if (any(k)) mean(p[k] < .05) else NA_real_
        r[[paste0("mcse_", m)]] <- if (any(k)) sqrt(mean(p[k] < .05) * (1 - mean(p[k] < .05)) / sum(k)) else NA_real_
        r[[paste0("missing_", m)]] <- mean(!k)
    }
    truth <- if (s$tail) NA_real_ else s$delta
    cover <- function(lo, hi) { k <- !is.na(lo) & !is.na(hi); if (!any(k) || is.na(truth)) NA_real_ else mean(lo[k] <= truth & truth <= hi[k]) }
    r$cover_model <- cover(x$model_low, x$model_high)
    r$cover_cr2 <- cover(x$cr2_low, x$cr2_high)
    r$width_model <- stats::median(x$model_high - x$model_low, na.rm = TRUE)
    r$width_cr2 <- stats::median(x$cr2_high - x$cr2_low, na.rm = TRUE)
    r$infinite_cr2 <- mean(!is.finite(x$cr2_high - x$cr2_low) & !is.na(x$cr2_low))
    r$bias_log2 <- if (is.na(truth)) NA_real_ else mean(x$log2_ratio - truth, na.rm = TRUE)
    r$median_df_cr2 <- stats::median(x$cr2_df, na.rm = TRUE)
    r$outside <- mean(x$outside)
    r$seconds <- mean(x$seconds)
    r
}))
utils::write.csv(out, args[3], row.names = FALSE)
