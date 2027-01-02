# How mic_series_scan() classes changes in a series of years when the years differ by chance
# (a year effect without trend) and when one change is real and lasting.
#
# Usage: Rscript sim_series.R OUT_CSV REPS SEED [N_PERM]
# Data (log2 scale): MIC of an isolate in year t = mu + u_t + delta * (t >= 5) + e,
#   u_t ~ N(0, tau_year), e logistic with SD 1.2, read on a plate of 0.25 to 16 mg/L; 8 years of n isolates.
# For each change between neighbouring years that the scan shows (p < 0.05), the status that the
# series gives it (kept, partly, returned, open) and whether it is lasting are recorded. A change is
# real only at year 5 and only when delta > 0.

args <- commandArgs(TRUE)
suppressMessages(library(micsurv))
out <- args[1]; reps <- as.integer(args[2]); seed <- as.integer(args[3])
n_perm <- if (length(args) >= 4) as.integer(args[4]) else 999L
set.seed(seed)
plate <- 2^(-2:4)
reading <- function(y) {
    v <- 2^pmax(ceiling(y - 1e-12), -2)
    ifelse(v <= .25, "<=0.25", ifelse(v > 16, ">16", format(v, trim = TRUE)))
}
grid <- expand.grid(tau_year = c(0, .1, .2, .3), delta = c(0, .5), n = c(150, 400), stringsAsFactors = FALSE)
res <- list()
for (k in seq_len(nrow(grid))) for (r in seq_len(reps)) {
    g <- grid[k, ]
    year <- rep(2017:2024, each = g$n)
    u <- stats::rnorm(8, 0, g$tau_year)[year - 2016]
    y <- u + g$delta * (year >= 2021) + stats::rlogis(length(year), 0, 1.2 * sqrt(3) / pi)
    b <- mic_to_interval(reading(y), panel = plate)
    s <- tryCatch(mic_series_scan(b, factor(year), n_perm = n_perm, seed = 1), error = function(e) NULL)
    if (is.null(s)) next
    t <- s$table
    shown <- t[t$record == "readings" & t$differ %in% TRUE, , drop = FALSE]
    res[[length(res) + 1]] <- data.frame(grid[k, ], rep = r,
        shown = nrow(shown), shown_real = sum(shown$period == "2021"),
        kept = sum(shown$status == "kept"), partly = sum(shown$status == "partly"), returned = sum(shown$status == "returned"),
        open = sum(shown$status == "open"), lasting = sum(shown$lasting %in% TRUE),
        lasting_real = sum(shown$lasting %in% TRUE & shown$period == "2021"),
        lasting_false = sum(shown$lasting %in% TRUE & shown$period != "2021"))
}
res <- do.call(rbind, res)
res$seed <- seed; res$micsurv <- as.character(utils::packageVersion("micsurv"))
utils::write.csv(res, out, row.names = FALSE)
