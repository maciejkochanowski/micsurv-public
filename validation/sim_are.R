# Monte Carlo check of the relative efficiency of the category at one breakpoint against the MICs
# read as intervals on a plate of twofold dilutions, for a shift of a log-logistic distribution.
# The MIC test is the Wald test of fit_micsurv() (log-logistic, correctly specified); the category test is
# the two by two comparison at the breakpoint. Under a small shift the ratio of the squared mean z
# statistics estimates n(category) / n(MIC).
# Usage: Rscript sim_are.R OUT_CSV REPS SEED
args <- commandArgs(TRUE)
suppressMessages(library(micsurv))
out <- args[1]; reps <- as.integer(args[2]); set.seed(as.integer(args[3]))
plate <- 2^(-8:8)
sigmas <- c(.5, .75, 1); cuts <- 0:4
n <- 4000; shift <- .08
# The MIC test does not depend on the breakpoint, so each data set serves every breakpoint.
res <- do.call(rbind, lapply(sigmas, function(s) {
    z <- t(replicate(reps, {
        g <- rep(0:1, each = n)
        y <- stats::rlogis(2 * n, shift * g, s)            # log2 MIC, median 0 in the reference group
        v <- 2^pmin(pmax(ceiling(y - 1e-12), -8), 9)
        raw <- ifelse(v <= min(plate), paste0("<=", min(plate)), ifelse(v > max(plate), paste0(">", max(plate)), format(v, trim = TRUE)))
        d <- data.frame(g = factor(g))
        d$b <- mic_to_interval(raw, panel = plate)
        f <- fit_micsurv(b ~ g, d)
        zm <- stats::coef(f)[["g1"]] / sqrt(stats::vcov(f)["g1", "g1"])
        m <- sum(g); N <- 2 * n
        zc <- vapply(cuts, function(c0) {
            a <- d$b$left >= 2^c0                            # above the breakpoint, one dilution step at a time
            t <- sum(a)
            (sum(a & g == 1) - m * t / N) / sqrt(m * (N - m) * t * (N - t) / (N^2 * (N - 1)))
        }, numeric(1))
        c(zm, zc)
    }))
    data.frame(sigma = s, cut_above_median = cuts, reps = reps, mean_z_mic = mean(z[, 1]),
               mean_z_category = colMeans(z[, -1, drop = FALSE]),
               se_z_category = apply(z[, -1, drop = FALSE], 2, stats::sd) / sqrt(reps),
               n_category_over_n_mic = (mean(z[, 1]) / colMeans(z[, -1, drop = FALSE]))^2)
}))
res$micsurv <- as.character(utils::packageVersion("micsurv"))
utils::write.csv(res, out, row.names = FALSE)
