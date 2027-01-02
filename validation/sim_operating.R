# Operating characteristics of the comparisons in the report of micsurv: rejection rates (size and
# power) of the scan with isolates or laboratories as units, of the survival model with CR2
# standard errors, of rank and category tests, and the coverage of the CR2 interval of the ratio.
#
# Usage: Rscript sim_operating.R SCENARIO_FILE ROW REPS SEED OUT_DIR [N_PERM]
#   SCENARIO_FILE: CSV written by sim_scenarios.R, one condition per row
#   ROW: the condition to run (1-based); REPS: repetitions; SEED: seed of this job
#   OUT_DIR: one CSV per job, sim_<ROW>_<SEED>.csv, with one line per repetition
#
# Data-generating process (log2 scale): the MIC of isolate i in laboratory l and group g is
#   y = mu + delta * g + a_l + b_lg + e,  e ~ N(0, sd) or logistic, read on the laboratory's plate:
#   the MIC recorded is the lowest tested concentration at or above 2^y, "<=" the lowest, ">" the highest.
# a_l: laboratory level (SD tau_lab); b_lg: laboratory-by-group shift with mean zero (SD tau_int),
# in both groups (int_groups = 2) or in the comparison group only (int_groups = 1).
# tail = TRUE: the shift delta applies only to the lower 30% of the reference distribution
# (isolates with e below its 30th percentile), the change that a breakpoint does not see.

args <- commandArgs(TRUE)
if (length(args) < 5) stop("Usage: Rscript sim_operating.R SCENARIO_FILE ROW REPS SEED OUT_DIR [N_PERM]")
suppressMessages(library(micsurv))
sc <- utils::read.csv(args[1], stringsAsFactors = FALSE)[as.integer(args[2]), ]
reps <- as.integer(args[3]); seed <- as.integer(args[4]); out_dir <- args[5]
n_perm <- if (length(args) >= 6) as.integer(args[6]) else 999L
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
set.seed(seed)

plate <- 2^seq(sc$plate_low, sc$plate_high)
reading <- function(y) {
    v <- 2^pmax(ceiling(y - 1e-12), sc$plate_low)
    ifelse(v <= min(plate), paste0("<=", min(plate)), ifelse(v > max(plate), paste0(">", max(plate)), format(v, trim = TRUE)))
}

one_study <- function() {
    L <- sc$labs
    size <- if (sc$unequal) pmax(round(L * sc$n_lab * (w <- 0.8^seq_len(L)) / sum(w)), 6L) else rep(sc$n_lab, L)
    lab <- rep(sprintf("L%02d", seq_len(L)), size)
    g <- unlist(lapply(size, function(n) sample(rep(0:1, c(n - n %/% 2, n %/% 2)))))
    a <- stats::rnorm(L, 0, sc$tau_lab)[match(lab, sprintf("L%02d", seq_len(L)))]
    b0 <- stats::rnorm(L, 0, sc$tau_int); b1 <- stats::rnorm(L, 0, sc$tau_int)
    li <- match(lab, sprintf("L%02d", seq_len(L)))
    b <- if (sc$int_groups == 2) ifelse(g == 1, b1[li], b0[li]) else ifelse(g == 1, b1[li], 0)
    e <- if (sc$error == "logistic") stats::rlogis(length(g), 0, sc$sd * sqrt(3) / pi) else stats::rnorm(length(g), 0, sc$sd)
    shift <- if (sc$tail) sc$delta * (e < stats::quantile(e, .3)) else sc$delta
    y <- sc$mu + shift * g + a + b + e
    data.frame(mic = reading(y), group = c("reference", "comparison")[g + 1], lab = lab, plate = "P", stringsAsFactors = FALSE)
}

p_or_na <- function(expr) tryCatch(expr, error = function(e) NA_real_)

analyse <- function(d) {
    x <- suppressWarnings(read_mic_table(d, list(P = plate), panel = "plate", laboratory = "lab"))
    dat <- x$data
    dat$group <- factor(dat$group, c("reference", "comparison"))
    b <- dat$bounds
    out <- list()
    # scan, isolates as units, compared within laboratories (strata); the variant for few laboratories
    out$scan_within <- p_or_na(mic_cutoff_scan(b, dat$group, strata = dat$lab, n_perm = n_perm, seed = 1)$p_value)
    # scan, laboratory as the unit, as mic_compare() and the report of 0.7.1 call it
    cmp <- tryCatch(mic_compare(dat, "group", laboratory = "lab", margin = NULL, n_perm = n_perm, seed = 1), error = function(e) NULL)
    out$scan_lab <- if (is.null(cmp)) NA_real_ else cmp$scan$p_value
    # scan, isolates as units, laboratories ignored
    out$scan_pooled <- p_or_na(mic_cutoff_scan(b, dat$group, n_perm = n_perm, seed = 1)$p_value)
    # category at the breakpoint: Mantel-Haenszel within laboratories (exact Fisher when one laboratory)
    above <- ifelse(b$left >= sc$breakpoint, 1, ifelse(b$right <= sc$breakpoint, 0, NA))
    out$category <- p_or_na({
        k <- !is.na(above)
        tab <- table(factor(above[k], 0:1), dat$group[k], dat$lab[k])
        tab <- tab[, , apply(tab, 3, function(m) sum(m) > 1 && all(rowSums(m) > 0) && all(colSums(m) > 0)), drop = FALSE]
        if (dim(tab)[3] == 0) NA_real_ else if (dim(tab)[3] == 1) stats::fisher.test(tab[, , 1])$p.value
        else stats::mantelhaen.test(tab, exact = FALSE, correct = FALSE)$p.value
    })
    # van Elteren-type rank test on the upper bounds within laboratories
    out$rank <- p_or_na({
        r <- log2(b$right); r[!is.finite(r)] <- max(log2(plate)) + 1
        z <- 0; v <- 0
        for (l in unique(dat$lab)) {
            i <- dat$lab == l; if (length(unique(dat$group[i])) < 2) next
            w <- stats::wilcox.test(r[i][dat$group[i] == "comparison"], r[i][dat$group[i] == "reference"], exact = FALSE, correct = FALSE)
            n1 <- sum(dat$group[i] == "comparison"); n0 <- sum(dat$group[i] == "reference")
            wt <- 1 / (n1 + n0 + 1)
            z <- z + wt * (w$statistic - n1 * n0 / 2)
            tie <- table(r[i]); v <- v + wt^2 * n1 * n0 / 12 * ((n1 + n0 + 1) - sum(tie^3 - tie) / ((n1 + n0) * (n1 + n0 - 1)))
        }
        2 * stats::pnorm(-abs(z / sqrt(v)))
    })
    # survival model with the laboratory held equal, CR2 interval of the ratio as in the report
    fit <- tryCatch(if (sc$labs > 1) fit_micsurv(bounds ~ group + lab, dat, cluster = "lab") else fit_micsurv(bounds ~ group, dat),
                    error = function(e) NULL)
    out$aft_model <- out$aft_cr2 <- out$log2_ratio <- out$model_low <- out$model_high <- out$cr2_low <- out$cr2_high <- out$cr2_df <- NA_real_
    if (!is.null(fit)) {
        nd <- data.frame(group = factor(c("reference", "comparison"), c("reference", "comparison")))
        if (sc$labs > 1) nd$lab <- factor(rep(levels(factor(dat$lab))[1], 2), levels(factor(dat$lab)))
        cc <- tryCatch(cluster_contrast(fit, nd, group = "group", uncertainty = if (sc$labs > 1) c("model", "cluster_cr2") else "model"),
                       error = function(e) NULL)
        if (!is.null(cc)) {
            t <- cc$table
            m <- t[t$method == "model", ][1, ]
            out$log2_ratio <- m$log2_shift
            out$aft_model <- 2 * stats::pnorm(-abs(m$estimate / m$std.error))
            out$model_low <- m$log2.low; out$model_high <- m$log2.high
            if (any(t$method == "cluster_cr2")) {
                c2 <- t[t$method == "cluster_cr2", ][1, ]
                out$aft_cr2 <- 2 * stats::pt(-abs(c2$estimate / c2$std.error), c2$df)
                out$cr2_low <- c2$log2.low; out$cr2_high <- c2$log2.high; out$cr2_df <- c2$df
            }
        }
    }
    # random laboratory intercept on the log2 upper bound (right censored set to one dilution above the plate)
    out$lmm <- p_or_na({
        if (sc$labs < 3 || !requireNamespace("lme4", quietly = TRUE)) NA_real_ else {
            r <- log2(b$right); r[!is.finite(r)] <- max(log2(plate)) + 1
            m <- suppressMessages(lme4::lmer(r ~ group + (1 | lab), data = data.frame(r = r, group = dat$group, lab = dat$lab)))
            z <- lme4::fixef(m)[2] / sqrt(diag(as.matrix(stats::vcov(m))))[2]
            2 * stats::pnorm(-abs(z))
        }
    })
    out$n <- nrow(dat)
    out$outside <- mean(b$left == 0 | !is.finite(b$right))
    as.data.frame(out)
}

t0 <- Sys.time()
res <- do.call(rbind, lapply(seq_len(reps), function(r) cbind(rep = r, analyse(one_study()))))
res$row <- as.integer(args[2]); res$seed <- seed; res$micsurv <- as.character(utils::packageVersion("micsurv"))
res$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs")) / reps
utils::write.csv(res, file.path(out_dir, sprintf("sim_%03d_%d.csv", as.integer(args[2]), seed)), row.names = FALSE)
