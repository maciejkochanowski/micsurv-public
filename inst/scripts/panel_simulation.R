# Run from Rscript, or source this file and call simulate_panels().
# The same uniforms are used in each scenario so panel comparisons are paired.
panel_scenarios <- data.frame(
    scenario = c("low_fixed", "low_change", "mid_fixed", "mid_change", "high_fixed",
                 "high_change", "null_change", "shape_change"),
    early_min = c(-2,-2,-1,-1,-2,-1,-1,-1), early_max = c(3,3,2,2,0,1,2,1),
    late_min  = c(-2,-3,-1,-2,-2,-2,-2,-2), late_max  = c(3,2,2,1,0,0,1,0),
    shift = c(.5,.5,.5,.5,.5,.5,0,.5),
    generator = c(rep("loglogistic", 7), "lognormal"),
    stringsAsFactors = FALSE
)

make_panel_lookup <- function(grid) {
    labels <- c(paste0("<=", grid[1L]), as.character(grid[-1L]), paste0(">", tail(grid, 1L)))
    micsurv::mic_to_interval(labels, panel = grid)
}

# All fitted intervals are two-sided 95% CIs. The binary endpoint is observable
# without ambiguity because 1 mg/L is a tested cut on both panels in every scenario.
simulate_one_panel <- function(spec, B, n, seed) {
    set.seed(seed)
    grids <- list(2^seq(spec$early_min, spec$early_max), 2^seq(spec$late_min, spec$late_max))
    lookup <- lapply(grids, make_panel_lookup)
    template <- rbind(lookup[[1]], lookup[[2]])
    late <- rep(0:1, each = n)
    periods <- data.frame(late = late)
    # Match the IQR across the two data-generating families.
    normal_sd <- .8 * qlogis(.75) / qnorm(.75)
    log2_noise <- if (spec$generator == "lognormal") function(u) normal_sd*qnorm(u) else function(u) .8*qlogis(u)
    cdf <- if (spec$generator == "lognormal") function(x) pnorm(x/normal_sd) else function(x) plogis(x/.8)
    prob_late <- 1 - cdf(-spec$shift)
    truth <- c(spec$shift, spec$shift, spec$shift, spec$shift + log2_noise(.9),
               qlogis(prob_late) - qlogis(.5), qlogis(prob_late) - qlogis(.5))
    method <- c("AFT", "naive_lm", "AFT", "AFT", "AFT", "binary_logit")
    target <- c("shift_log2", "shift_log2", "late_MIC50_log2", "late_MIC90_log2",
                "log_OR_above_1", "log_OR_above_1")
    freq <- numeric(3L)
    critical <- qnorm(.975)
    blocks <- vector("list", B)
    for (b in seq_len(B)) {
        latent <- 2^(late*spec$shift + log2_noise(runif(2*n)))
        i0 <- findInterval(latent[late == 0], grids[[1]], left.open = TRUE) + 1L
        i1 <- findInterval(latent[late == 1], grids[[2]], left.open = TRUE) + 1L
        bounds <- template[c(i0, nrow(lookup[[1]]) + i1), , drop = FALSE]
        freq <- c(mean(bounds$censoring == "left"), mean(bounds$censoring == "right"),
                  mean(bounds$censoring == "interval"))
        est <- low <- high <- rep(NA_real_, length(truth))
        failure <- rep("", length(truth))
        ext <- rep(NA, length(truth))
        ans <- tryCatch({
            fit <- micsurv::fit_micsurv(bounds ~ late, periods, dist = "loglogistic")
            effect <- micsurv::tidy_micsurv(fit)
            q <- micsurv::predict_mic_quantiles(fit, data.frame(late=1))
            # For a log-logistic AFT, log odds of exceedance change by beta/scale.
            log_or <- unname(coef(fit)["late"]) / fit$scale
            gradient <- c(0, 1/fit$scale, -log_or)
            se <- sqrt(drop(gradient %*% vcov(fit) %*% gradient))
            list(est=c(effect$log2_shift, log2(q$estimate), log_or),
                 low=c(effect$log2.low, log2(q$conf.low), log_or-critical*se),
                 high=c(effect$log2.high, log2(q$conf.high), log_or+critical*se),
                 ext=q$extrapolated)
        }, error = identity)
        aft_rows <- c(1,3,4,5)
        if (inherits(ans, "error")) {
            failure[aft_rows] <- conditionMessage(ans)
        } else {
            est[aft_rows] <- ans$est
            low[aft_rows] <- ans$low
            high[aft_rows] <- ans$high
            ext[3:4] <- ans$ext
        }
        # The naive method treats each reported dilution, including >max, as exact.
        clipped <- ifelse(is.infinite(bounds$right), bounds$left, bounds$right)
        naive <- lm(log2(clipped) ~ late)
        est[2] <- coef(naive)[2]
        ci <- confint(naive, "late", level=.95)
        low[2] <- ci[1]
        high[2] <- ci[2]
        # With a single binary predictor this 2x2 estimator and its Wald CI
        # are the binomial logistic regression coefficient and model-based CI.
        above <- bounds$left >= 1
        counts <- table(factor(late, levels=0:1), factor(above, levels=c(FALSE,TRUE)))
        if (all(counts > 0)) {
            est[6] <- log(counts[2,2]/counts[2,1]) - log(counts[1,2]/counts[1,1])
            half <- critical * sqrt(sum(1/counts))
            low[6] <- est[6]-half
            high[6] <- est[6]+half
        } else failure[6] <- "empty binary cell"
        invalid <- !is.finite(est) | !is.finite(low) | !is.finite(high)
        failure[invalid & failure == ""] <- "non-finite estimate or limits"
        blocks[[b]] <- data.frame(scenario=spec$scenario, replicate=b, method=method, target=target,
                                  truth=truth, estimate=est, low=low, high=high, failure=failure,
                                  outside=ext, frac_left=freq[1], frac_right=freq[2],
                                  frac_interval=freq[3])
    }
    do.call(rbind, blocks)
}

summarise_panels <- function(draws) {
    groups <- split(draws, interaction(draws$scenario, draws$method, draws$target, drop=TRUE))
    results <- lapply(groups, function(g) {
        ok <- g$failure == ""
        x <- g[ok,,drop=FALSE]
        error <- x$estimate - x$truth
        cover <- if (nrow(x)) mean(x$low <= x$truth & x$truth <= x$high) else NA_real_
        data.frame(scenario=g$scenario[1], method=g$method[1], target=g$target[1], truth=g$truth[1],
                   attempted=nrow(g), successful=nrow(x), failed=sum(!ok),
                   frac_left=mean(g$frac_left), frac_right=mean(g$frac_right),
                   frac_interval=mean(g$frac_interval),
                   bias=mean(error), rmse=sqrt(mean(error^2)), coverage=cover,
                   coverage_mcse=sqrt(cover*(1-cover)/nrow(x)), mean_width=mean(x$high-x$low),
                   frac_outside=if (all(is.na(x$outside))) NA_real_ else mean(x$outside))
    })
    do.call(rbind, unname(results))
}

simulate_panels <- function(B=500L, n=150L, seed=20261210L) {
    stopifnot(length(B)==1L, is.finite(B), B==as.integer(B), B>=1,
              length(n)==1L, is.finite(n), n==as.integer(n), n>=2)
    draws <- do.call(rbind, lapply(seq_len(nrow(panel_scenarios)), function(i) {
        simulate_one_panel(panel_scenarios[i,], B, n, seed)
    }))
    list(summary=summarise_panels(draws), replicates=draws)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly=TRUE)
    if (!length(args) || length(args)>2L)
        stop("Usage: Rscript panel_simulation.R output-directory [number-of-replicates]")
    B <- if (length(args)==2L) as.numeric(args[2L]) else 500L
    result <- simulate_panels(B=B)
    dir.create(args[1L], recursive=TRUE, showWarnings=FALSE)
    write.csv(result$summary, file.path(args[1L], "simulation_summary.csv"), row.names=FALSE)
    write.csv(result$replicates, file.path(args[1L], "simulation_replicates.csv"), row.names=FALSE)
}
