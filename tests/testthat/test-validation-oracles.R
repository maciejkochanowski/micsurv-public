# Each result that reaches the report is compared here with a value computed
# independently: by base R or another package, or by brute force written in this
# file without the functions of micsurv.

oracle_plate <- 2^(-2:4)
oracle_read <- function(x, plate = oracle_plate) {
    v <- 2^ceiling(x)
    ifelse(v <= min(plate), paste0("<=", min(plate)),
           ifelse(v > max(plate), paste0(">", max(plate)), format(v, trim = TRUE)))
}
# MIC above the concentration v: TRUE, FALSE, or NA when the reading does not tell
oracle_above <- function(raw, v) {
    num <- as.numeric(sub("^(<=|>)", "", raw))
    ifelse(grepl("^<=", raw), ifelse(num <= v, FALSE, NA),
           ifelse(grepl("^>", raw), ifelse(num >= v, TRUE, NA), num > v))
}
# Mantel-Haenszel statistic (signed) from 2 x 2 tables, without micsurv
oracle_mh <- function(above, arm, stratum) {
    A <- E <- V <- 0
    for (s in unique(stratum)) {
        i <- stratum == s
        n <- sum(i); m <- sum(arm[i] == 2); t <- sum(above[i])
        if (n < 2) next
        A <- A + sum(above[i] & arm[i] == 2)
        E <- E + m * t / n
        V <- V + m * (n - m) * t * (n - t) / (n^2 * (n - 1))
    }
    if (V > 0) (A - E) / sqrt(V) else NA_real_
}

test_that("readings become the intervals of the dilution convention", {
    raw <- c("<=0.25", "0.25", "0.5", "1", "2", "4", "8", "16", ">16", "0,5", "1.0", "\u22640.25", "8 mg/L", " 2 ")
    b <- mic_to_interval(raw, panel = oracle_plate)
    expect_equal(b$left, c(0, 0, .25, .5, 1, 2, 4, 8, 16, .25, .5, 0, 4, 1))
    expect_equal(b$right, c(.25, .25, .5, 1, 2, 4, 8, 16, Inf, .5, 1, .25, 8, 2))
    expect_identical(b$censoring, c("left", "left", rep("interval", 6), "right", rep("interval", 2), "left", rep("interval", 2)))
    # without a panel the previous dilution is the reading divided by the factor
    b2 <- mic_to_interval(c("3", "<=3", ">3"), dilution_factor = 2)
    expect_equal(b2$left, c(1.5, 0, 3)); expect_equal(b2$right, c(3, 3, Inf))
    # rounded labels below 0.25 mg/L stand for the powers of two
    b3 <- mic_to_interval(c("0.12", "0.125", "0.06", "0.064", "0.03"), panel = 2^(-6:2))
    expect_equal(b3$right, 2^c(-3, -3, -4, -4, -5))
    # what cannot be read is marked, never guessed
    b4 <- mic_to_interval(c("3", "R", "", NA, "-1", "0", "<0.25", ">=16"), panel = oracle_plate, invalid = "report")
    expect_identical(b4$censoring, c("invalid", "invalid", "missing", "missing", "invalid", "invalid", "invalid", "invalid"))
    expect_true(all(is.na(b4$left) & is.na(b4$right)))
})

test_that("the statistic at each concentration is the Mantel-Haenszel statistic of the 2 x 2 tables", {
    set.seed(101)
    for (rep in 1:20) {
        n <- sample(15:80, 1)
        arm <- rep(1:2, c(n, sample(10:80, 1)))
        x <- rnorm(length(arm), .6 * (arm == 2) * (rep %% 2), 1.3)
        raw <- oracle_read(x)
        s <- mic_cutoff_scan(mic_to_interval(raw, panel = oracle_plate), factor(c("A", "B")[arm]), n_perm = 999, seed = 1)
        for (k in seq_len(nrow(s$table))) {
            v <- s$table$cutoff[k]
            a <- oracle_above(raw, v)
            z <- oracle_mh(a, arm, rep(1, length(arm)))
            if (is.na(s$table$statistic[k])) next
            expect_equal(s$table$statistic[k], z, tolerance = 1e-10)
            # one stratum: the square is Pearson's chi-square times (n - 1) / n
            chi <- suppressWarnings(stats::chisq.test(table(a, arm), correct = FALSE)$statistic)
            N <- length(a)
            expect_equal(s$table$statistic[k]^2, unname(chi) * (N - 1) / N, tolerance = 1e-10)
            expect_equal(s$table$above_reference[k], mean(a[arm == 1])); expect_equal(s$table$above_comparison[k], mean(a[arm == 2]))
        }
    }
})

test_that("with strata the statistic equals mantelhaen.test, and a stratum joins only where its plate decides", {
    set.seed(202)
    # laboratory 1 reads 0.25-16 mg/L, laboratory 2 reads 0.25-2 mg/L, laboratory 3 reads 1-16 mg/L
    plates <- list(L1 = 2^(-2:4), L2 = 2^(-2:1), L3 = 2^(0:4))
    for (rep in 1:15) {
        lab <- rep(names(plates), c(60, 50, 40))
        arm <- unlist(lapply(c(60, 50, 40), function(n) sample(rep(1:2, c(n %/% 2, n - n %/% 2)))))
        x <- rnorm(length(arm), c(L1 = 0, L2 = -.5, L3 = .7)[lab] + .5 * (arm == 2), 1.2)
        raw <- vapply(seq_along(x), function(i) oracle_read(x[i], plates[[lab[i]]]), "")
        pan <- plates[lab]
        s <- mic_cutoff_scan(mic_to_interval(raw, panel = pan), factor(c("A", "B")[arm]), strata = lab, n_perm = 999, seed = 1)
        for (k in seq_len(nrow(s$table))) {
            if (is.na(s$table$statistic[k])) next
            v <- s$table$cutoff[k]
            a <- oracle_above(raw, v)
            deciding <- names(plates)[vapply(names(plates), function(l) !anyNA(a[lab == l]), TRUE)]
            i <- lab %in% deciding
            expect_equal(s$table$isolates[k], sum(i))
            z <- oracle_mh(a[i], arm[i], lab[i])
            expect_equal(s$table$statistic[k], z, tolerance = 1e-10)
            if (length(deciding) >= 2) {
                tab <- table(factor(a[i], c(FALSE, TRUE)), factor(arm[i], 1:2), lab[i])
                keep <- apply(tab, 3, sum) > 1
                mh <- stats::mantelhaen.test(tab[, , keep, drop = FALSE], correct = FALSE)$statistic
                expect_equal(s$table$statistic[k]^2, unname(mh), tolerance = 1e-8)
            }
        }
    }
})

test_that("the p-value of the scan equals complete enumeration of the relabellings", {
    # 5 + 5 isolates: all 252 relabellings can be listed
    raw <- c("<=0.25", "0.5", "1", "1", "2", "1", "2", "4", "8", ">16")
    arm <- rep(1:2, each = 5)
    cuts <- c(.25, .5, 1, 2, 4, 8, 16)
    stat <- function(arm) {
        z <- vapply(cuts, function(v) oracle_mh(oracle_above(raw, v), arm, rep(1, 10)), 1)
        max(abs(z), na.rm = TRUE)
    }
    obs <- stat(arm)
    all <- utils::combn(10, 5)
    perm <- apply(all, 2, function(j) { a <- rep(1, 10); a[j] <- 2; stat(a) })
    exact <- mean(perm >= obs - 1e-9)
    s <- mic_cutoff_scan(mic_to_interval(raw, panel = oracle_plate), factor(c("A", "B")[arm]), n_perm = 40000, seed = 3)
    expect_equal(max(abs(s$table$statistic), na.rm = TRUE), obs, tolerance = 1e-10)
    expect_lt(abs(s$p_value - exact), 4 * sqrt(exact * (1 - exact) / 40000) + 1e-4)
})

test_that("the stratified p-value agrees with a permutation written without micsurv", {
    set.seed(303)
    lab <- rep(c("L1", "L2", "L3", "L4"), c(30, 20, 25, 15))
    arm <- unlist(lapply(c(30, 20, 25, 15), function(n) sample(rep(1:2, c(n - n %/% 3, n %/% 3)))))
    x <- rnorm(length(arm), c(L1 = 0, L2 = 1, L3 = -.5, L4 = .3)[lab] + .35 * (arm == 2), 1)
    raw <- oracle_read(x)
    cuts <- oracle_plate
    stat <- function(arm) {
        z <- vapply(cuts, function(v) oracle_mh(oracle_above(raw, v), arm, lab), 1)
        max(abs(z), na.rm = TRUE)
    }
    obs <- stat(arm)
    B <- 4000
    perm <- replicate(B, stat(ave(arm, lab, FUN = sample)))
    brute <- (1 + sum(perm >= obs - 1e-9)) / (B + 1)
    s <- mic_cutoff_scan(mic_to_interval(raw, panel = oracle_plate), factor(c("A", "B")[arm]), strata = lab, n_perm = 20000, seed = 4)
    expect_equal(max(abs(s$table$statistic), na.rm = TRUE), obs, tolerance = 1e-10)
    se <- sqrt(brute * (1 - brute) / B + s$p_value * (1 - s$p_value) / 20000)
    expect_lt(abs(s$p_value - brute), 4 * se + 1e-4)
})

test_that("MIC50 and MIC90 follow the cumulative definition of CLSI M39", {
    set.seed(404)
    definition <- function(raw, p) {
        conc <- oracle_plate
        cum <- vapply(conc, function(v) mean(!oracle_above(raw, v) %in% TRUE), 1)
        k <- which(cum >= p - 1e-12)[1L]
        if (is.na(k)) paste0(">", max(conc)) else if (k == 1L) paste0("<=", conc[1L]) else format(conc[k], trim = TRUE)
    }
    for (rep in 1:200) {
        raw <- oracle_read(rnorm(sample(5:150, 1), runif(1, -3, 5), runif(1, .3, 2)))
        q <- mic_quantile_bounds(mic_to_interval(raw, panel = oracle_plate), c(.5, .9))
        expect_identical(q$mic, c(definition(raw, .5), definition(raw, .9)), info = paste(raw, collapse = " "))
    }
})

test_that("the Turnbull estimate of mixed plates equals that of icenReg", {
    skip_if_not_installed("icenReg")
    set.seed(505)
    plates <- list(2^(-2:4), 2^(-1:2), 2^(0:5))
    for (rep in 1:10) {
        n <- 120
        p <- sample(3, n, TRUE)
        x <- rnorm(n, .5, 1.5)
        raw <- vapply(seq_len(n), function(i) oracle_read(x[i], plates[[p[i]]]), "")
        d <- data.frame(b = I(mic_to_interval(raw, panel = plates[p])))
        d$b <- mic_to_interval(raw, panel = plates[p])
        t <- turnbull_diagnostic(fit_micsurv(b ~ 1, d), tol = 1e-10, max_iter = 1e5)
        l <- d$b$left; r <- d$b$right
        # icenReg uses closed intervals; a MIC of 1 on a plate is (0.5, 1], so move the left end just inside
        np <- icenReg::ic_np(cbind(ifelse(l > 0, l * (1 + 1e-9), 0), r), maxIter = 1e5, tol = 1e-12)
        at <- t$support$right[is.finite(t$support$right)]
        ours <- approx(t$support$right, (t$support$cdf_lower + t$support$cdf_upper) / 2, at, method = "constant", f = 1, rule = 2)$y
        theirs <- vapply(at, function(v) sum(np$p_hat[np$T_bull_Intervals[2, ] <= v * (1 + 1e-8)]), 1)
        expect_equal(ours, theirs, tolerance = 2e-4)
    }
})

test_that("the percentage above a concentration by year carries the Wilson interval of prop.test", {
    set.seed(606)
    raw <- oracle_read(rnorm(90, 0, 1.4))
    period <- rep(c("2019", "2020", "2021"), each = 30)
    b <- mic_to_interval(raw, panel = oracle_plate)
    y <- micsurv:::report_years(b, period, 1, NULL, c("2019", "2020", "2021"))
    for (k in 1:3) {
        a <- oracle_above(raw[period == y$period[k]], 1)
        ci <- stats::prop.test(sum(a), length(a), correct = FALSE)$conf.int
        expect_equal(c(y$low[k], y$high[k]), as.numeric(ci), tolerance = 1e-10)
        expect_equal(y$above[k], mean(a))
    }
})

test_that("the survival model agrees with icenReg's parametric interval-censored fit", {
    skip_if_not_installed("icenReg")
    set.seed(707)
    n <- 300
    g <- rep(c("A", "B"), each = n / 2)
    raw <- oracle_read(log2(exp(rlogis(n, log(.8) + .7 * (g == "B"), .6))))
    d <- data.frame(g = g, b = I(mic_to_interval(raw, panel = oracle_plate)))
    d$b <- mic_to_interval(raw, panel = oracle_plate)
    for (family in c("loglogistic", "lognormal", "weibull")) {
        fit <- fit_micsurv(b ~ g, d, dist = family)
        ic <- icenReg::ic_par(cbind(d$b$left, d$b$right) ~ g, data = d, model = "aft",
                              dist = c(loglogistic = "loglogistic", lognormal = "lnorm", weibull = "weibull")[[family]])
        expect_equal(unname(coef(fit)["gB"]), unname(ic$coefficients["gB"]), tolerance = 1e-3)
        expect_equal(as.numeric(logLik(fit)), as.numeric(ic$llk), tolerance = 1e-4)
        expect_equal(sqrt(vcov(fit)["gB", "gB"]), sqrt(ic$var["gB", "gB"]), tolerance = 2e-2)
    }
})

test_that("breakpoint categories agree with the AMR package", {
    skip_if_not_installed("AMR")
    set.seed(808)
    # the EUCAST ECOFF of ampicillin in E. coli as AMR holds it (wild type at or below 8 mg/L)
    bp <- AMR::clinical_breakpoints
    bp <- bp[bp$guideline == "EUCAST 2024" & bp$method == "MIC" & bp$ab == "AMP" & bp$mo == AMR::as.mo("B_ESCHR_COLI") &
             bp$type == "ECOFF", ][1, ]
    expect_equal(bp$breakpoint_S, bp$breakpoint_R)
    raw <- oracle_read(rnorm(200, 2.5, 1.5))
    b <- mic_to_interval(raw, panel = oracle_plate)
    s <- mic_cutoff_scan(b, factor(rep(c("A", "B"), each = 100)), breakpoint = bp$breakpoint_R, n_perm = 999, seed = 1)
    sir <- suppressMessages(suppressWarnings(as.character(AMR::as.sir(AMR::as.mic(raw), mo = "B_ESCHR_COLI", ab = "AMP",
                                                                           guideline = "EUCAST 2024", breakpoint_type = "ECOFF",
                                                                           info = FALSE))))
    expect_false(anyNA(sir))
    resistant <- sir %in% c("R", "NWT")
    expect_equal(s$breakpoints$above_reference, mean(resistant[1:100]))
    expect_equal(s$breakpoints$above_comparison, mean(resistant[101:200]))
})
