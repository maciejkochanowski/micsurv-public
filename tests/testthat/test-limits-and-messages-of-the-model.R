lab_data <- function() {
    set.seed(4)
    g <- 2^(-1:4)
    z <- data.frame(year = factor(rep(c("2019", "2020"), each = 120)), lab = factor(rep(1:12, 20)))
    x <- log(2) + .4 * (z$year == "2020") + rnorm(12, 0, .4)[z$lab] + .7 * stats::rlogis(240)
    z$bounds <- mic_to_interval(as.character(cut(x, c(-Inf, log(g), Inf), labels = c(paste0("<=", g[1L]), g[-1L], paste0(">", max(g))))), panel = g)
    z
}

test_that("MIC50 and MIC90 have limits by default when the laboratories are named", {
    fit <- fit_micsurv(bounds ~ year, lab_data(), cluster = "lab")
    both <- data.frame(year = factor(c("2019", "2020")))
    for (f in list(predict_mic_quantiles, mic_quantile_report)) {
        q <- f(fit, both)
        k <- f(fit, both, uncertainty = "cluster_cr2")
        expect_true(all(is.finite(q$conf.low) & is.finite(q$conf.high)))
        expect_identical(unique(q$method), "cluster_cr2")
        expect_equal(q[c("estimate", "conf.low", "conf.high")], k[c("estimate", "conf.low", "conf.high")])
    }
    # resampling, when it was asked for in the fit, stays the default
    drawn <- fit_micsurv(bounds ~ year, lab_data(), cluster = "lab", n_boot = 49L, seed = 1L)
    expect_identical(unique(predict_mic_quantiles(drawn, both)$method), "cluster_bootstrap")
})

test_that("a coefficient of one laboratory has no degrees of freedom, and the print says why it has no limits", {
    z <- lab_data()
    fit <- fit_micsurv(bounds ~ year + lab, z, cluster = "lab")
    t <- as.data.frame(tidy_micsurv(fit, uncertainty = "cluster_cr2"))
    one <- t$status == "unreplicated"
    expect_true(any(one))
    expect_true(all(is.na(t$df[one])) && all(is.finite(t$df[!one])))
    q <- predict_mic_quantiles(fit, data.frame(year = factor(c("2019", "2020")), lab = z$lab[1L]))
    shown <- gsub("\\s+", " ", paste(capture.output(print(q)), collapse = " "))
    expect_match(shown, "the value rests on one lab alone", fixed = TRUE)
})

test_that("the messages of the fit and of the table of fit say what to do", {
    z <- lab_data()
    g <- 2^(-1:4)
    z$one_side <- mic_to_interval(ifelse(z$year == "2020", ">16", "2"), panel = g)
    expect_error(fit_micsurv(one_side ~ year, z), "all only limits (<= or >), so the ratio has no finite value. mic_cutoff_scan()", fixed = TRUE)
    # two plates with the same ends and different concentrations between them
    d <- data.frame(plate = rep(c("P", "Q"), each = 40), mic = rep(c("1", "2", "4", "8"), 20))
    d$mic[d$plate == "Q" & d$mic == "2"] <- "4"
    plates <- list(P = c(1, 2, 4, 8), Q = c(1, 4, 8))
    d$bounds <- mic_to_interval(d$mic, panel = plates[d$plate])
    fit <- fit_micsurv(bounds ~ 1, d)
    expect_error(mic_fit_table(fit), "`panel`", fixed = TRUE)
    expect_error(mic_fit_table(fit, panels = plates), "`panel`", fixed = TRUE)
    expect_equal(sum(mic_fit_table(fit, panels = plates, panel = d$plate)$table$observed), 80)
})
