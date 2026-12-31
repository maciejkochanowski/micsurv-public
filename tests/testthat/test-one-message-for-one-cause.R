# The reason why a model has no answer must not depend on whether survreg() stops by itself (it does in survival 3.7, not in 3.8).
one_group_all_limits <- function(reference) {
    z <- data.frame(year = factor(rep(c("2019", "2020"), each = 40)), MIC = c(rep_len(reference, 40), rep(">16", 40)))
    z$bounds <- mic_to_interval(z$MIC, panel = 2^(-1:4)); z
}

test_that("a group with limits only is named as the cause, before and after the fit", {
    for (reference in list("2", c("1", "2", "4"))) {
        z <- one_group_all_limits(reference)
        expect_error(fit_micsurv(bounds ~ year, z), "all only limits (<= or >), so the ratio has no finite value", fixed = TRUE)
        z$y <- micsurv:::mic_surv_response(z$bounds, nrow(z))
        fit <- list(y = z$y, x = model.matrix(~ year, z), model = model.frame(y ~ year, z), dist = "loglogistic")
        expect_error(micsurv:::check_aft_information(fit), "all only limits (<= or >), so the ratio has no finite value", fixed = TRUE,
                     class = "micsurv_location_unbounded")
    }
})

test_that("MICs without any spread within a group are explained and lead to another function", {
    z <- data.frame(year = factor(rep(c("2019", "2020"), each = 40)), MIC = rep(c("2", "4"), each = 40))
    z$bounds <- mic_to_interval(z$MIC, panel = 2^(-1:4))
    e <- expect_error(fit_micsurv(bounds ~ year, z), class = "micsurv_scale_boundary")
    expect_match(conditionMessage(e), "The MICs do not show how much they vary within a group", fixed = TRUE)
    expect_match(conditionMessage(e), "mic_cutoff_scan() and mic_quantile_bounds() still compare the groups.", fixed = TRUE)
    expect_false(grepl("reading|interval closure|touching", conditionMessage(e)))
})
