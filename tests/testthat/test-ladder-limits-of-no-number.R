# When no number of isolates is enough at the percentages found, the limits still say from which number on it could be.
test_that("the limits stay in the printout and in the sentence when no number of isolates is enough", {
    count <- list(a = c(170, 60, 10, 10, 10, 40), b = c(110, 120, 15, 15, 10, 39))
    d <- do.call(rbind, lapply(names(count), function(g) data.frame(grp = g, mic = rep(c("1", "2", "4", "8", "16", ">16"), count[[g]]))))
    d$grp <- factor(d$grp); d$panel <- "P"; d$organism <- "X"; d$antibiotic <- "Y"
    x <- import_mic_table(d, list(P = 2^(-2:4)), "mic", "panel", default_unit = "mg/L")
    both <- data.frame(grp = factor(c("a", "b")))
    r <- mic_distribution_report(x, bounds ~ grp, both, "X", "Y", aft = FALSE, organism_col = "organism", antibiotic_col = "antibiotic")
    l <- mic_information_ladder(fit_micsurv(bounds ~ grp, x$data), both, mic_category_check(r, list("S or R" = 8), n_boot = 0L), uncertainty = "model")
    t <- l$table
    expect_identical(t$isolates_needed[3], Inf); expect_true(is.finite(t$needed_low[3])); expect_identical(t$needed_high[3], Inf)
    limits <- paste(format(t$needed_low[3], big.mark = ",", scientific = FALSE, trim = TRUE), "to no number")
    shown <- gsub("\\s+", " ", paste(capture.output(print(l)), collapse = " "))
    expect_match(shown, paste0("none suffices (", limits, ")"), fixed = TRUE)
    expect_match(shown, "at the percentages found here no number of isolates is enough", fixed = TRUE)
    expect_match(l$sentence, paste0("(", limits, ")"), fixed = TRUE)
})
