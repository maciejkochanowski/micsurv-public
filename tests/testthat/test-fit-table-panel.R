test_that("plates with the same limits and different concentrations are told apart by `panel`", {
    grids <- list(A = c(.25, .5, 1, 2), B = c(.25, 1, 2))
    set.seed(3)
    d <- data.frame(lab = rep(c("A", "B"), each = 200), arm = rep(c("early", "late"), 200))
    value <- 2^(rnorm(400, 0, 1.2) + (d$arm == "late") * .8)
    reading <- function(v, g) ifelse(v <= min(g), paste0("<=", min(g)), ifelse(v > max(g), paste0(">", max(g)),
        as.character(vapply(v, function(x) min(c(g[g >= x], Inf)), numeric(1)))))
    d$mic <- ifelse(d$lab == "A", reading(value, grids$A), reading(value, grids$B))
    fit <- fit_micsurv(mic_to_interval(mic, panel = unname(grids[lab])) ~ arm + lab, d)
    expect_error(mic_fit_table(fit, by = "arm"), "does not match a cell")
    expect_error(mic_fit_table(fit, panels = grids, by = "arm"), "No single supplied panel")
    t <- mic_fit_table(fit, panels = grids, by = "arm", panel = "lab")
    expect_equal(sum(t$table$observed), 400)
    expect_equal(sum(t$table$expected), 400, tolerance = 1e-8)
    expect_equal(as.integer(table(t$table$panel)), c(10L, 8L))
    a <- t$table[t$table$panel == "B" & t$table$group == "early", ]
    expect_equal(a$observed, as.numeric(table(factor(d$mic[d$lab == "B" & d$arm == "early"],
                                                     c("<=0.25", "1", "2", ">2")))))
    expect_equal(mic_fit_table(fit, panels = grids, by = "arm", panel = d$lab)$table, t$table)
    expect_error(mic_fit_table(fit, panels = grids["A"], panel = "lab"), "No supplied panel is named B")
    expect_error(mic_fit_table(fit, panel = "lab"), "needs `panels`")
})
