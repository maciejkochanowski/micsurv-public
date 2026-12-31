plate <- 2^(-2:4)
labels <- c("<=0.25", "0.5", "1", "2", "4", "8", "16", ">16")
# n isolates per concentration cell, one row per laboratory and year
counted <- function(cells) {
    d <- do.call(rbind, lapply(names(cells), function(k) {
        part <- strsplit(k, " ")[[1]]
        data.frame(laboratory = part[1], year = part[2], reading = rep(labels, cells[[k]]))
    }))
    d$bounds <- mic_to_interval(d$reading, panel = plate)
    d$year <- factor(d$year, sort(unique(d$year)))
    d
}
low <- c(10, 30, 40, 15, 5, 0, 0, 0)
up1 <- c(0, 10, 30, 40, 15, 5, 0, 0)
up2 <- c(0, 0, 10, 30, 40, 15, 5, 0)
labs_of <- function(a, b, G = 8L) {
    cells <- list()
    for (g in seq_len(G)) {
        cells[[paste0("L", g, " a")]] <- a[[(g - 1L) %% length(a) + 1L]]
        cells[[paste0("L", g, " b")]] <- b[[(g - 1L) %% length(b) + 1L]]
    }
    counted(cells)
}

test_that("changes that differ between laboratories are not a change when the laboratory is the unit", {
    d <- labs_of(list(low, up1), list(up1, low))
    iso <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, n_perm = 999L, seed = 1L)
    lab <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = d$laboratory, n_perm = 999L, seed = 1L)
    expect_equal(lab$clusters, 8L)
    expect_gt(lab$p_value, .5)
    expect_false(lab$differ)
    # the same rises and falls in unequal numbers: isolates as units call it, laboratories do not
    d <- labs_of(list(low, low, low, up1), list(up1, up1, up1, low))
    iso <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, n_perm = 999L, seed = 1L)
    lab <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = d$laboratory, n_perm = 999L, seed = 1L)
    expect_true(iso$differ)
    expect_false(lab$differ)
    expect_match(lab$sentence, "variance between 8 clusters", fixed = TRUE)
})

test_that("a change that every laboratory shows is found with the laboratory as the unit", {
    d <- labs_of(list(low), list(up1))
    s <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = d$laboratory, n_perm = 1999L, seed = 2L)
    expect_true(s$differ)
    one <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = seq_len(nrow(d)), n_perm = 1999L, seed = 2L)
    plain <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, n_perm = 1999L, seed = 2L)
    expect_equal(one$p_value, plain$p_value)
})

test_that("with five laboratories the scan says that no p-value below 0.05 exists", {
    d <- labs_of(list(low), list(up1), G = 5L)
    s <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = d$laboratory, n_perm = 999L, seed = 3L)
    expect_false(s$differ)
    expect_match(s$sentence, "cannot give a p-value below", fixed = TRUE)
})

test_that("a shift of one dilution is not beyond a margin of one dilution, two dilutions are", {
    d <- labs_of(list(low), list(up1))
    s <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = d$laboratory, margin = 1, n_perm = 999L, seed = 4L)
    expect_true(s$differ)
    expect_false(s$beyond$differ)
    expect_match(s$sentence, "The difference is not shown to be larger than a shift of every MIC by one twofold dilution", fixed = TRUE)
    d <- labs_of(list(low), list(up2))
    s <- mic_cutoff_scan(d$bounds, d$year, strata = d$laboratory, cluster = d$laboratory, margin = 1, n_perm = 999L, seed = 4L)
    expect_true(s$beyond$differ)
    expect_equal(s$beyond$direction, "higher")
    r <- mic_cutoff_scan(d$bounds, factor(d$year, c("b", "a")), margin = 1, n_perm = 999L, seed = 4L)
    expect_equal(r$beyond$direction, "lower")
    expect_true(r$beyond$differ)
})

test_that("a subpopulation far above the rest is beyond the margin although most readings do not move", {
    emerging <- low + c(0, 0, 0, 0, 0, 0, 0, 25)
    d <- labs_of(list(low), list(emerging))
    s <- mic_cutoff_scan(d$bounds, d$year, margin = 1, n_perm = 999L, seed = 5L)
    expect_true(s$beyond$differ)
    expect_gt(s$beyond$above_higher, s$beyond$above_lower)
})

test_that("the series scan takes the laboratory as the unit and reports the margin", {
    a <- list(low, low, low, up1)
    b <- list(up1, up1, up1, low)
    cells <- list()
    for (g in 1:8) {
        cells[[paste0("L", g, " a")]] <- a[[(g - 1L) %% 4L + 1L]]
        cells[[paste0("L", g, " b")]] <- cells[[paste0("L", g, " c")]] <- b[[(g - 1L) %% 4L + 1L]]
    }
    d <- counted(cells)
    year <- as.character(d$year)
    s <- mic_series_scan(d$bounds, year, strata = d$laboratory, cluster = d$laboratory, margin = 1,
                         n_perm = 999L, seed = 6L)
    expect_false(s$table$differ[1])
    expect_true("beyond" %in% names(s$table))
    p <- mic_series_scan(d$bounds, year, strata = d$laboratory, n_perm = 999L, seed = 6L)
    expect_true(p$table$differ[1])
})

test_that("the ladder counts what laboratories add when each is its own stratum and cluster", {
    set.seed(7)
    d <- do.call(rbind, lapply(1:24, function(g) data.frame(laboratory = paste0("L", g), year = rep(c("a", "b"), each = 80),
        x = rnorm(160, rep(c(0, rnorm(1, .8, .8)), each = 80) + rnorm(1, 0, .5)))))
    k <- pmin(pmax(ceiling(d$x), -2), 5)
    d$reading <- labels[k + 3]
    d$year <- factor(d$year)
    d$plate <- "p"; d$organism <- "o"; d$antibiotic <- "x"
    tab <- import_mic_table(d, list(p = plate), value = "reading", panel = "plate", default_unit = "mg/L")
    pair <- data.frame(year = factor(c("a", "b")), laboratory = "L1")
    r <- suppressWarnings(mic_distribution_report(tab, bounds ~ year + laboratory, pair, "o", "x",
        strata = "laboratory", aft = FALSE, organism_col = "organism", antibiotic_col = "antibiotic"))
    check <- mic_category_check(r, list(cut = 2), cluster = "laboratory", n_boot = 0L, seed = 8, n_perm = 999L)
    at <- which(check$scan$cells$cuts == 2)
    expect_gt(check$scan$inflation[at], 3)
    fit <- suppressWarnings(fit_micsurv(bounds ~ year + laboratory, transform(tab$data, laboratory = factor(laboratory)), cluster = "laboratory"))
    pr <- data.frame(year = factor(c("a", "b")), laboratory = factor("L1", levels(factor(d$laboratory))))
    l <- mic_information_ladder(fit, pr, check, group = "year")$table
    row <- l[l$level == "plate reading", ]
    expect_lte(row$needed_low, row$isolates_needed)
    expect_lte(row$isolates_needed, row$needed_high)
    expect_lt(row$needed_high / row$needed_low, 100)
})

test_that("rounded concentration labels are read on a plate written in full, and unreadable readings are reported", {
    p <- c(.03125, .0625, .125, .25)
    b <- mic_to_interval(c("<=0.03", "0.06", "0.12", ">0.25", "0.032", "0.064"), panel = p)
    expect_equal(b$right, c(.03125, .0625, .125, Inf, .03125, .0625))
    expect_equal(mic_to_interval("0.125", panel = c(.06, .12, .25))$right, .12)
    expect_error(mic_to_interval("0.1", panel = p), "off_panel")
    d <- data.frame(reading = c("0.12", ">=0.25", "R"), plate = "p")
    expect_warning(import_mic_table(d, list(p = p), value = "reading", panel = "plate", default_unit = "mg/L"),
                   "2 of 3 MIC results could not be read", fixed = TRUE)
})

test_that("mic_compare gives one report with the controls", {
    d <- labs_of(list(low), list(up2))
    d$drug <- "x"
    other <- labs_of(list(low), list(low)); other$drug <- "y"
    second <- labs_of(list(low), list(up2)); second$drug <- "z"
    control <- labs_of(list(c(0, 0, 40, 0, 0, 0, 0, 0)), list(c(0, 0, 40, 0, 0, 0, 0, 0)))
    control$drug <- "x"
    r <- mic_compare(rbind(d, other, second), group = "year", antibiotic = "drug", drug = "x",
                     laboratory = "laboratory", control = control, breakpoint = 4, n_perm = 999L, seed = 9L)
    expect_s3_class(r, "mic_compare")
    expect_true(r$scan$beyond$differ)
    expect_equal(r$others$antibiotic, c("y", "z"))
    expect_equal(r$others$p_value[1], 1)
    expect_equal(r$others$same_direction, c(FALSE, TRUE))
    expect_false(r$control$differ)
    expect_match(paste(r$sentence, collapse = " "), "1 of 2 other antibiotics", fixed = TRUE)
    expect_match(paste(r$sentence, collapse = " "), "control strain show no change and rule out a shift of one twofold dilution", fixed = TRUE)
    expect_output(print(r), "8 laboratories")
    plain <- mic_compare(d, group = "year", n_perm = 999L, seed = 9L)
    expect_match(paste(plain$sentence, collapse = " "), "No laboratory is given", fixed = TRUE)
})

test_that("a small group in every laboratory does not by itself make a difference", {
    # 8 laboratories, 200 reference and 3 comparison isolates each, all drawn alike;
    # none of the comparison isolates lies above 1 mg/L
    ref <- c(`<=0.5` = 100L, `1` = 80L, `2` = 16L, `4` = 4L)
    d <- do.call(rbind, lapply(seq_len(8L), function(g) data.frame(
        reading = c(rep(names(ref), ref), c("<=0.5", "<=0.5", "1")),
        group = rep(c("reference", "comparison"), c(200L, 3L)), laboratory = paste0("L", g))))
    d$group <- factor(d$group, levels = c("reference", "comparison"))
    bounds <- mic_to_interval(d$reading, panel = c(0.5, 1, 2, 4, 8))
    s <- mic_cutoff_scan(bounds, d$group, strata = d$laboratory, cluster = d$laboratory,
                         n_perm = 1999L, seed = 3L)
    expect_false(s$differ)
})
