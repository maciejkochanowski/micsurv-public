test_that("Joerling S2 keeps the original readings, real farms and complete counts", {
    path <- system.file("extdata", "joerling", package = "micsurv", mustWork = TRUE)
    raw <- read.csv(file.path(path, "isolates.csv"), fileEncoding = "UTF-8",
                    colClasses = c(farm = "character"))
    expect_equal(nrow(raw), 116L)
    expect_false(anyDuplicated(raw$isolate) > 0L)
    expect_equal(raw$isolate[raw$raw_mic == "ND"], "G502")
    expect_equal(raw$raw_mic[raw$isolate == "G465"], "0,5")

    mod <- new.env(parent = environment())
    sys.source(system.file("examples", "tiamulin.R", package = "micsurv"), envir = mod)
    d <- mod$read_tiamulin()
    expect_equal(nrow(d), 107L)
    expect_equal(sum(d$n), 115L)
    counts <- xtabs(n ~ farm + period, d)
    expect_equal(unname(as.vector(colSums(counts))), c(55, 60))
    expect_equal(unname(as.vector(colSums(counts > 0L))), c(53, 47))
    expect_equal(nrow(counts), 99L)
    expect_identical(rownames(counts)[counts[, 1L] > 0 & counts[, 2L] > 0], "31")

    records <- raw[raw$raw_mic != "ND", ]
    grid <- read.csv(file.path(path, "panel.csv"))$mg_L
    expect_equal(grid, c(.016,.031,.063,.125,.25,.5,1,2,4,8,16))
    records$bounds <- mic_to_interval(records$raw_mic, panel = grid)
    cells <- function(farm, period, bounds, weights) {
        key <- paste(farm, period, bounds$left, bounds$right)
        tapply(weights, key, sum)
    }
    expect_equal(cells(records$farm, records$period, records$bounds, rep(1L, nrow(records))),
                 cells(d$farm, d$period, d$bounds, d$n))
})

test_that("the installed farm comparison reproduces the primary model and deletions", {
    mod <- new.env(parent = environment())
    sys.source(system.file("examples", "tiamulin.R", package = "micsurv"), envir = mod)
    dest <- tempfile()
    out <- mod$analyse_tiamulin(dest, n_boot = 0L, families = "lognormal",
                                uncertainty = c("model", "cluster_jackknife_t"))
    expect_equal(out$contrasts$fold_change, rep(5.958115, 2), tolerance = 1e-5)
    expect_equal(nrow(out$deletions), 99L)
    expect_true(all(out$contrasts$conf.low < out$contrasts$fold_change))
    expect_true(all(out$contrasts$conf.high > out$contrasts$fold_change))
    expect_equal(sum(out$farms$early + out$farms$late), 115)
    expect_equal(sort(list.files(dest)), c("farm-period-counts.csv", "real-contrast.csv",
                                           "real-deletions.csv"))
})
