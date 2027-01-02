# Published summaries recomputed from the MICs that come with the package.

test_that("the tiamulin MIC50 and range of Joerling et al. (2018) are recomputed", {
    # PLoS One 13:e0190928, Results: "MIC values ranged from <=0.016 ug/ml to >16 ug/ml for tiamulin (MIC50: 2 ug/ml)"
    ex <- system.file("extdata", "joerling", package = "micsurv")
    d <- utils::read.csv(file.path(ex, "isolates.csv"), colClasses = "character")
    plate <- utils::read.csv(file.path(ex, "panel.csv"))$mg_L
    b <- mic_to_interval(gsub(",", ".", d$raw_mic), panel = plate, invalid = "report")
    ok <- !is.na(b$left)
    expect_identical(sum(!ok), 1L)                       # the isolate recorded as ND
    expect_identical(mic_quantile_bounds(b[ok, ], .5)$mic, "2")
    expect_identical(min(b$right[ok]), min(plate)); expect_identical(max(b$left[ok]), max(plate))
})

test_that("the tetracycline resistance of Mesa-Varona et al. (2021) is recomputed", {
    # Microorganisms 9:678, Tables 2 and 4, non-clinical E. coli, resistant above the NRI cut-off of 4 mg/L
    f <- utils::read.csv(system.file("extdata", "europe_poultry", "frequencies.csv", package = "micsurv"), colClasses = "character")
    f$n <- as.integer(f$n)
    published <- data.frame(country = rep(c("France", "Germany"), each = 4), host = rep(rep(c("Broiler", "Turkey"), each = 2), 2),
                            year = rep(c("2014", "2016"), 4), n = c(227, 188, 239, 182, 230, 177, 184, 188),
                            resistant = c(63.4, 62.2, 75.3, 67.6, 33.5, 28.8, 56.0, 43.6))
    ours <- vapply(seq_len(nrow(published)), function(i) {
        k <- f[f$country == published$country[i] & f$host == published$host[i] & f$year == published$year[i], ]
        b <- mic_to_interval(rep(k$reading, k$n), panel = c(2, 4, 8, 16, 32, 64))
        expect_identical(nrow(b), as.integer(published$n[i]))
        round(100 * mean(b$left >= 4), 1)
    }, 1)
    # seven of eight agree to the printed decimal; French broilers of 2016 differ by the one isolate at 8 mg/L,
    # which lies above the cut-off of 4 mg/L (118 of 188 against the printed 62.2%, 117 of 188)
    expect_equal(ours[-2], published$resistant[-2])
    expect_equal(ours[2], round(100 * 118 / 188, 1)); expect_equal(published$resistant[2], round(100 * 117 / 188, 1))
})
