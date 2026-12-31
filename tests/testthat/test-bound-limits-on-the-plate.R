# The limits of MIC50 and MIC90 are tested concentrations, never a value between two of them.
test_that("resampling limits are concentrations of the plate", {
    plate <- 2^(-2:5)
    off <- 0L
    for (s in 1:40) {
        set.seed(s)
        lab <- rep(seq_len(7), each = 9)
        mic <- 2^pmin(5, pmax(-2, round(stats::rnorm(63, 0.5, 1.2) + stats::rnorm(7, 0, 0.8)[lab])))
        b <- mic_to_interval(as.character(mic), panel = plate)
        t <- mic_quantile_bound_ci(b, probs = c(.5, .9), cluster = lab, n_boot = 50L, seed = s)$table
        off <- off + sum(!t$ci_lower %in% c(0, plate)) + sum(!t$ci_upper %in% c(plate, Inf))
        # the limits never lie inside the values of the sample
        expect_true(all(t$ci_lower <= t$lower))
        expect_true(all(t$ci_upper >= t$upper))
    }
    expect_identical(off, 0L)
})

test_that("the limits of a ratio are ratios of tested concentrations", {
    plate <- 2^(-2:5)
    d <- data.frame(year = rep(c("first", "second"), each = 60), lab = rep(rep(1:6, each = 10), 2))
    set.seed(11)
    d$mic <- 2^pmin(5, pmax(-2, round(stats::rnorm(120, ifelse(d$year == "first", 0, 1), 1.2))))
    b <- mic_to_interval(as.character(d$mic), panel = plate)
    r <- mic_quantile_bound_ci(b, probs = .5, cluster = d$lab, group = d$year, reference = "first",
                               comparison = "second", n_boot = 50L, seed = 3)$table
    r <- r[r$target == "ratio", ]
    whole <- function(v) !is.finite(v) || v == 0 || abs(log2(v) - round(log2(v))) < 1e-9
    expect_true(whole(r$ci_lower))
    expect_true(whole(r$ci_upper))
})
