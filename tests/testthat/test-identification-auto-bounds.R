# Called with a fitted model and no bounds, the report reads from the readings of that
# model whether they fix the ratio. It must not print a ratio that rests on the assumed
# shape, and it must agree with the bounds a user would compute by hand.

auto_plate <- function(n = 300, shift = 3, seed = 5) {
    set.seed(seed)
    year <- factor(rep(c("2017", "2018"), each = n))
    v <- exp(stats::rnorm(2 * n, log(64) + ifelse(year == "2018", log(shift), 0), 1))
    d <- data.frame(year = year, reading = as.character(cut(v, c(-Inf, 2, 4, 8, 16, 32, Inf),
        labels = c("<=2", "4", "8", "16", "32", ">32"))), stringsAsFactors = FALSE)
    d$bounds <- mic_to_interval(d$reading, panel = c(2, 4, 8, 16, 32))
    d
}

test_that("a median beyond the plate withholds the ratio without bounds being passed", {
    d <- auto_plate()
    pair <- data.frame(year = factor(c("2017", "2018")))
    m <- fit_micsurv(bounds ~ year, d)
    r <- mic_identification_report(m, pair, uncertainty = "model")
    expect_true(r$table$bound_checked)
    expect_equal(r$table$branch, 3L)
    expect_true(is.na(r$table$ratio))
    expect_equal(r$table$sentence, "These MICs do not show how many times the median MIC of 2018 differs from that of 2017.")
    # the same decision and the same range as with the bounds computed by hand
    lim <- mic_quantile_bound_ci(d$bounds, probs = .5, group = d$year, reference = "2017", comparison = "2018",
                                 n_boot = 20L, seed = 1L)
    by_hand <- mic_identification_report(m, pair, uncertainty = "model", bounds = lim)
    expect_equal(r$table$branch, by_hand$table$branch)
    expect_equal(r$table$sentence, by_hand$table$sentence)
    ratio <- lim$table[lim$table$target == "ratio", ]
    expect_equal(c(r$table$bound_low, r$table$bound_high), c(ratio$lower, ratio$upper))
    expect_output(print(r), "The MICs alone set no limit to the ratio of the two MIC50.", fixed = TRUE)
})

test_that("both medians on the plate leave the ratio in place, and bounds passed in are used as given", {
    set.seed(8)
    year <- factor(rep(c("a", "b"), each = 300))
    v <- exp(stats::rnorm(600, log(4) + ifelse(year == "b", log(2), 0), .5))
    d <- data.frame(year = year, reading = as.character(cut(v, c(-Inf, 1, 2, 4, 8, 16, 32, Inf),
        labels = c("<=1", "2", "4", "8", "16", "32", ">32"))), stringsAsFactors = FALSE)
    d$bounds <- mic_to_interval(d$reading, panel = c(1, 2, 4, 8, 16, 32))
    pair <- data.frame(year = factor(c("a", "b")))
    m <- fit_micsurv(bounds ~ year, d)
    r <- mic_identification_report(m, pair, uncertainty = "model")
    expect_true(r$table$bound_checked)
    expect_false(r$table$bound_open)
    expect_lt(r$table$branch, 3L)
    expect_true(is.finite(r$table$ratio))
    expect_true(is.na(r$table$share_on_plate))
    open <- data.frame(target = "ratio", prob = .5, lower = 2, upper = Inf)
    lim <- mic_identification_report(m, pair, uncertainty = "model", bounds = open)
    expect_equal(lim$table$branch, 3L)
    expect_match(lim$table$sentence, "was more than 2 times that in a;", fixed = TRUE)
    expect_null(lim$within)
})

test_that("with laboratories held equal the medians are read within each laboratory", {
    set.seed(3)
    lab <- factor(rep(sprintf("lab%02d", 1:10), each = 80))
    year <- factor(rep(rep(c("2019", "2020"), each = 40), 10))
    # Five laboratories read a plate that starts above the medians, three a plate that ends
    # below them, and two a plate that holds them. Taken together the readings place both
    # medians between two concentrations, yet only two laboratories can tell where they lie.
    plate <- list(c(1, 2, 4), c(.06, .12, .25), c(.06, .12, .25, .5, 1, 2, 4))[rep(c(1, 2, 3), c(5, 3, 2))[as.integer(lab)]]
    v <- exp(stats::rnorm(800, log(.5) + ifelse(year == "2020", log(1.4), 0), .8))
    read <- function(x, p) if (x <= p[1]) paste0("<=", p[1]) else if (x > p[length(p)]) paste0(">", p[length(p)]) else
        as.character(p[which(x <= p)[1]])
    d <- data.frame(year = year, laboratory = lab, reading = mapply(read, v, plate), stringsAsFactors = FALSE)
    d$bounds <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) mic_to_interval(d$reading[i], panel = plate[[i]])))
    attr(d$bounds, "scale") <- "raw"; attr(d$bounds, "unit") <- "mg/L"
    pair <- data.frame(year = factor(c("2019", "2020")), laboratory = factor("lab01", levels(lab)))
    m <- fit_micsurv(bounds ~ year + laboratory, d, cluster = "laboratory")
    r <- mic_identification_report(m, pair, group = "year", uncertainty = "cluster_cr2")
    # the readings of the two years taken together fix the ratio from both sides
    expect_true(r$table$bound_low > 0 && is.finite(r$table$bound_high))
    expect_equal(r$table$levels, 10L)
    expect_equal(r$table$levels_on_plate, 2L)
    expect_equal(r$table$share_on_plate, .2)
    expect_equal(r$table$branch, 3L)
    expect_equal(r$table$sentence, "These MICs do not show how many times the median MIC of 2020 differs from that of 2019.")
    expect_match(r$table$reason, "With each laboratory taken separately, both MIC50 lie on the plate in only 2 of 10, which hold 20.0% of the isolates.",
                 fixed = TRUE)
    # the sentences are read without the breaks between the lines
    said <- paste(trimws(utils::capture.output(print(r))), collapse = " ")
    expect_match(said, "With each laboratory taken separately, both MIC50 lie on the plate in 2 of 10 (20.0% of the isolates).", fixed = TRUE)
    expect_match(said, "The MICs alone, with every laboratory taken together, place the ratio of the two MIC50 between ", fixed = TRUE)
    # with a lower share asked for, the ratio stays
    kept <- mic_identification_report(m, pair, group = "year", uncertainty = "cluster_cr2", min_share = .2)
    expect_lt(kept$table$branch, 3L)
    expect_true(is.finite(kept$table$ratio))
    expect_error(mic_identification_report(m, pair, group = "year", uncertainty = "cluster_cr2", min_share = 0), "min_share")
})

test_that("a contrast handed over without its model carries what the readings fix", {
    d <- auto_plate()
    pair <- data.frame(year = factor(c("2017", "2018")))
    m <- fit_micsurv(bounds ~ year, d)
    cc <- cluster_contrast(m, pair, uncertainty = "model")
    r <- mic_identification_report(cc, uncertainty = "model")
    expect_true(r$table$bound_checked)
    expect_equal(r$table, mic_identification_report(m, pair, uncertainty = "model")$table)
    # a contrast from elsewhere carries no readings, and the report says that nothing was checked
    cc$plate_bounds <- NULL
    r <- mic_identification_report(cc, uncertainty = "model")
    expect_false(r$table$bound_checked)
    expect_true("not checked" %in% r$evidence$value)
    expect_match(r$sentence, "Whether the plates reach both medians was not checked.", fixed = TRUE)
    expect_output(print(r), "Not checked: whether the MICs alone fix this ratio.", fixed = TRUE)
})
