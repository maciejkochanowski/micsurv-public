# Sentences and marks of the fitted ratio where the data or the formula are less usual:
# no intercept, names with spaces, interactions, a laboratory held equal, one laboratory,
# a group above the plate, and hundreds of herds.
corner_dogs <- function() {
    d <- utils::read.csv(system.file("extdata", "fda_dogs_spseud_cefovecin_2023_2024.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    plates <- unique(d$plate)
    panels <- stats::setNames(lapply(strsplit(plates, " "), as.numeric), paste0("P", seq_along(plates)))
    d$p <- names(panels)[match(d$plate, plates)]
    d$year <- factor(d$year)
    import_mic_table(d, panels, "reading", "p", default_unit = "mg/L", count = "n", laboratory = "laboratory")
}
corner_pigs <- function() {
    d <- utils::read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv",
        package = "micsurv", mustWork = TRUE), colClasses = c(reading = "character"))
    d <- d[d$year != 2019, ]
    d$year <- factor(d$year)
    d$bounds <- mic_to_interval(d$reading, panel = 2^(0:5))
    d
}
corner_years <- data.frame(year = factor(c("2023", "2024")))
corner_text <- function(x) gsub("\\s+", " ", paste(capture.output(print(x)), collapse = " "))
# the words that reach a plot, with the size of the letters
corner_page <- function(draw, width = 7, height = 5) {
    path <- tempfile(fileext = ".pdf")
    on.exit(unlink(path))
    grDevices::pdf(path, width = width, height = height, compress = FALSE, useKerning = FALSE)
    draw()
    grDevices::dev.off()
    page <- grep("T[jJ]", readLines(path, warn = FALSE), value = TRUE, useBytes = TRUE)
    place <- regmatches(page, regexec("([-0-9.]+) ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) ([-0-9.]+) Tm \\((.*)\\) Tj", page))
    place <- place[lengths(place) == 8L]
    # a label turned by 90 degrees has its size in the second number
    data.frame(size = vapply(place, function(p) max(abs(as.numeric(p[2:3]))), numeric(1)),
               x = as.numeric(vapply(place, `[`, "", 6L)), text = vapply(place, `[`, "", 8L))
}

test_that("a formula without an intercept shows MICs of the groups and calls none of them a ratio", {
    d <- corner_dogs()$data
    m <- fit_micsurv(bounds ~ 0 + year, d, count = n)
    effects <- tidy_micsurv(m)
    q <- predict_mic_quantiles(m, corner_years, probs = .5)
    expect_equal(effects$fold_change, q$estimate, tolerance = 1e-10)
    expect_identical(effects$compares, rep("location", 2L))
    for (x in list(m, effects)) {
        text <- corner_text(x)
        expect_match(text, "these rows are not ratios: each is the MIC of one group in mg/L (MIC50)", fixed = TRUE)
        expect_no_match(text, "Ratios of MICs|1 = no difference|twofold dilution higher")
    }
    expect_match(corner_text(summary(m)), "fold_change of year2023, year2024 is no ratio", fixed = TRUE)
    # the location of the weibull distribution is not its median
    w <- fit_micsurv(bounds ~ 0 + year, d, count = n, dist = "weibull")
    expect_equal(tidy_micsurv(w)$fold_change, predict_mic_quantiles(w, corner_years, probs = 1 - exp(-1))$estimate)
    expect_match(corner_text(w), "in mg/L (MIC63)", fixed = TRUE)
    page <- corner_page(function() plot_micsurv(m, "forest"))
    expect_true("MIC \\(mg/L, log scale\\)" %in% page$text)
    expect_false(any(grepl("Ratio", page$text)))
    # beside a second predictor both kinds of rows are told apart
    d$source <- factor(rep(c("skin", "ear"), length.out = nrow(d)))
    both <- fit_micsurv(bounds ~ 0 + year + source, d, count = n)
    expect_identical(tidy_micsurv(both)$compares, c("location", "location", "two groups"))
    text <- corner_text(both)
    expect_match(text, "these rows are not ratios", fixed = TRUE)
    expect_match(text, "For source skin the MICs are", fixed = TRUE)
})

test_that("a column name with a space keeps the group names and the warning about the plate", {
    d <- corner_pigs()
    d$`year of slaughter` <- d$year
    plain <- tidy_micsurv(fit_micsurv(bounds ~ year, d, count = n))
    m <- fit_micsurv(bounds ~ `year of slaughter`, d, count = n)
    effects <- tidy_micsurv(m)
    expect_equal(effects$fold_change, plain$fold_change)
    expect_identical(effects$fixed_by_plate, FALSE)
    expect_identical(effects$comparison_label, "year of slaughter 2018")
    text <- corner_text(m)
    expect_match(text, "The plates do not reach the MIC50 of both groups", fixed = TRUE)
    expect_match(text, "year of slaughter 2018 vs 2017", fixed = TRUE)
})

test_that("rows that compare no two groups say so and that the plate was not checked", {
    d <- corner_dogs()$data
    d$sex <- factor(rep(c("f", "m"), length.out = nrow(d)))
    d$age <- rep(c(1, 4, 9), length.out = nrow(d))
    crossed <- fit_micsurv(bounds ~ year * sex, d, count = n)
    text <- corner_text(crossed)
    expect_match(text, "year2024, sexm, year2024:sexm: not a ratio of two groups by itself", fixed = TRUE)
    expect_match(text, "not checked against the plates", fixed = TRUE)
    expect_no_match(text, "for one unit more")
    trend <- fit_micsurv(bounds ~ age, d, count = n)
    expect_match(corner_text(trend), "age: the ratio for one unit more, from the trend over all isolates", fixed = TRUE)
    expect_match(corner_text(trend), "was not checked", fixed = TRUE)
    p <- data.frame(age = c(1, 9))
    for (x in list(cluster_contrast(trend, p), compare_micsurv_dist(bounds ~ age, d, p, count = n))) {
        expect_true(all(is.na(x$table$fixed_by_plate)))
        expect_match(corner_text(x), "The plates were not checked for this ratio", fixed = TRUE)
    }
    # 2017 and 2019: two groups on the plate, but the coefficient is that of one year
    d$when <- ifelse(d$year == "2023", 2017, 2019)
    two <- fit_micsurv(bounds ~ when, d, count = n)
    effects <- tidy_micsurv(two)
    expect_true(effects$fixed_by_plate)
    expect_true(is.na(effects$comparison_label))
    expect_equal(effects$fold_change^2, cluster_contrast(two, data.frame(when = c(2017, 2019)))$table$ratio)
    expect_match(corner_text(two), "when: the ratio for one unit more", fixed = TRUE)
})

test_that("laboratories are counted for the groups that were counted, not for what is held equal", {
    d <- corner_dogs()$data
    # one sex is known from few laboratories only
    some <- unique(d$laboratory)[1:5]
    d$sex <- factor(ifelse(d$laboratory %in% some & seq_len(nrow(d)) %% 2 == 0, "f", "m"))
    m <- fit_micsurv(bounds ~ year * sex, d, count = n, cluster = laboratory)
    p <- data.frame(year = c("2023", "2024"), sex = "f")
    cc <- cluster_contrast(m, p)
    expect_equal(cc$table$n_reference_clusters, 40L)
    cmp <- compare_micsurv_dist(bounds ~ year * sex, d, p, count = n, cluster = laboratory)
    for (x in list(cc, cmp)) {
        text <- corner_text(x)
        expect_match(text, "For year 2024, sex f the MICs are", fixed = TRUE)
        expect_match(text, "40 with year 2023, 40 with year 2024, 40 with both", fixed = TRUE)
    }
})

test_that("the report names the laboratory that its MIC50 and MIC90 belong to", {
    x <- corner_dogs()
    p <- data.frame(year = factor(c("2023", "2024")), laboratory = "Nebraska / NAHLN")
    r <- mic_contrast_report(x, bounds ~ year + laboratory, p, "Staphylococcus pseudintermedius", "cefovecin",
                             cluster = "laboratory", single_pair = TRUE)
    text <- corner_text(r)
    expect_match(text, sprintf("%d with year 2023, laboratory Nebraska / NAHLN and %d with year 2024, laboratory Nebraska / NAHLN",
        r$table$n_reference_profile, r$table$n_comparison_profile), fixed = TRUE)
    expect_match(text, "year 2023, laboratory Nebraska / NAHLN MIC50", fixed = TRUE)
    # the ratio itself is the same in every laboratory
    expect_match(text, "For year 2024 the MICs are 1.21 times those for year 2023", fixed = TRUE)
})

test_that("a missing interval or ratio is explained in words", {
    d <- corner_dogs()$data
    d$one <- "a"
    single <- fit_micsurv(bounds ~ year, d, count = n, cluster = one)
    log_words <- "Independent replication|improving direction|one-sided|AFT|[Cc]luster (refits|deletions)|this target"
    # resampling was asked for by name, and there is no second unit to draw
    for (x in list(tidy_micsurv(single, uncertainty = "cluster_bootstrap"),
                   cluster_contrast(single, corner_years, uncertainty = "cluster_bootstrap"))) {
        expect_match(corner_text(x), "No interval was calculated: the comparison falls away when a single one is left out", fixed = TRUE)
        expect_no_match(corner_text(x), log_words)
    }
    labs <- fit_micsurv(bounds ~ year + laboratory, d, count = n, cluster = laboratory)
    expect_match(corner_text(labs), "Rows without an interval: the comparison falls away when a single laboratory is left out", fixed = TRUE)
    high <- data.frame(reading = c("0.5", "1", "2", "4", ">4"), g = rep(c("a", "b"), c(4L, 1L)), n = c(3, 6, 7, 4, 20), plate = "P")
    imported <- import_mic_table(high, list(P = 2^(-1:2)), "reading", "plate", default_unit = "mg/L", count = "n")
    pair <- data.frame(g = c("a", "b"))
    cmp <- compare_micsurv_dist(bounds ~ g, imported$data, pair, count = n)
    r <- mic_contrast_report(imported, bounds ~ g, pair, "Escherichia coli", "colistin", single_pair = TRUE)
    for (x in list(cmp, r)) {
        text <- corner_text(x)
        expect_match(text, "No ratio of the MICs for g b and g a could be calculated: the MICs above or below", fixed = TRUE)
        expect_no_match(text, log_words)
    }
    # nothing was fitted, so nothing is compared by AIC
    expect_no_match(corner_text(cmp), "AIC")
})

test_that("one group alone gives a sentence and not an empty table", {
    m <- fit_micsurv(bounds ~ 1, corner_pigs(), count = n)
    expect_equal(nrow(tidy_micsurv(m)), 0L)
    expect_match(corner_text(tidy_micsurv(m)), "holds no ratio of MICs", fixed = TRUE)
})

test_that("a limit close to 1 is not rounded to 1", {
    expect_identical(plain_number(c(1, 1.0003, .9996, 1.004, 1.02, 119.7123)), c("1", "1.0003", "0.9996", "1.004", "1.02", "119.7"))
    text <- ratio_words(c("a", "b"), 1.2, 1.0003, 1.44, .95)[1L]
    expect_match(text, "interval 1.0003 to 1.44", fixed = TRUE)
    expect_match(text, "does not include 1", fixed = TRUE)
})

test_that("few laboratories are not said to narrow an interval that allows for them", {
    d <- corner_dogs()$data
    d <- d[d$laboratory %in% unique(d$laboratory)[1:3], ]
    m <- fit_micsurv(bounds ~ year, d, count = n, cluster = laboratory)
    expect_match(corner_text(cluster_contrast(m, corner_years)), "So few units bear on this comparison that the interval is itself uncertain", fixed = TRUE)
    expect_match(corner_text(cluster_contrast(m, corner_years, uncertainty = "cluster_sandwich")), "can be too narrow", fixed = TRUE)
})

test_that("the odds ratio names what is held equal and what it takes for granted", {
    d <- corner_dogs()$data
    d$sex <- factor(rep(c("f", "m"), length.out = nrow(d)))
    text <- corner_text(mic_ordinal_contrast(fit_micsurv(bounds ~ year + sex, d, count = n), "year"))
    expect_match(text, "with sex held equal", fixed = TRUE)
    expect_match(text, "taken to be the same at every tested concentration", fixed = TRUE)
    text <- corner_text(mic_ordinal_contrast(fit_micsurv(bounds ~ year, d, count = n), "year"))
    expect_no_match(text, "held equal")
})

test_that("the scale comparison speaks of other characteristics only when there are any", {
    d <- corner_dogs()$data
    d$sex <- factor(rep(c("f", "m"), length.out = nrow(d)))
    one <- corner_text(mic_scale_sensitivity(fit_micsurv(bounds ~ year, d, count = n), profiles = corner_years))
    expect_no_match(one, "other characteristics|with the same|held equal")
    two <- corner_text(mic_scale_sensitivity(fit_micsurv(bounds ~ year + sex, d, count = n),
                                             profiles = data.frame(year = c("2023", "2024"), sex = "f")))
    expect_match(two, "both groups with the same sex", fixed = TRUE)
})

test_that("plots mark a ratio that the plates do not fix and shrink with the layout", {
    d <- corner_pigs()
    m <- fit_micsurv(bounds ~ year, d, count = n)
    pair <- data.frame(year = c("2017", "2018"))
    cmp <- compare_micsurv_dist(bounds ~ year, d, pair, count = n)
    draws <- list(function() plot_micsurv(m, "forest"), function() plot(cmp),
                  function() plot(mic_scale_sensitivity(m, profiles = pair)))
    for (draw in draws) expect_true(any(grepl("the plates do not fix this ratio", corner_page(draw)$text, ignore.case = TRUE)))
    f <- fit_micsurv(bounds ~ year, corner_dogs()$data, count = n, cluster = laboratory)
    expect_false(any(grepl("do not fix", corner_page(function() plot_micsurv(f, "forest"))$text)))
    # row labels are never larger than the numbers on the axis, also in a layout
    page <- corner_page(function() {
        graphics::par(mfrow = c(3, 2))
        plot(compare_micsurv_dist(bounds ~ year, corner_dogs()$data, corner_years, count = n))
    })
    expect_true(all(page$size[page$text %in% c("loglogistic", "lognormal", "weibull")] <= page$size[page$text == "1.0"][1L]))
})

test_that("the interval that counts laboratories gives the numbers of its definition", {
    d <- corner_dogs()$data
    m <- fit_micsurv(bounds ~ year, d, count = n, cluster = laboratory)
    parts <- cr2_parts(m, as.character(m$bootstrap$cluster_id))
    # the definition: every herd h moves the contribution of every herd g
    direct <- function(gradient) {
        G <- parts$G
        base <- drop(parts$Ai %*% gradient)
        w <- lapply(parts$adjust, function(C) drop(crossprod(C, base)))
        v <- lapply(seq_len(G), function(g) drop(parts$Ai %*% (parts$blocks[[g]] %*% w[[g]])))
        move <- function(g, h) (if (g == h) w[[g]] else 0) - v[[g]]
        K <- function(blocks) {
            k <- matrix(0, G, G)
            blocks <- lapply(blocks, function(I) crossprod(symmetric_root(I)))
            for (h in seq_len(G)) for (i in seq_len(G)) for (j in seq_len(G))
                k[i, j] <- k[i, j] + sum(move(i, h) * (blocks[[h]] %*% move(j, h)))
            c(df = sum(diag(k))^2 / sum(k^2), expected = sum(diag(k)))
        }
        working <- K(parts$blocks)
        shift <- lapply(parts$blocks, function(I) drop(I %*% (gradient / sum(gradient^2))))
        gain <- 0
        for (g in seq_len(G)) for (h in seq_len(G)) gain <- gain + sum(move(g, h) * shift[[h]])^2
        between <- max(0, (cr2_contrast(parts, gradient)$variance - working[["expected"]]) / gain)
        varying <- K(Map(function(I, s) I + between * tcrossprod(s), parts$blocks, shift))
        c(df = min(working[["df"]], varying[["df"]]), df_working = working[["df"]], between = between)
    }
    for (gradient in list(c(0, 1, 0), c(1, 1, .7), c(.3, -1, 0))) {
        found <- cr2_contrast(parts, gradient)
        expect_equal(unlist(found[c("df", "df_working", "between")]), direct(gradient), tolerance = 1e-9)
    }
})

test_that("the default interval stays fast with many herds", {
    skip_on_cran()
    set.seed(11)
    herds <- data.frame(herd = rep(1:400, each = 6), group = rep(c("a", "b"), 1200))
    mic <- 2^pmin(5, pmax(-2, round(stats::rnorm(2400, stats::rnorm(400)[herds$herd] + (herds$group == "b"), 1.5))))
    herds$bounds <- mic_to_interval(as.character(mic), panel = 2^(-2:5))
    time <- system.time(cmp <- compare_micsurv_dist(bounds ~ group, herds, data.frame(group = c("a", "b")), cluster = herd))
    expect_true(all(cmp$table$ratio_method == "cluster_cr2" & is.finite(cmp$table$ratio_low)))
    # 12 seconds before the sums over all pairs of herds were written out, 1.6 now
    expect_lt(time[["user.self"]], 6)
})
