# The printed sentences must stay true when the data are unusual: no MIC outside
# the plate, no plate given, an adjusted report, a laboratory missing for some rows.
said <- function(x) gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
taken <- function(d, panels, ...) suppressWarnings(import_mic_table(d, panels, "mic", "plate", default_unit = "mg/L", ...))
compared <- function(x, formula = bounds ~ arm, profiles = data.frame(arm = c("a", "b")), ...)
    mic_contrast_report(x, formula, profiles, "B", "D", uncertainty = "model", single_pair = TRUE, ...)

test_that("the import speaks of a limit only if an isolate has one", {
    d <- data.frame(arm = c("a", "b"), plate = "P", mic = "2", n = c(5, 6))
    s <- said(taken(d, list(P = c(1, 2)), count = "n"))
    expect_match(s, "All 11 isolates have an MIC inside the tested range of the plate.", fixed = TRUE)
    expect_no_match(s, "for the others", fixed = TRUE)
    s <- said(taken(data.frame(plate = "P", mic = "2"), list(P = c(1, 2))))
    expect_match(s, "^The only MIC result lies inside the tested range of the plate\\.")
    d$mic <- c("<=1", ">2")
    s <- said(taken(d, list(P = c(1, 2)), count = "n"))
    expect_match(s, "None of the 11 isolates has an MIC inside the tested range of the plate; only a limit is known (<= or >).", fixed = TRUE)
    d$mic <- c("zz", NA)
    s <- said(taken(d, list(P = c(1, 2)), count = "n"))
    expect_match(s, "^No isolate has a readable MIC\\.")
    expect_no_match(s, "0 of 0", fixed = TRUE)
})

test_that("a bad row that stands for no isolate is not counted as an isolate", {
    d <- data.frame(arm = "a", plate = "P", mic = c("2", "zz"), n = c(5, 0))
    expect_warning(import_mic_table(d, list(P = c(1, 2)), "mic", "plate", default_unit = "mg/L", count = "n"),
                   "1 of 2 rows could not be read, but it stands for 0 isolates", fixed = TRUE)
    s <- said(taken(d, list(P = c(1, 2)), count = "n"))
    expect_no_match(s, "No MIC is missing or unreadable", fixed = TRUE)
    expect_match(s, "1 row without a readable MIC stands for 0 isolates", fixed = TRUE)
})

test_that("a grouping column keeps its values when its name is also a heading", {
    d <- data.frame(rows = c("first", "second"), isolates = c("k", "l"), plate = "P", mic = c("2", "<=1"), n = c(5, 6))
    s <- said(taken(d, list(P = c(1, 2)), count = "n", by = c("rows", "isolates")))
    expect_match(s, "first k 1 5 0 (0.0%) 5 (100.0%)", fixed = TRUE)
    x <- taken(data.frame(arm = rep(c("MIC", "MIC (mg/L)"), each = 2), plate = "P", mic = c("2", "4"), n = 5:8), list(P = c(1, 2, 4)), count = "n")
    s <- said(mic_common_grid(compared(x, profiles = data.frame(arm = c("MIC", "MIC (mg/L)")))))
    expect_match(s, "2 5 (45.5%) 7 (46.7%)", fixed = TRUE)
})

test_that("the resolution report gives the counted MIC50 also when the report is adjusted", {
    d <- data.frame(arm = rep(c("a", "b"), each = 6), plate = "P", mic = rep(c("<=1", "2", ">2"), 4),
                    lab = rep(rep(c("L1", "L2"), each = 3), 2), n = c(90, 5, 5, 1, 2, 7, 9, 1, 1, 30, 30, 60))
    x <- taken(d, list(P = c(1, 2)), count = "n", laboratory = "lab")
    r <- compared(x, bounds ~ arm + lab, data.frame(arm = c("a", "b"), lab = "L1"))
    z <- mic_resolution_report(r)
    # 91 of 110 isolates are <=1, so the MIC50 of the isolates cannot be 2
    counted <- lapply(c("a", "b"), function(g) mic_quantile_bounds(x$data$bounds[d$arm == g, ], count = d$n[d$arm == g])$mic)
    expect_equal(z$counted$mic, unlist(counted))
    expect_equal(counted[[1L]][1L], "<=1")
    expect_equal(z$sample$mic, c("2", ">2", "<=1", ">2"))
    s <- said(z)
    expect_match(s, "a 110 91 (82.7%) 12 (10.9%) 0 (0.0%) <=1 >2", fixed = TRUE)
    expect_match(s, "Adjusted for lab, as in the report, they are: MIC50 2 and MIC90 >2 mg/L in a, MIC50 <=1 and MIC90 >2 mg/L in b.", fixed = TRUE)
    # the difference between the plates is adjusted in the same way and says so
    e <- d
    e$plate <- rep(c("P", "Q"), length.out = 12)
    e <- compared(taken(e, list(P = c(1, 2), Q = c(1, 2)), count = "n", laboratory = "lab"), bounds ~ arm + lab, data.frame(arm = c("a", "b"), lab = "L1"))
    expect_match(said(mic_panel_comparability(e)), "compared within the same lab", fixed = TRUE)
    # without adjustment nothing is said about it
    expect_no_match(said(mic_resolution_report(compared(x))), "Adjusted")
})

test_that("no limit is announced when every MIC lies inside the plate", {
    d <- data.frame(arm = rep(c("a", "b"), each = 2), plate = "P", mic = c("2", "4"), n = 5:8)
    s <- said(mic_resolution_report(compared(taken(d, list(P = c(1, 2, 4)), count = "n"))))
    expect_match(s, "The MIC of every isolate (11 in a and 15 in b) lies inside the tested range of the plate.", fixed = TRUE)
    expect_no_match(s, "only a limit", fixed = TRUE)
})

test_that("one concentration gives the warning also on a single plate, and two plates are both", {
    d <- data.frame(arm = rep(c("a", "b"), each = 2), plate = "P", mic = c("<=4", ">4"), n = 5:8)
    s <- said(mic_common_grid(compared(taken(d, list(P = 4), count = "n"))))
    expect_match(s, "Warning: with one concentration", fixed = TRUE)
    d <- data.frame(arm = rep(c("a", "b"), each = 2), plate = c("P", "Q"), mic = c("2", "4"), n = 5:8)
    r <- compared(taken(d, list(P = c(1, 2), Q = c(2, 4)), count = "n"))
    expect_match(said(mic_resolution_report(r)), "Only one concentration, 2 mg/L, is on both plates.", fixed = TRUE)
    expect_match(said(mic_resolution_report(r)), "Recoded to the shared concentration, 26 of 26", fixed = TRUE)
})

test_that("a laboratory missing for some isolates or not shared is reported as such", {
    d <- data.frame(arm = rep(c("a", "b"), each = 4), plate = "P", mic = c("<=1", "2"),
                    laboratory = c("L1", "L1", "L2", NA, "L1", "L2", "L2", "L2"), n = 3)
    r <- mic_panel_comparability(taken(d, list(P = c(1, 2)), count = "n"), group = "arm")
    expect_equal(r$missing, c("lab", "method"))
    s <- said(r)
    expect_match(s, "The laboratory is missing for some isolates, so its change was not checked.", fixed = TRUE)
    expect_match(s, "The test method was not given, so its change was not checked.", fixed = TRUE)
    e <- data.frame(arm = c("a", "c", "c", "b"), plate = "P", laboratory = c("L1", "L1", "L2", "L2"), mic = "2", n = 5)
    s <- said(mic_panel_comparability(taken(e, list(P = c(1, 2)), count = "n"), group = "arm", reference = "a", comparison = "b"))
    expect_match(s, paste("a and b have no laboratory in common. Their difference can be separated from the change of",
                          "laboratory only through other groups (c)"), fixed = TRUE)
})

test_that("values that join plates are not presented as counted", {
    v <- data.frame(plate = c(rep("A", 60), rep("B", 40)), mic = rep(c("<=4", "8", "1", "2", "4"), c(50, 10, 20, 10, 10)))
    v$b <- mic_to_interval(v$mic, panel = list(A = c(4, 8), B = c(.5, 1, 2, 4, 8))[v$plate])
    z <- turnbull_diagnostic(fit_micsurv(b ~ 1, v))
    expect_equal(z$quantiles$mic, c("2", ">2 to 8"))
    expect_equal(z$counted$mic, mic_quantile_bounds(v$b)$mic)
    s <- said(z)
    expect_match(s, "as if the isolates tested on each plate had the same distribution of MICs", fixed = TRUE)
    expect_match(s, "Without this assumption: MIC50 <=4 mg/L, MIC90 4 mg/L", fixed = TRUE)
    # <=4 is not outside the range of plate B, so the note names the plate that ended
    expect_no_match(s, "outside the tested range of the plate", fixed = TRUE)
    one <- turnbull_diagnostic(fit_micsurv(b ~ 1, v[v$plate == "B", ]))
    expect_no_match(said(one), "assumption", fixed = TRUE)
})

test_that("nothing is said about a plate that was not given", {
    u <- data.frame(mic = c("1", "1", "2", "2", "2", "4", "4", "8"))
    u$b <- mic_to_interval(u$mic, dilution_factor = 2)
    f <- fit_micsurv(b ~ 1, u)
    p <- predict_mic_quantiles(f, probs = c(.5, .9, .99))
    expect_equal(unique(p$range_basis), "observed")
    s <- said(p)
    expect_no_match(s, "no plate measured|highest tested|report >")
    expect_match(s, "1 of 3 values calculated by the model lies outside the concentrations found among the MICs", fixed = TRUE)
    expect_match(s, "The concentrations of the plate were not given", fixed = TRUE)
    expect_no_match(said(mic_quantile_report(f, probs = c(.5, .9, .99))), "no plate measured|highest tested|report >|not measured")
    # the plate given for some isolates only
    half <- u$b
    half$panel_min[1:4] <- 1
    half$panel_max[1:4] <- 4
    u$b <- half
    p <- predict_mic_quantiles(fit_micsurv(b ~ 1, u), probs = .99)
    expect_equal(unique(p$range_basis), "mixed")
    expect_match(said(p), "were not given for some isolates", fixed = TRUE)
})

test_that("a limit is advised only for a group that has isolates", {
    w <- data.frame(mic = rep(c("<=1", "2", "2", "4", "4", "8", ">8"), 2), age = rep(1:2, each = 7))
    f <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4, 8)) ~ age, w)
    s <- said(predict_mic_quantiles(f, data.frame(age = 9), probs = .9))
    expect_match(s, "no plate measured it", fixed = TRUE)
    expect_no_match(s, "report >8", fixed = TRUE)
    s <- said(predict_mic_quantiles(f, data.frame(age = 1)))
    expect_match(s, "report >8", fixed = TRUE)
    # the calculation alone does not say what the isolates show
    expect_match(s, "mic_quantile_report() puts the values from the MICs beside them", fixed = TRUE)
    s <- said(mic_quantile_report(f, data.frame(age = c(1, 1.5)), probs = .5))
    expect_match(s, "^Both values calculated by the model lie within the tested concentrations")
    expect_match(s, "agree with the MICs where the group has isolates", fixed = TRUE)
})

test_that("a missing limit gives its reason in one sentence", {
    w <- data.frame(mic = rep(c("<=1", "2", "4", ">4"), 30), arm = rep(c("a", "b"), each = 60), lab = rep(1:2, 60))
    f <- fit_micsurv(mic_to_interval(mic, panel = c(1, 2, 4)) ~ arm + lab, w, cluster = w$lab)
    s <- said(predict_mic_quantiles(f, data.frame(arm = "a", lab = 1)))
    expect_match(s, "Limits marked - are not available: ", fixed = TRUE)
    expect_no_match(s, "..", fixed = TRUE)
})

test_that("only a column of units is named in the resampling limits", {
    d <- data.frame(farm = rep(1:5, 4), arm = rep(c("a", "b"), each = 10))
    b <- mic_to_interval(rep(c("<=1", "2", "2", "4"), c(3, 7, 3, 7)), panel = c(1, 2, 4))
    limits <- function(...) mic_quantile_bound_ci(b, .5, ..., n_boot = 99L, seed = 1L)
    expect_equal(limits(cluster = d$farm)$cluster, "farm")
    expect_null(limits(cluster = d[, "farm"])$cluster)
    keep <- 1:20
    expect_equal(limits(cluster = d$farm[keep])$cluster, "farm")
    x <- limits(group = d$arm, reference = "a", comparison = "b")
    s <- said(x)
    if (grepl(" to ", s, fixed = TRUE)) expect_match(s, "means above 2 and at or below 8 mg/L", fixed = TRUE)
    expect_no_match(s, "do not fix the value", fixed = TRUE)
})

test_that("the audit names what the groups were adjusted for", {
    d <- expand.grid(arm = c("a", "b"), host = c("h1", "h2"), mic = c("<=1", "2", ">2"))
    d$n <- c(20, 30, 40, 10, 5, 9, 12, 40, 33, 2, 8, 11)
    d$plate <- "P"
    x <- taken(d, list(P = c(1, 2)), count = "n")
    a <- mic_panel_audit(compared(x, bounds ~ arm + host, data.frame(arm = c("a", "b"), host = "h1")))
    expect_match(said(a), "the same difference between the groups in every host", fixed = TRUE)
    expect_no_match(said(mic_panel_audit(compared(x))), "in every", fixed = TRUE)
})

test_that("the prediction check has no infinite percentage and names what was left out together", {
    x <- taken(data.frame(arm = c("a", "b"), plate = "P", mic = c("<=1", ">2"), n = c(50, 60)), list(P = c(1, 2)), count = "n")
    s <- said(mic_prediction_check(compared(x), folds = 2L, repeats = 2L))
    expect_no_match(s, "Inf|left out together")
    g <- expand.grid(arm = c("a", "b"), farm = 1:12, k = 1:5)
    g$mic <- rep(c("<=1", "2", ">2"), length.out = nrow(g))
    g$plate <- "P"
    m <- mic_contrast_report(taken(g, list(P = c(1, 2))), bounds ~ arm, data.frame(arm = c("a", "b")), "B", "D", cluster = "farm",
                             uncertainty = "cluster_jackknife_t", single_pair = TRUE)
    s <- said(mic_prediction_check(m, folds = 3L, repeats = 1L))
    expect_match(s, "Isolates with the same farm were left out together", fixed = TRUE)
    # a clear difference with an error of zero for the best method
    z <- mic_prediction_check(compared(x), folds = 2L, repeats = 2L)
    z$summary$brier[z$summary$model != "empirical"] <- .2
    z$iterations$brier[z$iterations$model != "empirical"] <- .2
    s <- said(z)
    expect_match(s, "were worse in each of the 2 repeats", fixed = TRUE)
    expect_no_match(s, "Inf", fixed = TRUE)
})
