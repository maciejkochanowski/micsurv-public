plate <- 2^(-2:4)
labels <- c("<=0.25", "0.5", "1", "2", "4", "8", "16", ">16")
control_of <- function(...) {
    d <- do.call(rbind, lapply(list(...), function(p) data.frame(
        reading = rep(labels, p$cells), year = p$year, laboratory = p$laboratory)))
    d$bounds <- mic_to_interval(d$reading, panel = plate)
    d
}
part <- function(cells, year, laboratory = "L1") list(cells = cells, year = year, laboratory = laboratory)
isolates <- function() {
    low <- c(10, 30, 40, 15, 5, 0, 0, 0)
    high <- c(0, 10, 30, 40, 15, 5, 0, 0)
    do.call(control_of, unlist(lapply(paste0("L", 1:8), function(l) list(part(low, "a", l), part(high, "b", l))), FALSE))
}
said <- function(r) paste(r$sentence, collapse = " ")

test_that("few control readings are not reported as a test that did not move", {
    # the test moved by one whole dilution, and three readings per year cannot show it
    few <- control_of(part(c(0, 1, 2, 0, 0, 0, 0, 0), "a"), part(c(0, 0, 1, 2, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = few, n_perm = 999L, seed = 1L)
    expect_false(r$control$differ)
    expect_false(r$control$shift_excluded)
    expect_match(said(r), "do not rule out a shift of one twofold dilution", fixed = TRUE)
    # three identical readings per year say no more than that
    same <- control_of(part(c(0, 0, 3, 0, 0, 0, 0, 0), "a"), part(c(0, 0, 3, 0, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = same, n_perm = 999L, seed = 1L)
    expect_false(r$control$shift_excluded)
    expect_match(said(r), "do not rule out a shift of one twofold dilution", fixed = TRUE)
})

test_that("enough control readings rule out a shift of the test", {
    ok <- control_of(part(c(0, 4, 14, 2, 0, 0, 0, 0), "a"), part(c(0, 3, 15, 2, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", laboratory = "laboratory", control = ok, n_perm = 999L, seed = 1L)
    expect_false(r$control$differ)
    expect_true(r$control$shift_excluded)
    expect_lt(r$control$p_shift, .05)
    expect_match(said(r), "rule out a shift of one twofold dilution", fixed = TRUE)
    # also when every reading is the same
    same <- control_of(part(c(0, 0, 10, 0, 0, 0, 0, 0), "a"), part(c(0, 0, 10, 0, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = same, n_perm = 999L, seed = 1L)
    expect_true(r$control$shift_excluded)
})

test_that("a shift of one dilution in the control is never ruled out by many readings", {
    moved <- control_of(part(c(0, 10, 20, 10, 0, 0, 0, 0), "a"), part(c(0, 0, 10, 20, 10, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = moved, n_perm = 999L, seed = 1L)
    expect_true(r$control$differ)
    expect_false(r$control$shift_excluded)
    expect_match(said(r), "a change of the test itself is not excluded", fixed = TRUE)
    down <- control_of(part(c(0, 0, 10, 20, 10, 0, 0, 0), "a"), part(c(0, 10, 20, 10, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = down, n_perm = 999L, seed = 1L)
    expect_equal(r$control$direction, "lower")
    expect_false(r$control$shift_excluded)
})

test_that("a control strain read in one or two laboratories can show that the test moved", {
    moved <- control_of(part(c(0, 5, 15, 0, 0, 0, 0, 0), "a", "L1"), part(c(0, 0, 0, 5, 15, 0, 0, 0), "b", "L1"),
                        part(c(0, 5, 15, 0, 0, 0, 0, 0), "a", "L2"), part(c(0, 0, 0, 5, 15, 0, 0, 0), "b", "L2"))
    r <- mic_compare(isolates(), group = "year", laboratory = "laboratory", control = moved, n_perm = 999L, seed = 1L)
    expect_true(r$control$differ)
    expect_equal(r$control$direction, "higher")
    one <- moved[moved$laboratory == "L1", ]
    r <- mic_compare(isolates(), group = "year", laboratory = "laboratory", control = one, n_perm = 999L, seed = 1L)
    expect_true(r$control$differ)
})

test_that("the report says for how many other antibiotics a shift is ruled out", {
    d <- isolates(); d$drug <- "x"
    flat <- function(cells, laboratories) {
        o <- do.call(control_of, unlist(lapply(laboratories, function(l) list(part(cells, "a", l), part(cells, "b", l))), FALSE))
        o
    }
    y <- flat(c(10, 30, 40, 15, 5, 0, 0, 0), paste0("L", 1:8)); y$drug <- "y"
    z <- flat(c(0, 1, 1, 0, 0, 0, 0, 0), "L1"); z$drug <- "z"
    r <- mic_compare(rbind(d, y, z), group = "year", antibiotic = "drug", drug = "x", laboratory = "laboratory",
                     n_perm = 999L, seed = 1L)
    expect_equal(r$others$shift_excluded, c(TRUE, FALSE))
    expect_match(said(r), "0 of 2 other antibiotics", fixed = TRUE)
    expect_match(said(r), "For 1 of the 2 a shift of one twofold dilution is ruled out", fixed = TRUE)
})

test_that("plot() draws a fitted model", {
    d <- isolates()
    fit <- fit_micsurv(bounds ~ year, d)
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    expect_equal(plot(fit), plot_micsurv(fit))
})

test_that("the report says when the plate, not the number of readings, hides a shift", {
    # 37 of 40 readings at the lowest concentration: a shift down cannot be seen there
    low <- control_of(part(c(19, 1, 0, 0, 0, 0, 0, 0), "a"), part(c(18, 2, 0, 0, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = low, n_perm = 999L, seed = 1L)
    expect_false(r$control$shift_excluded)
    expect_equal(r$control$n_outside, 37L)
    expect_match(said(r), "37 of the 40 lie at or below the lowest concentration of the plate or above the highest, where a shift does not show", fixed = TRUE)
    # few readings on the plate: more readings help, so nothing is said about the plate
    few <- control_of(part(c(0, 1, 2, 0, 0, 0, 0, 0), "a"), part(c(0, 1, 2, 0, 0, 0, 0, 0), "b"))
    r <- mic_compare(isolates(), group = "year", control = few, n_perm = 999L, seed = 1L)
    expect_equal(r$control$n_outside, 0L)
    expect_no_match(said(r), "lie at or below", fixed = TRUE)
})

test_that("unreadable readings are left out and counted, not a reason to stop", {
    d <- isolates(); d$drug <- "x"; o <- d; o$drug <- "y"
    d <- rbind(d, o)
    clean <- d
    d <- d[c(seq_len(3200), 1, 2, 101, 1601), ]
    d$bounds[3201:3204, c("left", "right")] <- NA_real_
    control <- control_of(part(c(0, 4, 14, 2, 0, 0, 0, 0), "a"), part(c(0, 3, 15, 2, 0, 0, 0, 0), "b"))
    broken <- control[c(1:40, 1), ]; broken$bounds[41, c("left", "right")] <- NA_real_
    run <- function(d, control) mic_compare(d, group = "year", antibiotic = "drug", drug = "x", laboratory = "laboratory",
                                            control = control, n_perm = 999L, seed = 1L)
    r <- run(d, broken); s <- run(clean, control)
    expect_equal(r$scan$p_value, s$scan$p_value)
    expect_equal(r$control[1:4], s$control[1:4])
    expect_equal(r$others, s$others)
    expect_match(said(r), "Left out because missing or unreadable: 4 of 3204 MIC results (3 in a, 1 in b)", fixed = TRUE)
    expect_match(said(r), "Left out because missing or unreadable: 1 of 41 results of the control strain (1 in a, 0 in b)", fixed = TRUE)
    expect_no_match(said(s), "Left out", fixed = TRUE)
})

test_that("results of several antibiotics are never pooled as if they were one", {
    # the second antibiotic does not change, and pooled it hides the change of the first
    one <- isolates(); one$antibiotic <- "erythromycin"
    two <- isolates(); two$antibiotic <- "cefovecin"
    d <- rbind(one, two)
    expect_error(mic_compare(d, group = "year", laboratory = "laboratory", n_perm = 999L, seed = 1L), "antibiotic", fixed = TRUE)
    names(d)[names(d) == "antibiotic"] <- "Antimicrobial"
    expect_error(mic_compare(d, group = "year", n_perm = 999L, seed = 1L), "Antimicrobial", fixed = TRUE)
    # named, it is compared alone; and a file of one antibiotic needs no name
    r <- mic_compare(d, group = "year", drug = "erythromycin", antibiotic = "Antimicrobial", n_perm = 999L, seed = 1L)
    expect_s3_class(r, "mic_compare")
    expect_s3_class(mic_compare(one, group = "year", n_perm = 999L, seed = 1L), "mic_compare")
})
