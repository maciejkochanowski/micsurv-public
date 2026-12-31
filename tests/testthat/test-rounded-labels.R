# 0.12 and 0.125 name one twofold dilution; the scans must not depend on which of them a laboratory writes
full <- c(.0625, .125, .25, .5, 1, 2)
short <- c(.06, .12, .25, .5, 1, 2)
cells <- function(plate, n) mic_to_interval(rep(format(plate, trim = TRUE, drop0trailing = TRUE), n), panel = plate)
two <- function(plate, a, b) list(bounds = rbind(cells(plate, a), cells(plate, b)), group = rep(c("a", "b"), c(sum(a), sum(b))))

test_that("the margin does not depend on rounded labels of the plate", {
    a <- c(5, 25, 5, 0, 0, 0); b <- c(0, 0, 5, 25, 5, 0)          # two dilutions apart
    x <- two(full, a, b); y <- two(short, a, b)
    f <- mic_cutoff_scan(x$bounds, x$group, margin = 1L, n_perm = 999L, seed = 1L)
    s <- mic_cutoff_scan(y$bounds, y$group, margin = 1L, n_perm = 999L, seed = 1L)
    expect_true(f$beyond$differ)
    expect_equal(s$beyond[c("p_value", "differ", "direction", "above_higher", "above_lower")],
                 f$beyond[c("p_value", "differ", "direction", "above_higher", "above_lower")])
    # the concentrations reported are concentrations of the plate
    expect_true(s$beyond$cutoff %in% short)
    expect_true(s$beyond$cutoff_lower %in% short)
    # and a whole shift is ruled out by unmoved readings on both
    k <- c(0, 2, 15, 3, 0, 0)
    for (p in list(full, short)) {
        d <- data.frame(year = rep(c("a", "b"), each = 20)); d$bounds <- rbind(cells(p, k), cells(p, k))
        expect_true(mic_compare(d, group = "year", control = d, n_perm = 999L, seed = 1L)$control$shift_excluded)
    }
})

test_that("laboratories that write 0.12 and 0.125 are compared at one concentration", {
    a <- c(5, 25, 5, 0, 0, 0); b <- c(0, 5, 25, 5, 0, 0)
    one <- two(full, a, b); other <- two(short, a, b)
    same <- mic_cutoff_scan(rbind(one$bounds, one$bounds), c(one$group, one$group), strata = rep(c("L1", "L2"), each = 70),
                            n_perm = 999L, seed = 1L)
    mixed <- mic_cutoff_scan(rbind(one$bounds, other$bounds), c(one$group, other$group), strata = rep(c("L1", "L2"), each = 70),
                             n_perm = 999L, seed = 1L)
    expect_equal(nrow(mixed$table), nrow(same$table))
    expect_equal(mixed$p_value, same$p_value)
    expect_equal(mixed$table$isolates, same$table$isolates)
    expect_equal(mixed$table$above_comparison, same$table$above_comparison)
})

test_that("a breakpoint of 0.125 mg/L is found on a plate written 0.12", {
    y <- two(short, c(5, 25, 5, 0, 0, 0), c(0, 5, 25, 5, 0, 0))
    r <- mic_cutoff_scan(y$bounds, y$group, breakpoint = 0.125, n_perm = 999L, seed = 1L)$breakpoints
    s <- mic_cutoff_scan(y$bounds, y$group, breakpoint = 0.12, n_perm = 999L, seed = 1L)$breakpoints
    expect_true(r$in_scan)
    expect_equal(r[-1], s[-1])
})

test_that("plates that write one dilution differently are read as one scale", {
    mk <- function(p, lab, n, y) data.frame(reading = rep(format(p, trim = TRUE, drop0trailing = TRUE), n), plate = lab,
        laboratory = lab, year = y, organism = "o", antibiotic = "x")
    go <- function(p2) {
        d <- rbind(mk(full, "A", c(5, 25, 5, 3, 2, 1), "a"), mk(full, "A", c(2, 10, 15, 8, 3, 3), "b"),
                   mk(p2, "B", c(5, 25, 5, 3, 2, 1), "a"), mk(p2, "B", c(2, 10, 15, 8, 3, 3), "b"))
        d$year <- factor(d$year)
        t <- import_mic_table(d, list(A = full, B = p2), value = "reading", panel = "plate", default_unit = "mg/L")
        r <- suppressWarnings(mic_distribution_report(t, bounds ~ year + laboratory, data.frame(year = factor(c("a", "b")), laboratory = "A"),
            "o", "x", strata = "laboratory", aft = FALSE, organism_col = "organism", antibiotic_col = "antibiotic"))
        list(table = t, check = mic_category_check(r, list(low = 0.125), n_boot = 0L, seed = 1, n_perm = 999L))
    }
    same <- go(full); mixed <- go(short)
    expect_equal(mixed$check$table$strata_dropped, 0L)
    expect_equal(mixed$check$table, same$check$table)
    expect_equal(mixed$table$data$bounds[c("left", "right")], same$table$data$bounds[c("left", "right")])
    # a table with one way of writing keeps it
    d <- mk(short, "B", rep(1, 6), "a")
    t <- import_mic_table(d, list(B = short), value = "reading", panel = "plate", default_unit = "mg/L")
    expect_equal(t$panels, list(B = short))
    expect_equal(t$data$bounds$right, short)
})
