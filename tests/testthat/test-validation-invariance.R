# Changes of the data that must not change the answer, or must change it in a known way.

inv_data <- function(seed = 1, n = 240, labs = 8, shift = .6) {
    set.seed(seed)
    lab <- sample(paste0("L", seq_len(labs)), n, TRUE)
    year <- sample(c("2019", "2020"), n, TRUE)
    x <- rnorm(n, c(0, shift)[match(year, c("2019", "2020"))] + rnorm(labs, 0, .3)[match(lab, paste0("L", seq_len(labs)))], 1.2)
    v <- 2^ceiling(x)
    mic <- ifelse(v <= .25, "<=0.25", ifelse(v > 16, ">16", format(v, trim = TRUE)))
    data.frame(mic = mic, year = year, lab = lab, plate = "P", stringsAsFactors = FALSE)
}
inv_plate <- list(P = 2^(-2:4))
inv_read <- function(d, plates = inv_plate) suppressWarnings(read_mic_table(d, plates, panel = "plate", laboratory = "lab"))
inv_compare <- function(d, plates = inv_plate, ...) {
    x <- inv_read(d, plates)
    mic_compare(x$data, "year", laboratory = "lab", breakpoint = 2 * plates$P[5] / 4, n_perm = 1999, seed = 7, ...)
}
inv_scan <- function(x) x$scan$table[c("cutoff", "statistic", "p_single", "p_adjusted", "above_reference", "above_comparison")]

test_that("the order of the rows does not change the result", {
    d <- inv_data()
    a <- inv_compare(d)
    b <- inv_compare(d[sample(nrow(d)), ])
    expect_equal(inv_scan(a), inv_scan(b))
    expect_equal(a$scan$p_value, b$scan$p_value)
})

test_that("the names of the laboratories change the p-values only within their Monte Carlo error", {
    d <- inv_data(2)
    e <- d; e$lab <- c(L1 = "Pulawy", L2 = "Krakow", L3 = "Lodz", L4 = "Gdansk", L5 = "Opole", L6 = "Lublin", L7 = "Torun", L8 = "Kielce")[d$lab]
    a <- inv_scan(inv_compare(d)); b <- inv_scan(inv_compare(e))
    expect_equal(a[c("cutoff", "statistic", "above_reference", "above_comparison")], b[c("cutoff", "statistic", "above_reference", "above_comparison")])
    expect_lt(max(abs(a$p_adjusted - b$p_adjusted), na.rm = TRUE), .04)
})

test_that("exchanging the two groups turns the sign and keeps the p-values", {
    d <- inv_data(3, shift = .8)
    a <- inv_compare(d)
    e <- d; e$year <- c("2019" = "2020", "2020" = "2019")[d$year]
    b <- inv_compare(e)
    expect_equal(b$scan$table$statistic, -a$scan$table$statistic)
    expect_equal(b$scan$table$above_reference, a$scan$table$above_comparison)
    # the permutations draw the other group, so the p-values agree within their Monte Carlo error
    expect_lt(max(abs(b$scan$table$p_adjusted - a$scan$table$p_adjusted), na.rm = TRUE), .03)
    expect_identical(a$scan$cutoff, b$scan$cutoff)
})

test_that("a plate twice or four times as concentrated moves the concentrations and nothing else", {
    d <- inv_data(4)
    a <- inv_compare(d)
    for (k in c(2, 4)) {
        e <- d
        num <- as.numeric(sub("^(<=|>)", "", d$mic)) * k
        e$mic <- paste0(sub("[0-9.]+$", "", d$mic), format(num, trim = TRUE))
        b <- inv_compare(e, list(P = inv_plate$P * k))
        expect_equal(b$scan$table$cutoff, a$scan$table$cutoff * k)
        expect_equal(b$scan$table$statistic, a$scan$table$statistic)
        expect_equal(b$scan$p_value, a$scan$p_value)
    }
})

test_that("rows that cannot be read are counted and change nothing else", {
    d <- inv_data(5)
    a <- inv_compare(d)
    bad <- d[1:9, ]
    bad$mic <- c(NA, "", "ND", "3", "R", "-1", "0", "n/a", "<=0.1")
    b <- inv_compare(rbind(d, bad))
    expect_equal(inv_scan(b), inv_scan(a))
    expect_match(paste(b$sentence, collapse = " "), "Left out because missing or unreadable: 9 of 249")
})

test_that("the MICs of another antibiotic do not change the comparison of the first", {
    d <- inv_data(6); d$antibiotic <- "tetracycline"
    o <- inv_data(60, shift = 0); o$antibiotic <- "ampicillin"
    x <- inv_read(d)
    y <- suppressWarnings(read_mic_table(rbind(d, o), inv_plate, panel = "plate", laboratory = "lab", antibiotic = "antibiotic"))
    a <- mic_compare(x$data, "year", laboratory = "lab", n_perm = 1999, seed = 7)
    b <- mic_compare(y$data, "year", drug = "tetracycline", antibiotic = "antibiotic", laboratory = "lab", n_perm = 1999, seed = 7)
    expect_equal(inv_scan(b), inv_scan(a))
    expect_identical(b$others$antibiotic, "ampicillin")
})

test_that("the same seed gives the same report, and the seed moves the p-value only within its Monte Carlo error", {
    d <- inv_data(7)
    x <- inv_read(d)
    r1 <- mic_report(x, "year", laboratory = "lab", n_perm = 1999, seed = 1)
    r2 <- mic_report(x, "year", laboratory = "lab", n_perm = 1999, seed = 1)
    r3 <- mic_report(x, "year", laboratory = "lab", n_perm = 1999, seed = 2)
    strip <- function(r) r[setdiff(names(r), c("date", "fingerprint", "version", "r_version"))]
    expect_identical(strip(r1), strip(r2))
    p1 <- r1$compare$scan$p_value; p3 <- r3$compare$scan$p_value
    expect_lt(abs(p1 - p3), 4 * sqrt(2 * max(p1, 1e-3) * (1 - p1) / 1999) + 1e-3)
})

test_that("every row of the file is either compared or counted with its reason", {
    for (seed in 1:5) {
        d <- inv_data(10 + seed)
        k <- sample(nrow(d), 12)
        d$mic[k[1:4]] <- c(NA, "", "x", "5")
        d$lab[k[5:6]] <- NA
        d$year[k[7:8]] <- c("", NA)
        x <- inv_read(d)
        r <- mic_report(x, "year", laboratory = "lab", n_perm = 999, seed = 1)
        expect_identical(as.integer(sum(r$n) + r$left_out$n), nrow(d))
        expect_identical(as.integer(r$left_out$of), nrow(d))
        expect_identical(as.integer(sum(r$left_out$reasons)), as.integer(r$left_out$n))
    }
})

test_that("the rows are accounted for with few laboratories and with results outside the plate", {
    for (labs in c(1, 3)) {
        d <- inv_data(30 + labs, labs = labs)
        d$mic[1:6] <- c("<0.25", "<0.5", ">=16", "32", "0.3", "1,0")
        r <- mic_report(inv_read(d), "year", laboratory = "lab", n_perm = 999, seed = 1)
        expect_identical(as.integer(sum(r$n) + r$left_out$n), nrow(d))
        expect_identical(as.integer(sum(r$left_out$reasons)), as.integer(r$left_out$n))
    }
})
