lab_data <- function(n = 200L, laboratories = 5L, groups = c("2023", "2024"), shift = 1) {
    set.seed(7)
    d <- data.frame(id = sprintf("I%04d", seq_len(n)), lab = rep(LETTERS[seq_len(laboratories)], length.out = n),
                    year = sample(groups, n, TRUE), plate = "0.25 0.5 1 2 4", stringsAsFactors = FALSE)
    m <- round(rnorm(n, -1 + shift * (match(d$year, groups) == 2L), 1.5))
    d$mic <- ifelse(m <= -2, "<=0.25", ifelse(m > 2, ">4", vapply(2^m, function(v) format(v), "")))
    d
}
report_of <- function(d, ...) {
    a <- utils::modifyList(list(x = suppressWarnings(read_mic_table(d, panel = "plate", laboratory = "lab")), group = "year", laboratory = "lab",
                                n_perm = 999L, date = "2027-01-02"), list(...))
    do.call(mic_report, a)
}

test_that("with too few laboratories the isolates are the units, and the report says so", {
    five <- report_of(lab_data())
    expect_identical(five$few$laboratories, 5L)
    expect_identical(five$few$needed, 6L)
    expect_true(five$compare$scan$differ)
    expect_match(five$conclusion, "This holds for these 5 laboratories", fixed = TRUE)
    # the same numbers as the scan of the isolates within laboratories
    d <- read_mic_table(lab_data(), panel = "plate", laboratory = "lab")$data
    direct <- mic_cutoff_scan(d$bounds, d$year, strata = d$lab, margin = 1L, n_perm = 999L, seed = 1L)
    expect_identical(five$compare$scan$table, direct$table)
    # mic_compare() keeps the laboratory as the unit
    expect_false(mic_compare(d, "year", laboratory = "lab", n_perm = 999L, seed = 1L)$scan$differ)
    html <- mic_report_html(five)
    expect_match(html, "5 laboratories with both groups cannot give a p value below 0.062", fixed = TRUE)
    expect_false(grepl("with the laboratory as the unit; one p value", html, fixed = TRUE))
    six <- report_of(lab_data(laboratories = 6L))
    expect_null(six$few)
    expect_identical(six$compare$scan$clusters, 6L)
    strict <- report_of(lab_data(laboratories = 6L), conf.level = .99)
    expect_identical(strict$few$needed, 8L)
})

test_that("groups that are not periods get no sentences on time", {
    r <- report_of(lab_data(600L, 8L, c("cat", "dog", "horse")), reference = "cat", comparison = "dog", breakpoint = 2)
    expect_null(r$series)
    expect_identical(nrow(r$years), 3L)
    expect_match(r$answers[[7L]]$answer, "Does not apply", fixed = TRUE)
    text <- paste(c(r$conclusion, vapply(r$answers, `[[`, "", "answer")), collapse = " ")
    expect_false(grepl("later periods|went back| rose|became", text))
    expect_match(mic_report_html(r), "All groups in the data", fixed = TRUE)
    expect_true(report_in_time(c("a", "b"), c("2021-Q1", "2021-Q2")))
    expect_false(report_in_time(c("a", "b"), c("1", "2")))
})

test_that("missing values, repeated isolates and laboratories with one group are reported", {
    d <- lab_data(600L, 8L)
    lost <- d; lost$mic[which(lost$year == "2024")[1:60]] <- NA
    r <- report_of(lost)
    expect_match(r$checks$notes, "left out is not the same in the two groups", all = FALSE)
    again <- rbind(d, d[1:50, ]); again$mic[601L] <- if (again$mic[601L] == "1") "2" else "1"
    r <- report_of(again)
    expect_match(r$checks$notes, "50 isolates have more than one result in the same group and laboratory, 1 of them with different MICs", all = FALSE, fixed = TRUE)
    expect_identical(sum(r$n), 650L)
    alone <- d; alone$lab[alone$lab == "A" & alone$year == "2023"] <- "B"
    alone$lab[alone$lab == "C"][1:3] <- "c."
    r <- report_of(alone)
    expect_match(r$checks$notes, "Laboratory names that may be one laboratory: C and c.|Laboratory names that may be one laboratory: c. and C", all = FALSE)
    expect_match(r$checks$notes, "have isolates of both groups", all = FALSE)
    expect_length(report_of(d)$checks$notes, 0L)
    expect_match(report_of(d, breakpoint = 3)$checks$notes, "3 mg/L is not among the tested concentrations", fixed = TRUE)
})

test_that("a comparison that cannot be made is explained in the words of the data", {
    d <- lab_data()
    apart <- d; apart$lab <- ifelse(apart$year == "2023", "A", "B")
    expect_error(report_of(apart), "No laboratory has isolates of both 2023 and 2024", fixed = TRUE)
    same <- d; same$mic <- "1"
    expect_error(report_of(same), "All 200 isolates have the same result, 1", fixed = TRUE)
    expect_error(report_of(d, reference = "2023", comparison = "2030"), "There is no group 2030 in the column year. It holds 2023, 2024", fixed = TRUE)
})

test_that("the sign >= is resolved only on request and only at the end of the plate", {
    d <- data.frame(year = rep(c("2023", "2024"), each = 4), mic = c("<=0.5", ">=8", "2", "4", "1", ">=16", ">=2", ">= 8"), plate = "0.5 1 2 4 8")
    expect_warning(x <- read_mic_table(d, panel = "plate"), "4 of 8")
    expect_warning(x <- read_mic_table(d, panel = "plate", ge = "previous"), "1 of 8")
    expect_identical(x$data$bounds$left, c(0, 4, 1, 2, .5, 8, NA, 4))
    expect_identical(x$data$mic_as_recorded, d$mic)
    d$sign <- sub("[0-9. ]+$", "", d$mic); d$mic <- gsub("[<>= ]", "", d$mic)
    expect_warning(y <- read_mic_table(d, panel = "plate", operator = "sign", ge = "previous"), "1 of 8")
    expect_identical(y$data$bounds$left, x$data$bounds$left)
})

test_that("the sign < is read at the lowest concentration only, and the report counts it", {
    d <- data.frame(mic = c("<0.25", "< 0,25", "<1", "0.5"), plate = "0.25 0.5 1")
    expect_warning(x <- read_mic_table(d, panel = "plate"), "1 of 4")
    expect_identical(x$data$bounds$right, c(.25, .25, NA, .5))
    expect_identical(x$data$bounds$left, c(0, 0, NA, .25))
    a <- lab_data(600L, 8L); b <- a; b$mic <- sub("<=", "<", b$mic, fixed = TRUE)
    r <- report_of(b)
    expect_identical(r$compare$scan$table, report_of(a)$compare$scan$table)
    expect_match(r$checks$notes, sprintf("read as \u2264 (%d).", sum(a$mic == "<=0.25")), fixed = TRUE)
    expect_identical(r$left_out$n, 0L)
})

test_that("with a few laboratories the report says for whom the interval of the ratio is", {
    answer <- function(k) report_of(lab_data(300L, k))$answers[[3L]]
    for (k in 2:3) expect_match(unlist(answer(k)), sprintf("for laboratories in general and rests on %d laboratories", k), all = FALSE)
    expect_match(unlist(answer(3L)), "(95% CI 1.03 to 4.4)", fixed = TRUE, all = FALSE)
    expect_false(any(grepl("laboratories in general", unlist(answer(8L)))))
})

test_that("a change that held is described as lasting so far", {
    d <- lab_data(1600L, 4L, c("2020", "2021", "2022", "2023"), shift = 0)
    later <- d$year != "2020"
    set.seed(8)
    m <- round(rnorm(sum(later), 1, 1.5))
    d$mic[later] <- ifelse(m <= -2, "<=0.25", ifelse(m > 2, ">4", vapply(2^m, function(v) format(v), "")))
    r <- report_of(d, reference = "2020", comparison = "2021")
    expect_identical(r$series_row$status, "kept")
    expect_match(r$answers[[7L]]$answer, "^Yes, so far: .* The less the other years go up and down")
})
