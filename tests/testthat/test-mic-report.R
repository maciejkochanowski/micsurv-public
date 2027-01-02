dogs_readings <- function() {
    d <- read.csv(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv", package = "micsurv"),
                  colClasses = "character", check.names = FALSE)
    d <- d[rep(seq_len(nrow(d)), as.integer(d$n)), names(d) != "n"]
    rownames(d) <- NULL
    d
}
dogs_plates <- function(d) lapply(split(d$plate, d$plate), function(s) sort(as.numeric(strsplit(trimws(s[1]), "[[:space:];,]+")[[1]])))

test_that("the report answers the seven questions for the dogs", {
    d <- dogs_readings()
    mics <- import_mic_table(d, dogs_plates(d), value = "reading", panel = "plate", default_unit = "mg/L", laboratory = "laboratory")
    r <- mic_report(mics, group = "year", laboratory = "laboratory", breakpoint = 4, n_perm = 999L, seed = 1L, date = "2026-12-31")
    expect_s3_class(r, "mic_report")
    expect_length(r$answers, 7L)
    expect_identical(r$groups, c("2019", "2020"))
    expect_identical(r$n, c(1462L, 1479L))
    expect_equal(r$cutoff, .25)
    expect_match(r$answers[[1L]]$answer, "12.0% and 19.1%", fixed = TRUE)
    expect_match(r$answers[[2L]]$answer, "34 of 38 laboratories", fixed = TRUE)
    expect_match(r$answers[[3L]]$answer, "^Not reported: both MIC50 were measured in only 8 of 38")
    expect_match(r$answers[[4L]]$answer, "MIC >0.25 mg/L in 52.9% of 2019 and 60.1% of 2020", fixed = TRUE)
    expect_match(r$answers[[5L]]$answer, "Among isolates that are not resistant the MICs rose", fixed = TRUE)
    expect_match(r$answers[[6L]]$answer, "Rose in 23 of 34 laboratories", fixed = TRUE)
    expect_true(r$answers[[4L]]$flag)
    expect_match(r$conclusion, "More isolates had an MIC above 0.25 mg/L in 2020 than in 2019: 60.1% against 52.9%.", fixed = TRUE)
    expect_match(r$conclusion, "The percentage resistant was 39.0% against 40.6%, and no difference was shown.", fixed = TRUE)
    expect_identical(r$summary$reference, c("1,462", "0.5", ">4", "12.0%", "40.6%", "52.9%"))
    expect_identical(r$left_out$n, 0L)
    # the report repeats the results of the functions it calls
    direct <- mic_compare(mics$data, "year", laboratory = "laboratory", breakpoint = 4, n_perm = 999L, seed = 1L)
    expect_identical(r$compare$scan$table, direct$scan$table)
    expect_identical(r$compare$sentence, direct$sentence)
})

test_that("the HTML report is self-contained and the same on every run", {
    d <- dogs_readings()
    mics <- import_mic_table(d, dogs_plates(d), value = "reading", panel = "plate", default_unit = "mg/L", laboratory = "laboratory")
    make <- function() mic_report(mics, group = "year", reference = "2019", comparison = "2020", laboratory = "laboratory",
                                  breakpoint = 4, n_perm = 999L, seed = 1L, date = "2026-12-31")
    f1 <- tempfile(fileext = ".html"); f2 <- tempfile(fileext = ".html")
    write_mic_report(make(), f1); write_mic_report(make(), f2)
    expect_identical(unname(tools::md5sum(f1)), unname(tools::md5sum(f2)))
    html <- paste(readLines(f1, encoding = "UTF-8"), collapse = "\n")
    expect_match(html, "^<!DOCTYPE html>")
    expect_identical(lengths(regmatches(html, gregexpr("<svg ", html))), 4L)
    expect_false(grepl("<script|<link|<img", html))
    expect_match(html, "report &lt;- mic_report(mics, group = &quot;year&quot;", fixed = TRUE)
})

test_that("periods after the comparison answer whether the change lasted", {
    p <- read.csv(system.file("extdata", "narms_efaecalis_pigs_tetracycline_2017_2019.csv", package = "micsurv"),
                  colClasses = "character", check.names = FALSE)
    p <- p[rep(seq_len(nrow(p)), as.integer(p$n)), names(p) != "n"]
    mics <- import_mic_table(p, dogs_plates(p), value = "reading", panel = "plate", default_unit = "mg/L")
    r <- mic_report(mics, group = "year", reference = "2017", comparison = "2018", breakpoint = 8, n_perm = 999L, seed = 1L, date = "2026-12-31")
    expect_identical(r$levels, c("2017", "2018", "2019"))
    expect_identical(r$series_row$status, "returned")
    expect_match(r$answers[[7L]]$answer, "^No, it went back")
    expect_match(r$answers[[6L]]$answer, "No laboratory given", fixed = TRUE)
    expect_identical(nrow(r$years), 3L)
    html <- mic_report_html(r)
    expect_identical(lengths(regmatches(html, gregexpr("<svg ", html))), 4L)
})

test_that("a count column gives the same report as one row per isolate", {
    d <- read.csv(system.file("extdata", "fda_dogs_spseud_erythromycin_2019_2020.csv", package = "micsurv"),
                  colClasses = "character", check.names = FALSE)
    d$n <- as.integer(d$n)
    counted <- import_mic_table(d, dogs_plates(d), value = "reading", panel = "plate", default_unit = "mg/L",
                                laboratory = "laboratory", count = "n")
    long <- dogs_readings()
    rows <- import_mic_table(long, dogs_plates(long), value = "reading", panel = "plate", default_unit = "mg/L", laboratory = "laboratory")
    a <- mic_report(counted, group = "year", laboratory = "laboratory", breakpoint = 4, n_perm = 999L, seed = 1L, date = "2026-12-31")
    b <- mic_report(rows, group = "year", laboratory = "laboratory", breakpoint = 4, n_perm = 999L, seed = 1L, date = "2026-12-31")
    expect_identical(a$n, b$n)
    expect_identical(lapply(a$answers, `[[`, "answer"), lapply(b$answers, `[[`, "answer"))
})

test_that("the app writes the same report as mic_report() in R", {
    skip_if_not_installed("shiny")
    app <- system.file("app", package = "micsurv")
    expect_true(nzchar(app))
    d <- dogs_readings()
    mics <- import_mic_table(d, dogs_plates(d), value = "reading", panel = "plate", default_unit = "mg/L", laboratory = "laboratory")
    in_r <- mic_report_html(mic_report(mics, group = "year", reference = "2019", comparison = "2020", laboratory = "laboratory",
                                       breakpoint = 4, n_perm = 999L, seed = 1L, date = "2026-12-31"))
    shiny::testServer(shiny::shinyAppDir(app), {
        session$setInputs(source = "dogs", value = "reading", panel = "plate", group = "year", laboratory = "laboratory",
                          antibiotic = "antibiotic", count = "n", drug = "erythromycin", reference = "2019", comparison = "2020",
                          breakpoint = 4, n_perm = "999", seed = 1, isolate = "(none)", convention = "above", organism = "", title = "", author = "", date = "2026-12-31")
        session$setInputs(run = 1)
        expect_null(state$error)
        expect_identical(mic_report_html(state$report), in_r)
        code <- code_lines()
        expect_true(any(grepl("mic_report(mics, group = \"year\"", code, fixed = TRUE)))
    })
})
