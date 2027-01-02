example_file <- function(name) system.file("extdata", "app_example", name, package = "micsurv")
read_example <- function(file, plates = example_file("plates.csv"), ...)
    read_mic_table(file, plates, panel = "plate", laboratory = "laboratory", count = "isolates", antibiotic = "antibiotic", ...)
example_cells <- function(name) read.csv(example_file(name), colClasses = "character", check.names = FALSE)
write_bytes <- function(text, encoding = "UTF-8") {
    f <- tempfile(fileext = ".csv")
    writeBin(iconv(paste0(text, "\n", collapse = ""), "UTF-8", encoding, toRaw = TRUE)[[1L]], f)
    f
}
rows_of <- function(d, sep = ",", dec = ".") {
    num <- vapply(d, function(v) any(grepl("[0-9][.][0-9]", v)), TRUE)
    if (dec == ",") d[num] <- lapply(d[num], function(v) gsub("([0-9])[.]([0-9])", "\\1,\\2", v))
    c(paste(names(d), collapse = sep), do.call(paste, c(unname(as.list(d)), sep = sep)))
}
read_n <- function(x) sum(x$data$isolates[!is.na(x$data$bounds$left)])

test_that("files of every usual form give the same MICs", {
    expected <- read_example(example_file("mics.csv"))
    expect_identical(read_n(expected), 2941L)
    mics <- example_cells("mics.csv"); plates <- example_cells("plates.csv")
    semicolon <- read_example(write_bytes(rows_of(mics, ";", ",")), write_bytes(rows_of(plates, ";", ",")))
    expect_identical(semicolon$data$bounds[c("left", "right")], expected$data$bounds[c("left", "right")])
    tab <- read_example(write_bytes(c(paste0("\ufeff", rows_of(mics, "\t")[1L]), rows_of(mics, "\t")[-1L]), "UTF-16LE"), write_bytes(rows_of(plates, "\t")))
    expect_identical(tab$data$bounds, expected$data$bounds)
    signs <- mics; signs$mic <- sub("<=", "\u2264", signs$mic, fixed = TRUE)
    expect_identical(read_example(write_bytes(rows_of(signs)))$data$bounds, expected$data$bounds)
    split <- mics; split$sign <- sub("[0-9.]+$", "", split$mic); split$mic <- sub("^[<>=]+", "", split$mic)
    expect_identical(read_example(write_bytes(rows_of(split)), operator = "sign")$data$bounds$right, expected$data$bounds$right)
})

test_that("a file in windows-1250 is read to its end", {
    mics <- example_cells("mics.csv")
    mics$laboratory[20L] <- "\u0141\u00f3d\u017a"
    x <- read_example(write_bytes(rows_of(mics), "windows-1250"))
    expect_identical(read_n(x), 2941L)
    expect_identical(x$data$laboratory[20L], "\u0141\u00f3d\u017a")
})

test_that("a file that cannot be read to its end stops with the reason", {
    mics <- rows_of(example_cells("mics.csv"))
    expect_error(read_example(write_bytes(sub("Alabama", "\"Alabama", mics))), "quotation mark is not closed")
    expect_error(read_example(write_bytes(c(mics[1:4], sub("Alabama", "\"Alabama", mics[5L]), mics[-(1:5)]))), "quotation mark is not closed")
    expect_error(read_example(write_bytes(c(mics[1:5], "a,2019,erythromycin,ERY-01,0,5,3"))), "Line 6 of .* has 7 columns")
    plates <- rows_of(example_cells("plates.csv"))
    expect_error(read_example(example_file("mics.csv"), write_bytes(c(plates, "ERY-01,x"))), "does not give a plate and a concentration")
    expect_error(read_example(tempfile()), "was not found")
    expect_error(read_mic_table(data.frame(mic = "1"), data.frame(mg_L = 1), panel = "plate"), "no column plate")
})

test_that("one column per antibiotic and a range per antibiotic are read", {
    d <- data.frame(year = 2024:2026, plate = "P", A = c("<=2", "8", NA), G = c("1", ">2", "0.5"))
    tested <- data.frame(plate = "P", antibiotic = rep(c("a", "G"), c(4, 3)), mg_L = c(2, 4, 8, 16, .5, 1, 2))
    x <- read_mic_table(d, tested, panel = "plate", wide = c("A", "G"))
    expect_identical(x$data$antibiotic, c("A", "A", "G", "G", "G"))
    expect_identical(x$data$bounds$left, c(0, 4, .5, 2, 0))
    expect_identical(nrow(x$problems), 0L)
    one <- read_mic_table(d, tested[tested$antibiotic == "G", "mg_L", drop = FALSE], value = "G")
    expect_identical(one$data$bounds$left, c(.5, 2, 0))
})

test_that("an Excel workbook with two sheets is read", {
    skip_if_not_installed("readxl")
    f <- system.file("extdata", "template", "micsurv-template.xlsx", package = "micsurv")
    x <- read_mic_table(f, f, panel = "plate", antibiotic = "antibiotic", laboratory = "laboratory", sheet = "MICs", plate_sheet = "Plates")
    folder <- dirname(f)
    y <- read_mic_table(file.path(folder, "mics.csv"), file.path(folder, "plates.csv"), panel = "plate", antibiotic = "antibiotic", laboratory = "laboratory")
    expect_identical(x$data$bounds, y$data$bounds)
    expect_identical(x$data$bounds$right, c(2, 1, 8, Inf, Inf, .5))
})

test_that("the report counts every MIC that it leaves out", {
    d <- example_cells("mics.csv")
    d$year[1L] <- NA; d$laboratory[2L] <- NA; d$mic[3L] <- "abc"
    n <- as.integer(d$isolates)
    x <- suppressWarnings(read_example(d))
    r <- mic_report(x, group = "year", laboratory = "laboratory", breakpoint = 4, n_perm = 999L, date = "2026-12-31")
    expect_identical(r$left_out$n, sum(n[1:3]))
    expect_identical(r$left_out$of, 2941L)
    expect_identical(sum(r$n), 2941L - sum(n[1:3]))
    expect_match(mic_report_html(r), "no value in the column year", fixed = TRUE)
})

test_that("a control strain with the same MIC in both groups is counted by its number of results", {
    x <- read_example(example_file("mics.csv"))
    d <- data.frame(year = c("2019", "2020", "2019"), plate = "ERY-02", laboratory = "Alabama / NAHLN", mic = c("0.5", "0.5", NA), isolates = c(20, 25, 2))
    control <- suppressWarnings(read_mic_table(d, example_file("plates.csv"), panel = "plate", laboratory = "laboratory", count = "isolates"))
    r <- mic_report(x, group = "year", laboratory = "laboratory", control = control, breakpoint = 4, n_perm = 999L, date = "2026-12-31")
    expect_identical(c(r$compare$control$n_reference, r$compare$control$n_comparison), c(20L, 25L))
    expect_match(r$answers[[6L]]$answer, "the control strain rules out a shift of the test", fixed = TRUE)
    expect_length(mic_report_html(r), 1L)
})

test_that("the R code of the app repeats its report for an uploaded file", {
    skip_if_not_installed("shiny")
    mics <- example_cells("mics.csv"); mics$laboratory[mics$laboratory == mics$laboratory[1L]] <- "\u0141\u00f3d\u017a"
    folder <- tempfile(); dir.create(folder)
    file.copy(write_bytes(rows_of(mics, ";", ","), "windows-1250"), file.path(folder, "m.csv"))
    file.copy(write_bytes(rows_of(example_cells("plates.csv"), ";", ",")), file.path(folder, "p.csv"))
    shiny::testServer(shiny::shinyAppDir(system.file("app", package = "micsurv")), {
        session$setInputs(source = "file", layout = "long", value = "mic", operator = "(none)", panel = "plate", group = "year", laboratory = "laboratory",
                          antibiotic = "antibiotic", count = "isolates", drug = "erythromycin", reference = "2019", comparison = "2020",
                          file = list(name = "m.csv", datapath = file.path(folder, "m.csv")), plates = list(name = "p.csv", datapath = file.path(folder, "p.csv")),
                          breakpoint = 8, convention = "from", isolate = "(none)", n_perm = "999", seed = 1, organism = "", title = "", author = "", date = "2026-12-31")
        session$setInputs(run = 1)
        expect_null(state$error)
        expect_identical(sum(state$report$n), 2941L)
        old <- setwd(folder); on.exit(setwd(old))
        eval(parse(text = code_lines()), new.env())
        expect_identical(unname(tools::md5sum("micsurv-erythromycin-2020-vs-2019.html")), {
            write_mic_report(state$report, "app.html"); unname(tools::md5sum("app.html")) })
    })
})
