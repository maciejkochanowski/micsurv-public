# The micsurv app. It reads the MICs, compares two groups and writes the report with the functions of the package
# (import_mic_table(), mic_report(), mic_report_html()), so the report is the same as the one written in R.
library(shiny)
library(micsurv)

examples <- list(
    dogs = list(label = "S. pseudintermedius from dogs, erythromycin, 2019 and 2020 (38 laboratories)",
                file = "fda_dogs_spseud_erythromycin_2019_2020.csv", group = "year", laboratory = "laboratory", breakpoint = 4,
                reference = "2019", comparison = "2020"),
    cefovecin = list(label = "S. pseudintermedius from dogs, cefovecin, 2023 and 2024",
                     file = "fda_dogs_spseud_cefovecin_2023_2024.csv", group = "year", laboratory = "laboratory", breakpoint = 0.5,
                     reference = "2023", comparison = "2024"),
    pigs = list(label = "E. faecalis from pigs, tetracycline, 2017 to 2019 (no laboratory)",
                file = "narms_efaecalis_pigs_tetracycline_2017_2019.csv", group = "year", laboratory = "", breakpoint = 8,
                reference = "2017", comparison = "2018"))

none <- "(none)"
guess <- function(names, wanted) {
    hit <- names[tolower(names) %in% wanted]
    if (length(hit)) hit[1L] else none
}
read_table <- function(path) {
    first <- readLines(path, n = 1L, warn = FALSE, encoding = "UTF-8")
    sep <- if (grepl("\t", first)) "\t" else if (lengths(regmatches(first, gregexpr(";", first))) > lengths(regmatches(first, gregexpr(",", first)))) ";" else ","
    utils::read.csv(path, sep = sep, colClasses = "character", check.names = FALSE, fileEncoding = "UTF-8", strip.white = TRUE)
}
quote_r <- function(v) paste0("\"", gsub("\"", "\\\\\"", v), "\"")

ui <- fluidPage(
    title = "micsurv",
    tags$head(tags$link(rel = "stylesheet", href = "micsurv-app.css")),
    div(class = "top", div(class = "brand", span(class = "kicker", "micsurv"), h1("Compare the MICs of two groups of isolates")),
        p(class = "intro", "Read the MICs of your plates, choose the two groups and get the report: the seven questions, the figures and the R code that writes the same report.")),
    div(class = "layout",
        div(class = "side",
            div(class = "step", h2(span("1"), "Data"),
                radioButtons("source", NULL, c(setNames(names(examples), vapply(examples, `[[`, "", "label")), "Your own file" = "file"), selected = "dogs"),
                conditionalPanel("input.source == 'file'",
                    fileInput("file", "MICs: CSV with one row per result (or with a count column)", accept = c(".csv", ".txt", ".tsv")),
                    fileInput("plates", "Plates (optional): CSV with the columns plate and mg_L", accept = c(".csv", ".txt", ".tsv")),
                    p(class = "hint", "Without a plate file the plate column must list the tested concentrations, such as 0.25 0.5 1 4."))),
            div(class = "step", h2(span("2"), "Columns"),
                selectInput("value", "MIC as recorded", character()), selectInput("panel", "Plate", character()),
                selectInput("group", "Group (year, host species, region)", character()),
                selectInput("laboratory", "Laboratory (strongly advised)", character()),
                selectInput("antibiotic", "Antibiotic", character()), selectInput("count", "Number of isolates (if one row stands for several)", character())),
            div(class = "step", h2(span("3"), "Comparison"),
                selectInput("drug", "Antibiotic to report", character()),
                fluidRow(column(6, selectInput("reference", "Reference group", character())), column(6, selectInput("comparison", "Compared group", character()))),
                numericInput("breakpoint", "Breakpoint or ECOFF: the highest MIC that is not resistant (mg/L)", NA, min = 0),
                fileInput("control", "Control strain results (optional, same columns)", accept = c(".csv", ".txt", ".tsv")),
                fluidRow(column(6, selectInput("n_perm", "Permutations", c("9,999 (report)" = 9999, "999 (quick look)" = 999))),
                         column(6, numericInput("seed", "Seed", 1, min = 0, step = 1))),
                textInput("organism", "Organism (optional; read from an organism column if there is one)"),
                textInput("title", "Title (optional)"), textInput("author", "Author or laboratory (optional)"),
                textInput("date", "Date of the report (YYYY-MM-DD)", value = format(Sys.Date())),
                actionButton("run", "Make the report", class = "run"))),
        div(class = "main",
            uiOutput("status"),
            tabsetPanel(id = "tabs",
                tabPanel("Report", uiOutput("report_frame")),
                tabPanel("Data", h3("Import"), verbatimTextOutput("import_text"), h3("First rows"), tableOutput("head")),
                tabPanel("R code", p(class = "hint", "The app runs these functions. In R they write the same report."), verbatimTextOutput("code"))),
            div(class = "downloads", downloadButton("download", "Download the report (HTML)"), downloadButton("download_code", "Download the R code")))))

server <- function(input, output, session) {
    state <- reactiveValues(report = NULL, html = NULL, error = NULL)

    raw <- reactive({
        if (input$source == "file") {
            req(input$file)
            d <- read_table(input$file$datapath)
            list(data = d, name = input$file$name, example = NULL)
        } else {
            e <- examples[[input$source]]
            d <- utils::read.csv(system.file("extdata", e$file, package = "micsurv", mustWork = TRUE), colClasses = "character", check.names = FALSE)
            list(data = d, name = e$file, example = e)
        }
    })

    observeEvent(raw(), {
        n <- names(raw()$data); e <- raw()$example
        opt <- c(none, n)
        updateSelectInput(session, "value", choices = n, selected = guess(n, c("reading", "mic", "value", "result")))
        updateSelectInput(session, "panel", choices = n, selected = guess(n, c("plate", "panel", "panel_id")))
        updateSelectInput(session, "group", choices = n, selected = if (!is.null(e)) e$group else guess(n, c("year", "period", "group", "host", "region")))
        updateSelectInput(session, "laboratory", choices = opt, selected = if (!is.null(e)) (if (nzchar(e$laboratory)) e$laboratory else none) else guess(n, c("laboratory", "lab", "centre", "center", "site")))
        updateSelectInput(session, "antibiotic", choices = opt, selected = guess(n, c("antibiotic", "antimicrobial", "drug", "agent")))
        updateSelectInput(session, "count", choices = opt, selected = guess(n, c("n", "count", "isolates", "number")))
        updateNumericInput(session, "breakpoint", value = if (!is.null(e)) e$breakpoint else NA)
    })

    observe({
        d <- raw()$data; req(input$group %in% names(d))
        drugs <- if (input$antibiotic %in% names(d)) sort(unique(d[[input$antibiotic]])) else character()
        updateSelectInput(session, "drug", choices = if (length(drugs)) drugs else "(one antibiotic)")
        k <- if (length(drugs) && input$drug %in% drugs) d[[input$antibiotic]] == input$drug else rep(TRUE, nrow(d))
        g <- unique(d[[input$group]][k]); g <- g[!is.na(g) & nzchar(g)]
        num <- suppressWarnings(as.numeric(g))
        g <- if (!anyNA(num)) g[order(num)] else sort(g)
        e <- raw()$example
        ref <- if (!is.null(e) && e$reference %in% g) e$reference else g[max(1L, length(g) - 1L)]
        cmp <- if (!is.null(e) && e$comparison %in% g) e$comparison else g[length(g)]
        updateSelectInput(session, "reference", choices = g, selected = if (isolate(input$reference) %in% g) isolate(input$reference) else ref)
        updateSelectInput(session, "comparison", choices = g, selected = if (isolate(input$comparison) %in% g) isolate(input$comparison) else cmp)
    })

    plates <- reactive({
        d <- raw()$data; req(input$panel %in% names(d))
        if (input$source == "file" && !is.null(input$plates)) {
            p <- read_table(input$plates$datapath)
            names(p) <- tolower(names(p))
            if (!all(c("plate", "mg_l") %in% names(p))) stop("The plate file needs the columns plate and mg_L.", call. = FALSE)
            return(lapply(split(as.numeric(p$mg_l), p$plate), sort))
        }
        ids <- unique(d[[input$panel]])
        out <- lapply(setNames(nm = ids), function(s) suppressWarnings(as.numeric(strsplit(trimws(s), "[[:space:];,]+")[[1L]])))
        bad <- names(out)[vapply(out, function(v) anyNA(v) || !length(v), TRUE)]
        if (length(bad)) stop(sprintf("The plate %s does not list concentrations. Upload a plate file with the columns plate and mg_L.", bad[1L]), call. = FALSE)
        lapply(out, sort)
    })

    expand <- function(d) {
        if (input$count == none || !input$count %in% names(d)) return(d)
        n <- suppressWarnings(as.integer(d[[input$count]]))
        if (anyNA(n) || any(n < 0L)) stop("The count column must hold whole numbers of isolates.", call. = FALSE)
        d <- d[rep(seq_len(nrow(d)), n), names(d) != input$count, drop = FALSE]
        rownames(d) <- NULL
        d
    }
    lab <- reactive(if (input$laboratory == none) NULL else input$laboratory)

    imported <- reactive({
        d <- expand(raw()$data)
        import_mic_table(d, plates(), value = input$value, panel = input$panel, default_unit = "mg/L", laboratory = lab())
    })

    code_lines <- reactive({
        d <- raw(); e <- d$example
        read <- if (!is.null(e)) sprintf("readings <- read.csv(system.file(\"extdata\", %s, package = \"micsurv\"), colClasses = \"character\", check.names = FALSE)", quote_r(e$file))
                else sprintf("readings <- read.csv(%s, colClasses = \"character\", check.names = FALSE)", quote_r(d$name))
        plate <- if (input$source == "file" && !is.null(input$plates))
            c(sprintf("plate_table <- read.csv(%s)", quote_r(input$plates$name)), "plates <- lapply(split(plate_table$mg_L, plate_table$plate), sort)")
            else sprintf("plates <- lapply(split(readings[[%s]], readings[[%s]]), function(s) sort(as.numeric(strsplit(trimws(s[1]), \"[[:space:];,]+\")[[1]])))",
                         quote_r(input$panel), quote_r(input$panel))
        count <- if (input$count != none) sprintf("readings <- readings[rep(seq_len(nrow(readings)), as.integer(readings[[%s]])), names(readings) != %s]",
                                                  quote_r(input$count), quote_r(input$count))
        imp <- sprintf("mics <- import_mic_table(readings, plates, value = %s, panel = %s, default_unit = \"mg/L\"%s)", quote_r(input$value), quote_r(input$panel),
                       if (!is.null(lab())) sprintf(", laboratory = %s", quote_r(lab())) else "")
        ctl <- if (!is.null(input$control)) c(sprintf("control_readings <- read.csv(%s, colClasses = \"character\", check.names = FALSE)", quote_r(input$control$name)),
            if (input$count != none) sprintf("control_readings <- control_readings[rep(seq_len(nrow(control_readings)), as.integer(control_readings[[%s]])), names(control_readings) != %s]",
                                             quote_r(input$count), quote_r(input$count)),
            sprintf("controls <- import_mic_table(control_readings, plates, value = %s, panel = %s, default_unit = \"mg/L\"%s)$data", quote_r(input$value), quote_r(input$panel),
                    if (!is.null(lab())) sprintf(", laboratory = %s", quote_r(lab())) else ""))
        rep <- if (!is.null(state$report)) micsurv:::report_code(state$report) else "# Make the report to see the call of mic_report()."
        c("library(micsurv)", read, count, plate, imp, ctl, rep)
    })

    observeEvent(input$run, {
        state$error <- NULL
        withProgress(message = "Comparing the MICs", value = .2, {
            res <- tryCatch({
                mics <- imported()
                d <- raw()$data
                one_drug <- !(input$antibiotic %in% names(d)) || length(unique(d[[input$antibiotic]])) <= 1L
                control <- NULL
                if (!is.null(input$control)) {
                    cd <- expand(read_table(input$control$datapath))
                    control <- import_mic_table(cd, plates(), value = input$value, panel = input$panel, default_unit = "mg/L", laboratory = lab())$data
                }
                incProgress(.3, detail = "permutations and model")
                bp <- if (is.na(input$breakpoint)) NULL else input$breakpoint
                args <- list(mics, group = input$group, reference = input$reference, comparison = input$comparison,
                             laboratory = lab(), control = control, breakpoint = bp, n_perm = as.integer(input$n_perm),
                             seed = as.integer(input$seed), date = input$date)
                if (!one_drug) { args$antibiotic <- input$antibiotic; args$drug <- input$drug }
                if (nzchar(input$organism)) args$organism <- input$organism
                if (nzchar(input$title)) args$title <- input$title
                if (nzchar(input$author)) args$author <- input$author
                do.call(mic_report, args)
            }, error = function(e) e)
            if (inherits(res, "error")) { state$error <- conditionMessage(res); state$report <- NULL; return() }
            incProgress(.4, detail = "writing the report")
            state$report <- res
            state$html <- mic_report_html(res)
        })
        updateTabsetPanel(session, "tabs", "Report")
    })

    output$status <- renderUI({
        if (!is.null(state$error)) return(div(class = "alert", strong("The report could not be made. "), state$error))
        x <- tryCatch(imported(), error = function(e) e)
        if (inherits(x, "error")) return(div(class = "alert", strong("The MICs could not be read. "), conditionMessage(x)))
        s <- x$data$bounds; inside <- mean(s$left > 0 & is.finite(s$right), na.rm = TRUE)
        div(class = "ok", sprintf("%s MIC results read; %.1f%% inside the tested range of their plates, the others as limits.",
                                  format(nrow(x$data), big.mark = ","), 100 * inside),
            if (nrow(x$problems)) span(class = "warn", sprintf(" %d results need attention: see Data.", nrow(x$problems))))
    })
    output$report_frame <- renderUI({
        if (is.null(state$html)) return(div(class = "empty", p("Choose the data and the two groups, then press", strong("Make the report.")),
                                            p(class = "hint", "With 9,999 permutations a report takes from a few seconds to about a minute.")))
        # the page shown is the file that the download writes
        tags$iframe(srcdoc = state$html, class = "report")
    })
    output$import_text <- renderPrint({
        x <- tryCatch(imported(), error = function(e) e)
        if (inherits(x, "error")) cat(conditionMessage(x)) else { print(x); if (nrow(x$problems)) print(x$problems) }
    })
    output$head <- renderTable(utils::head(raw()$data, 12L))
    output$code <- renderText(paste(code_lines(), collapse = "\n"))
    output$download <- downloadHandler(
        filename = function() "micsurv-report.html",
        content = function(file) { req(state$report); write_mic_report(state$report, file) })
    output$download_code <- downloadHandler(
        filename = function() "micsurv-report.R",
        content = function(file) writeLines(code_lines(), file, useBytes = TRUE))
}

shinyApp(ui, server)
