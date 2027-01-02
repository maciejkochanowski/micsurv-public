# The micsurv app. It reads the MICs, compares two groups and writes the report with the functions of the package
# (read_mic_table(), mic_report(), mic_report_html()), so the report is the same as the one written in R.
library(shiny)
library(micsurv)
options(shiny.maxRequestSize = 100 * 1024^2)  # a workbook of a large laboratory exceeds the 5 MB that shiny allows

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
read_file <- micsurv:::mic_read_file
workbook <- function(name) grepl("[.]xls[xm]?$", name, ignore.case = TRUE)
sheets_of <- function(path) if (workbook(path) && requireNamespace("readxl", quietly = TRUE)) readxl::excel_sheets(path) else character()
template <- function(name) system.file("extdata", "template", name, package = "micsurv", mustWork = TRUE)
# without the attribute download: Chrome cancels such downloads when the app runs in the browser without a server
plain_link <- function(tag) { tag$attribs$download <- NULL; tag }
file_link <- function(...) plain_link(downloadLink(...))
file_button <- function(...) plain_link(downloadButton(...))
looks_like_dates <- function(v) {
    v <- v[!is.na(v)]
    length(v) > 0L && mean(grepl("^[0-9]{4}[-./][0-9]{1,2}[-./][0-9]{1,2}|^[0-9]{1,2}[-./][0-9]{1,2}[-./][0-9]{4}|^[34][0-9]{4}$", v)) > .5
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
                    fileInput("file", "MICs: Excel, CSV or text file", accept = c(".xlsx", ".xls", ".csv", ".txt", ".tsv")),
                    uiOutput("sheet_choice"),
                    fileInput("plates", "Tested concentrations: columns plate and mg_L", accept = c(".xlsx", ".xls", ".csv", ".txt", ".tsv")),
                    p(class = "hint", "Add the column antibiotic when the range depends on the antibiotic. The second file is not needed when the workbook has a sheet named Plates, or when the plate column lists the concentrations, such as 0.25 0.5 1 4."),
                    p(class = "hint", "Start from a template: ", file_link("template_xlsx", "Excel", .noWS = "after"), ", or CSV for the ",
                      file_link("template_mics", "MICs"), " and the ", file_link("template_plates", "plates", .noWS = "after"), "."))),
            div(class = "step", h2(span("2"), "Columns"),
                radioButtons("layout", "The file has", c("one row per MIC" = "long", "one column per antibiotic" = "wide"), selected = "long"),
                conditionalPanel("input.layout == 'long'", selectInput("value", "MIC as recorded", character()),
                    selectInput("operator", "Sign (<=, >), if in its own column", character())),
                uiOutput("ge_choice"),
                conditionalPanel("input.layout == 'wide'", selectizeInput("wide", "Columns with the MICs, one antibiotic each", character(), multiple = TRUE)),
                selectInput("panel", "Plate", character()),
                selectInput("group", "Group (year, host species, region)", character()),
                selectInput("laboratory", "Laboratory (strongly advised)", character()),
                conditionalPanel("input.layout == 'long'", selectInput("antibiotic", "Antibiotic", character())), selectInput("count", "Number of isolates (if one row stands for several)", character()),
                selectInput("isolate", "Isolate number (finds repeated results)", character())),
            div(class = "step", h2(span("3"), "Comparison"),
                selectInput("drug", "Antibiotic to report", character()),
                fluidRow(column(6, selectInput("reference", "Reference group", character())), column(6, selectInput("comparison", "Compared group", character()))),
                numericInput("breakpoint", "Breakpoint or ECOFF (mg/L)", NA, min = 0),
                radioButtons("convention", "An isolate is resistant when its MIC is", c("above this value (EUCAST, ECOFF)" = "above", "this value or more (CLSI)" = "from")),
                uiOutput("breakpoint_note"),
                uiOutput("control_choice"),
                fluidRow(column(6, selectInput("n_perm", "Permutations", c("9,999 (report)" = 9999, "999 (quick look)" = 999))),
                         column(6, numericInput("seed", "Seed", 1, min = 0, step = 1))),
                textInput("organism", "Organism (optional; read from an organism column if there is one)"),
                textInput("title", "Title (optional)"), textInput("author", "Author or laboratory (optional)"),
                textInput("date", "Date of the report (YYYY-MM-DD)", value = format(Sys.Date())),
                actionButton("run", "Make the report", class = "run"))),
        div(class = "main",
            uiOutput("status"),
            conditionalPanel("output.has_report", div(class = "downloads", file_button("download", "Download the report (HTML)"),
                file_button("download_table", "Download the table (CSV)"), file_button("download_code", "Download the R code"))),
            tabsetPanel(id = "tabs",
                tabPanel("Report", uiOutput("report_frame")),
                tabPanel("Data", h3("Import"), verbatimTextOutput("import_text"), h3("First rows"), tableOutput("head")),
                tabPanel("R code", p(class = "hint", "The app runs these functions. In R they write the same report."), verbatimTextOutput("code"))))))

server <- function(input, output, session) {
    state <- reactiveValues(report = NULL, html = NULL, error = NULL, code = NULL, made_with = NULL, control = NULL)

    output$sheet_choice <- renderUI({
        req(input$file)
        s <- sheets_of(input$file$datapath)
        if (length(s) > 1L) selectInput("sheet", "Sheet with the MICs", s, selected = setdiff(s, s[tolower(s) == "plates"])[1L])
    })
    # the file, its sheet and its table as text; an unreadable file is reported in the status line
    source_file <- reactive({
        if (input$source != "file") {
            e <- examples[[input$source]]
            return(list(path = system.file("extdata", e$file, package = "micsurv", mustWork = TRUE), name = e$file, example = e, sheet = 1))
        }
        req(input$file)
        s <- sheets_of(input$file$datapath)
        sheet <- if (length(s) > 1L) { if (isTRUE(input$sheet %in% s)) input$sheet else setdiff(s, s[tolower(s) == "plates"])[1L] } else 1
        list(path = input$file$datapath, name = input$file$name, example = NULL, sheet = sheet, plate_sheet = s[tolower(s) == "plates"])
    })
    table_read <- reactive({
        f <- source_file()
        tryCatch(read_file(f$path, f$sheet), error = function(e) stop(gsub(basename(f$path), f$name, conditionMessage(e), fixed = TRUE), call. = FALSE))
    })
    raw <- reactive({
        d <- tryCatch(table_read(), error = function(e) NULL)
        req(d)
        c(list(data = d), source_file())
    })

    observeEvent(raw(), {
        n <- names(raw()$data); e <- raw()$example
        opt <- c(none, n)
        value <- guess(n, c("reading", "mic", "mic_mg_l", "mic (mg/l)", "value", "result"))
        # columns in which most cells are MICs, when no column is named MIC
        like_mic <- n[vapply(raw()$data, function(v) mean(grepl("^(<=|>=|[<>=\u2264\u2265])? ?[0-9]+([.,][0-9]+)?$", v[!is.na(v)])) > .8 && !all(grepl("^(19|20)[0-9]{2}$", v[!is.na(v)])), TRUE) &
                      !tolower(n) %in% c("year", "n", "count", "isolates", "number", "id", "isolate", "isolate_id")]
        updateRadioButtons(session, "layout", selected = if (value == none && length(like_mic)) "wide" else "long")
        updateSelectizeInput(session, "wide", choices = n, selected = if (value == none) like_mic else character())
        updateSelectInput(session, "value", choices = n, selected = value)
        updateSelectInput(session, "operator", choices = opt, selected = guess(n, c("operator", "sign", "mic_sign")))
        updateSelectInput(session, "panel", choices = opt, selected = guess(n, c("plate", "panel", "panel_id")))
        updateSelectInput(session, "group", choices = n, selected = if (!is.null(e)) e$group else guess(n, c("year", "period", "group", "host", "region")))
        updateSelectInput(session, "laboratory", choices = opt, selected = if (!is.null(e)) (if (nzchar(e$laboratory)) e$laboratory else none) else guess(n, c("laboratory", "lab", "centre", "center", "site")))
        updateSelectInput(session, "antibiotic", choices = opt, selected = guess(n, c("antibiotic", "antimicrobial", "drug", "agent")))
        updateSelectInput(session, "count", choices = opt, selected = guess(n, c("n", "count", "isolates", "number")))
        updateSelectInput(session, "isolate", choices = opt, selected = { k <- micsurv:::report_isolate_column(raw()$data, NULL); if (is.null(k)) none else k })
        updateRadioButtons(session, "convention", selected = "above")
        updateNumericInput(session, "breakpoint", value = if (!is.null(e)) e$breakpoint else NA)
    })

    observe({
        d <- raw()$data; req(input$group %in% names(d))
        wide <- isTRUE(input$layout == "wide")
        drugs <- if (wide) input$wide else if (isTRUE(input$antibiotic %in% names(d))) sort(unique(stats::na.omit(d[[input$antibiotic]]))) else character()
        updateSelectInput(session, "drug", choices = if (length(drugs)) drugs else "(one antibiotic)", selected = if (isTRUE(input$drug %in% drugs)) input$drug)
        k <- if (!length(drugs) || !isTRUE(input$drug %in% drugs)) rep(TRUE, nrow(d)) else if (wide) !is.na(d[[input$drug]]) else d[[input$antibiotic]] %in% input$drug
        g <- unique(d[[input$group]][k]); g <- g[!is.na(g) & nzchar(g)]
        num <- suppressWarnings(as.numeric(g))
        g <- if (!anyNA(num)) g[order(num)] else sort(g)
        e <- raw()$example
        ref <- if (!is.null(e) && e$reference %in% g) e$reference else g[max(1L, length(g) - 1L)]
        cmp <- if (!is.null(e) && e$comparison %in% g) e$comparison else g[length(g)]
        updateSelectInput(session, "reference", choices = g, selected = if (isolate(input$reference) %in% g) isolate(input$reference) else ref)
        updateSelectInput(session, "comparison", choices = g, selected = if (isolate(input$comparison) %in% g) isolate(input$comparison) else cmp)
    })

    # the results of a control strain belong to one file of MICs: another file starts without them
    output$control_choice <- renderUI({ input$source; input$file
        fileInput("control", "Control strain results (optional, same columns)", accept = c(".xlsx", ".xls", ".csv", ".txt", ".tsv")) })
    observeEvent(list(input$source, input$file), state$control <- NULL)
    observeEvent(input$control, state$control <- input$control)

    # a sign that is read only when the user says what it means in this laboratory
    with_ge <- reactive({
        d <- raw()$data
        k <- intersect(if (isTRUE(input$layout == "wide")) input$wide else c(input$value, input$operator), names(d))
        any(vapply(d[k], function(v) any(grepl("^ *(>=|\u2265)", v)), TRUE))
    })
    output$ge_choice <- renderUI(if (with_ge()) checkboxInput("ge", "\u2265 after the last concentration means growth in every well: \u22658 on a plate that ends at 8 or 4 mg/L is read as >4", FALSE))

    # the breakpoint as mic_report() takes it: the highest MIC that is not resistant
    breakpoint <- reactive({
        v <- input$breakpoint
        if (is.null(v) || is.na(v) || v <= 0) return(NULL)
        if (!isTRUE(input$convention == "from")) return(v)
        tested <- unique(unlist(imported()$panels))
        near <- tested[abs(log2(tested / (v / 2))) < .1]
        if (length(near)) near[1L] else v / 2
    })
    output$breakpoint_note <- renderUI(if (isTRUE(input$convention == "from")) {
        b <- tryCatch(breakpoint(), error = function(e) NULL)
        if (!is.null(b)) p(class = "hint", sprintf("Resistant at %s mg/L or more: the highest MIC that is not resistant is %s mg/L.", format(input$breakpoint), format(b)))
    })

    chosen <- function(v) if (is.null(v) || v == none || !v %in% names(raw()$data)) NULL else v
    lab <- reactive(chosen(input$laboratory))
    # the arguments of read_mic_table() besides the file, as chosen on the left
    read_args <- reactive({
        f <- source_file(); wide <- isTRUE(input$layout == "wide")
        if (wide) req(all(input$wide %in% names(raw()$data))) else req(input$value %in% names(raw()$data))
        own <- input$source == "file" && !is.null(input$plates)
        inside <- input$source == "file" && !own && length(f$plate_sheet) > 0L
        args <- list(plates = if (own) input$plates$datapath else if (inside) f$path,
                     value = if (!wide) input$value, panel = chosen(input$panel), antibiotic = if (!wide) chosen(input$antibiotic),
                     laboratory = lab(), count = chosen(input$count), operator = if (!wide) chosen(input$operator), wide = if (wide) input$wide,
                     sheet = if (!identical(f$sheet, 1)) f$sheet, plate_sheet = if (inside) f$plate_sheet[1L],
                     ge = if (isTRUE(input$ge) && with_ge()) "previous")
        if (wide && !length(input$wide)) stop("Choose the columns that hold the MICs.", call. = FALSE)
        args[!vapply(args, is.null, TRUE)]
    })
    read_as <- function(path, args) withCallingHandlers(do.call(read_mic_table, c(list(path), args)),
                                                        warning = function(w) invokeRestart("muffleWarning"))  # shown in the status line
    imported <- reactive({
        table_read()
        read_as(source_file()$path, read_args())
    })
    unread <- function(x) {
        n <- if (!is.null(x$count_column)) x$data[[x$count_column]] else rep(1L, nrow(x$data))
        bad <- is.na(x$data$bounds$left)
        list(n = sum(n[bad]), of = sum(n), why = if (any(bad)) names(sort(table(x$problems$explanation[match(x$data$.mic_row[bad], x$problems$row)]), decreasing = TRUE))[1L])
    }

    code_now <- reactive({
        f <- source_file(); a <- read_args()
        show <- function(v) if (length(v) > 1L) paste0("c(", paste(quote_r(v), collapse = ", "), ")") else quote_r(v)
        call_of <- function(name, file) {
            shown <- vapply(names(a), function(k) paste(k, "=", if (k == "plates") quote_r(if (!is.null(input$plates)) input$plates$name else f$name) else show(a[[k]])), "")
            paste0(name, " <- read_mic_table(", paste(c(file, shown), collapse = paste0(",\n", strrep(" ", nchar(name) + 19L))), ")")
        }
        c("library(micsurv)",
          call_of("mics", if (!is.null(f$example)) sprintf("system.file(\"extdata\", %s, package = \"micsurv\")", quote_r(f$name)) else quote_r(f$name)),
          if (!is.null(state$control)) call_of("controls", quote_r(state$control$name)),
          "# Make the report to see the call of mic_report().")
    })
    # the code of the report shown, not of settings changed since
    code_lines <- reactive(if (!is.null(state$code)) state$code else code_now())
    settings_now <- reactive(list(source_file()$name, source_file()$path, tryCatch(read_args(), error = function(e) NULL), state$control$name, input$group, input$drug, input$reference, input$comparison,
                                  tryCatch(breakpoint(), error = function(e) NULL), input$n_perm, input$seed, input$organism, input$title, input$author, input$date, input$isolate))
    observeEvent(settings_now(), state$error <- NULL, ignoreInit = TRUE)

    observeEvent(input$run, {
        state$error <- NULL
        withProgress(message = "Comparing the MICs", value = .2, {
            res <- tryCatch({
                mics <- imported()
                wide <- isTRUE(input$layout == "wide")
                drugs <- if (wide) input$wide else if (!is.null(chosen(input$antibiotic))) unique(stats::na.omit(raw()$data[[input$antibiotic]]))
                control <- NULL
                if (!is.null(state$control)) control <- read_as(state$control$datapath, read_args())
                incProgress(.3, detail = "permutations and model")
                args <- list(mics, group = input$group, reference = input$reference, comparison = input$comparison,
                             laboratory = lab(), control = control, breakpoint = breakpoint(), n_perm = as.integer(input$n_perm),
                             seed = as.integer(input$seed), date = input$date)
                if (length(drugs) > 1L) { args$antibiotic <- if (wide) "antibiotic" else input$antibiotic; args$drug <- input$drug }
                if (is.null(chosen(input$count)) && !is.null(chosen(input$isolate))) args$isolate <- input$isolate
                if (nzchar(input$organism)) args$organism <- input$organism
                if (nzchar(input$title)) args$title <- input$title
                if (nzchar(input$author)) args$author <- input$author
                do.call(mic_report, args)
            }, error = function(e) e)
            if (inherits(res, "error")) { state$error <- conditionMessage(res); state$report <- state$html <- state$code <- NULL; return() }
            incProgress(.4, detail = "writing the report")
            state$report <- res
            state$html <- mic_report_html(res)
            now <- code_now()
            state$code <- c(now[-length(now)], micsurv:::report_code(res))
            state$made_with <- settings_now()
        })
        updateTabsetPanel(session, "tabs", "Report")
    })

    output$status <- renderUI({
        if (!is.null(state$error)) return(div(class = "alert", strong("The report could not be made. "), state$error))
        if (input$source == "file" && is.null(input$file)) return(div(class = "ok", "Choose the file with the MICs."))
        x <- tryCatch(imported(), error = function(e) e)
        if (inherits(x, "shiny.silent.error")) return(NULL)
        if (inherits(x, "error")) return(div(class = "alert", strong("The MICs could not be read. "), conditionMessage(x)))
        n <- if (!is.null(x$count_column)) x$data[[x$count_column]] else rep(1L, nrow(x$data))
        s <- x$data$bounds; ok <- !is.na(s$left); u <- unread(x)
        inside <- sum(n[ok & s$left > 0 & is.finite(s$right)]) / max(1, sum(n[ok]))
        tagList(
            if (!is.null(state$report) && !identical(state$made_with, settings_now()))
                div(class = "alert", strong("The settings have changed since this report was made. "), "Press Make the report to bring it up to date."),
            if (u$n) div(class = "alert", strong(sprintf("%s of %s MICs could not be read and will be left out. ", format(u$n, big.mark = ","), format(u$of, big.mark = ","))),
                         sprintf("Most often: %s. The tab Data lists them.", u$why), if (with_ge() && !isTRUE(input$ge)) " For results written with \u2265 tick the box in step 2."),
            if (isTRUE(input$group %in% names(raw()$data)) && looks_like_dates(raw()$data[[input$group]]))
                div(class = "alert", strong(sprintf("The column %s holds dates. ", input$group)), "To compare years, add a column with the year and choose it as the group."),
            div(class = "ok", sprintf("%s MICs read; %.1f%% lie inside the tested range of their plates, the others are kept as limits.", format(sum(n[ok]), big.mark = ","), 100 * inside)))
    })
    output$report_frame <- renderUI({
        if (is.null(state$html)) return(div(class = "empty", p("Choose the data and the two groups, then press", strong("Make the report.")),
                                            p(class = "hint", "It takes from a few seconds to about half a minute.")))
        # the page shown is the file that the download writes
        tags$iframe(srcdoc = state$html, class = "report")
    })
    output$import_text <- renderPrint({
        x <- tryCatch(imported(), error = function(e) e)
        if (inherits(x, "error")) cat(conditionMessage(x)) else { print(x); if (nrow(x$problems)) {
            k <- intersect(c("row", "raw_value", "panel_id", "explanation"), names(x$problems))
            cat("\nMICs that could not be read", if (nrow(x$problems) > 50L) sprintf(", the first 50 of %d", nrow(x$problems)), ":\n", sep = "")
            print(utils::head(x$problems[k], 50L), row.names = FALSE) } }
    })
    output$head <- renderTable(utils::head(raw()$data, 12L))
    output$code <- renderText(paste(code_lines(), collapse = "\n"))
    for (t in list(c("template_xlsx", "micsurv-template.xlsx"), c("template_mics", "mics.csv"), c("template_plates", "plates.csv"))) local({
        name <- t[2L]
        output[[t[1L]]] <- downloadHandler(filename = name, content = function(file) file.copy(template(name), file))
    })
    output$download <- downloadHandler(
        filename = function() micsurv:::report_file(state$report),
        content = function(file) { req(state$report); write_mic_report(state$report, file) })
    output$has_report <- reactive(!is.null(state$report))
    outputOptions(output, "has_report", suspendWhenHidden = FALSE)
    output$download_table <- downloadHandler(
        filename = function() sub("html$", "csv", micsurv:::report_file(state$report)),
        content = function(file) utils::write.csv(state$report$compare$scan$table, file, row.names = FALSE))
    output$download_code <- downloadHandler(
        filename = function() sub("html$", "R", micsurv:::report_file(state$report)),
        content = function(file) writeLines(code_lines(), file, useBytes = TRUE))
}

shinyApp(ui, server)
