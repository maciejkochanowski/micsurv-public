# Source after library(micsurv). Supply a destination to save the four tables.
read_lab_export <- function(path=system.file("extdata","pilot",package="micsurv")) {
    d <- read.csv(file.path(path,"export.csv"),stringsAsFactors=FALSE,fileEncoding="UTF-8")
    dictionary <- read.csv(file.path(path,"panels.csv"))
    list(data=d,panels=split(dictionary$mg_L,dictionary$panel),source="generic",
         reference=data.frame(antibiotic="PILOT", panel_id="P2", mg_L=8, sop="SOP-P2-04", revision="1"))
}

analyse_lab_export <- function(input, dest=NULL) {
    d <- input$data
    inspect <- function(...) import_mic_table(d,input$panels,value="value",panel="panel",
        operator="operator",unit="unit",source=input$source,count="n",...)
    first <- inspect()
    accepted <- first
    if (nrow(first$problems)) {
        rows <- first$problems$row
        # The supplied SOP authorises this convention on P2 at 8 mg/L only.
        stopifnot(all(first$problems$reason=="ambiguous_ge"),
                  all(d$panel[rows]=="P2" & d$value[rows]==8))
        accepted <- inspect(ge="previous",ge_reference=input$reference)
    }
    stopifnot(!nrow(accepted$problems))
    fit <- fit_micsurv(bounds~product,accepted$data,count=n,dist="lognormal")
    profiles <- data.frame(product=sort(unique(d$product)))
    q <- predict_mic_quantiles(fit,profiles)
    table <- data.frame(product=profiles$product[q$profile],prob=q$prob,
        mic=q$estimate,low=q$conf.low,high=q$conf.high,
        range_low=q$range_low,range_high=q$range_high,extrapolated=q$extrapolated,
        ci_outside_range=q$ci_outside_range,span=q$panel_span_fraction)
    e <- tidy_micsurv(fit)
    results <- list(issues=data.frame(record_id=d$record_id[first$problems$row],reason=first$problems$reason),
        bounds=data.frame(record_id=d$record_id,left=accepted$data$bounds$left,right=accepted$data$bounds$right),
        quantiles=table,effects=data.frame(ratio=e$fold_change,low=e$conf.low,high=e$conf.high,shift=e$log2_shift))
    if (!is.null(dest)) {
        dir.create(dest,recursive=TRUE,showWarnings=FALSE)
        for (name in names(results))
            write.csv(results[[name]],file.path(dest,paste0(name,".csv")),row.names=FALSE)
    }
    results
}
