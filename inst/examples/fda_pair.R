# Rscript --vanilla /path/to/installed/examples/fda_pair.R output_directory
library(micsurv)
replicate_fda_pair <- function(out, folder=system.file("extdata","fda_export",package="micsurv",mustWork=TRUE)) {
    dir.create(out,recursive=TRUE,showWarnings=FALSE)
    wide <- read.csv(file.path(folder,"retail.csv"),check.names=FALSE)
    dictionary <- read.csv(file.path(folder,"panels.csv"))
    grids <- split(dictionary$mg_L, paste(dictionary$plate,dictionary$drug,sep="/"))
    make_long <- function(code,name) {
        data.frame(worksheet_row=wide$worksheet_row,ISOLATE_ID=wide$ISOLATE_ID,
            test_method="Broth microdilution",year=factor(wide$YEAR),product=wide$MEAT_TYPE,
            state=wide$STATE,organism=paste(wide$GENUS_NAME,wide$SPECIES),drug=name,
            panel=paste(wide$PLATE,name,sep="/"),operator=wide[[paste(code,"Sign")]],value=wide[[code]])
    }
    d <- rbind(make_long("GEN","Gentamicin"),make_long("STR","Streptomycin"))
    imp <- import_mic_table(d,grids,"value","panel",operator="operator",default_unit="mg/L",source="FDA",
        isolate_id="ISOLATE_ID",measurement_id="worksheet_row")
    stopifnot(!nrow(imp$problems))
    profiles <- data.frame(year=c("2010","2014"),product="GB",state="GA")
    for (name in c("Gentamicin","Streptomycin")) {
        r <- mic_contrast_report(imp,bounds~year+product+state,profiles,
            organism="Escherichia coli",antibiotic=name,organism_col="organism",antibiotic_col="drug")
        export <- function(table,suffix) write.csv(table,file.path(out,paste0(name,"-",suffix,".csv")),
                                                   row.names=FALSE,fileEncoding="UTF-8")
        export(r$publication,"publication")
        export(r$table,"details")
        export(r$panel_comparison,"panels")
        export(r$cohort_flow,"counts")
        audit <- cbind(r$row_audit,worksheet_row=d$worksheet_row,panel=d$panel,
                       operator=d$operator,raw_value=d$value,imp$data$bounds[c("left","right")])
        export(audit,"audit")
    }
    invisible(out)
}
if (sys.nframe()==0L) {
    args <- commandArgs(trailingOnly=TRUE)
    stopifnot(length(args)==1L)
    replicate_fda_pair(args[1])
}
