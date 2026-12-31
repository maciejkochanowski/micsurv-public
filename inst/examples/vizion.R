# Fixed two-laboratory reproducibility comparison on actual Vizion readings.
library(micsurv)
vizion_example <- function(dest) {
    root <- system.file("extdata","vizion",package="micsurv",mustWork=TRUE)
    d <- read.csv(file.path(root,"readings.csv"),colClasses="character")
    dict <- read.csv(file.path(root,"dilutions.csv"),colClasses="character")
    d$mic <- dict$CONC[match(as.numeric(d$VZ),as.numeric(dict$DILUTION))]
    wells <- sort(unique(as.numeric(sub("^(<=|>)","",dict$CONC))))
    d$test_method <- "Vizion broth microdilution"
    # Select by the stable plate ID before reviewing any MIC. Site and EQA strain
    # are crossed. Blinded strain labels can refer to the same EQA strain.
    key <- interaction(d$EQA_STRAIN,d$LABORATORY,drop=TRUE)
    first <- tapply(d$PLATE,key,function(x) sort(x,method="radix")[1L])
    d$primary <- as.logical(d$PLATE==first[as.character(key)])
    ok <- d$primary & !is.na(d$mic)
    paired <- intersect(d$EQA_STRAIN[ok & d$LABORATORY=="A"],d$EQA_STRAIN[ok & d$LABORATORY=="B"])
    drop <- which(!d$EQA_STRAIN %in% paired)
    exclude <- stats::setNames(rep("No interpretable prespecified primary in both sites",length(drop)),drop)
    i <- import_mic_table(d,list(UKMYC5=wells),"mic","PLATEDESIGN",default_unit="mg/L",
        isolate_id="EQA_STRAIN",measurement_id="PLATE",laboratory="LABORATORY",
        primary="primary",repeat_within="LABORATORY")
    r <- mic_contrast_report(i,bounds~LABORATORY,data.frame(LABORATORY=c("A","B")),
        "Mycobacterium tuberculosis","AMI",antibiotic_col="DRUG",single_pair=TRUE,
        cluster="EQA_STRAIN",uncertainty="cluster_jackknife_t",dist="lognormal",exclude=exclude)
    dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    save <- function(x,n) write.csv(x,file.path(dest,paste0(n,".csv")),row.names=FALSE)
    save(r$publication,"publication")
    save(cbind(r$row_audit,plate_id=d$PLATE,raw_code=d$VZ,primary=d$primary,
               i$data$bounds[c("left","right")]),"audit")
    save(r$panel_comparison,"panels")
    save(r$cohort_flow,"counts")
    invisible(r)
}
if (sys.nframe()==0L) vizion_example(commandArgs(trailingOnly=TRUE)[1L])
