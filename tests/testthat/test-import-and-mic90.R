test_that("a drug-specific procedure follows the source drug through the report", {
    d <- data.frame(organism="E", plate="B", ab_local=c("GEN", "TET", "GEN", rep("CTL", 8)),
        group=c("a", "b", "b", rep(c("a", "b"), each=4)),
        mic=c(">=16", ">=16", ">=8", rep(c("4", "8", "16", ">16"), 2)))
    rule <- data.frame(panel_id="B", mg_L=16, sop="GEN-16", revision="1")
    read <- function(rule, ...) import_mic_table(d, list(B=c(4, 8, 16)), "mic", "plate",
        default_unit="mg/L", ge="previous", ge_reference=rule, ...)
    unknown <- read(rule)
    expect_equal(unknown$problems$row, 1:3)
    rule$antibiotic <- "GEN"
    expect_equal(read(rule)$problems$row, 1:3)
    a <- read(rule, antibiotic_col="ab_local")
    expect_identical(a$antibiotic_col, "ab_local")
    expect_equal(a$ge_audit$antibiotic, d$ab_local[1:3])
    expect_equal(a$ge_audit$status, c("documented", "ambiguous_ge", "ambiguous_ge"))
    expect_equal(a$ge_audit$left, c(8, NA, NA))
    expect_equal(a$ge_audit$right, c(Inf, NA, NA))
    run <- function(drug) mic_contrast_report(a, bounds~group, data.frame(group=c("a","b")),
                                               "E", drug)
    expect_error(run("TET"), "row\\(s\\): 2")
    expect_error(run("GEN"), "row\\(s\\): 3")
    expect_equal(run("CTL")$analysis_rows, 4:11)
    inherited <- mic_contrast_report(a, bounds~group, data.frame(group=c("a","b")),
        "E", "CTL", single_pair=TRUE, antibiotic_col=NULL)
    expect_equal(inherited$analysis_rows, 4:11)
})

test_that("a previously accepted boundary is checked before reusing a saved import", {
    d <- data.frame(organism="E", ab="GEN", alias="different", plate="B",
        g=rep(c("a","b"), each=4), mic=c("4","8","16",">=16","4","8","16",">16"))
    rule <- data.frame(antibiotic="GEN", panel_id="B", mg_L=16, sop="GEN-16", revision="1")
    a <- import_mic_table(d, list(B=c(4,8,16)), "mic", "plate", default_unit="mg/L",
                          ge="previous", ge_reference=rule, antibiotic_col="ab")
    run <- function(object, drug, column) mic_contrast_report(object, bounds~g,
        data.frame(g=c("a","b")), "E", drug, antibiotic_col=column)
    expect_error(run(a,"different","alias"), "Re-import.*4")
    legacy <- a
    legacy$ge_audit$antibiotic <- legacy$antibiotic_col <- NULL
    expect_equal(run(legacy,"GEN","ab")$table$ratio, run(a,"GEN","ab")$table$ratio)
    legacy$ge_reference$antibiotic <- NULL
    expect_error(run(legacy,"GEN","ab"), "Re-import.*4")
    legacy$ge_audit <- NULL
    expect_error(run(legacy,"GEN","ab"), "Re-import.*4")
    legacy$data$ab[4] <- "other"
    expect_false(4L %in% run(legacy,"GEN","ab")$analysis_rows)
})

test_that("a panel-wide reference needs a single source drug for that panel", {
    d <- data.frame(mic=rep(">=16", 4), panel=c("A","A","B","B"), drug=c("G","G","G","T"))
    r <- import_mic_table(d, list(A=c(8,16),B=c(8,16)), "mic", "panel", default_unit="mg/L",
        ge="previous", ge_panel_wide=TRUE, ge_reference=c(A="A SOP", B="B SOP"))
    expect_equal(r$ge_audit$status, rep(c("documented_panel_wide","ambiguous_ge"), each=2))
})

test_that("each requested MIC90 interval is printed beside its own method and level", {
    folder <- system.file("extdata", "joerling", package="micsurv")
    farm <- read.csv(file.path(folder,"isolates.csv"), colClasses=c(farm="character"))
    panel <- read.csv(file.path(folder,"panel.csv"))
    farm$plate <- unique(panel$panel)
    a <- import_mic_table(farm, split(panel$mg_L,panel$panel), "raw_mic", "plate",
                          default_unit="mg/L", isolate_id="isolate")
    methods <- c("model", "cluster_jackknife_t")
    for (order in list(methods, rev(methods))) {
        r <- mic_contrast_report(a, bounds~period, data.frame(period=c("1990-2004","2005-2016")),
            "Brachyspira hyodysenteriae", "Tiamulin", single_pair=TRUE, dist="lognormal",
            exclude=setNames("Published missing MIC", which(farm$raw_mic=="ND")),
            cluster="farm", uncertainty=order)
        printed <- capture.output(print(r))
        words <- gsub("\\s+"," ",paste(printed,collapse=" "))
        expect_match(words, "calculated by the model with 95% interval, and from the MICs alone", fixed=TRUE)
        for (profile in c("reference", "comparison")) {
            group <- c(reference="period 1990-2004", comparison="period 2005-2016")[[profile]]
            lines <- strsplit(trimws(grep(paste0("^ *",group," +MIC90"), printed, value=TRUE)), " +")
            expect_length(lines, length(order))
            for (i in seq_along(order)) {
                # estimate, limits, cell and isolates are those of the publication table
                text <- r$publication[[paste0(profile,"_MIC90")]][i]
                found <- regmatches(text, regexec(paste0("^model ([0-9.]+), CI ([0-9.]+) to ([0-9.]+)[.] ",
                    ".*cell [(]([0-9.]+), ([0-9.Inf]+)[])] mg/L [(]([0-9]+) readings[)]"), text))[[1L]][-1L]
                expect_length(found, 6L)
                cell <- if (found[5L]=="Inf") paste0(">",found[4L]) else found[5L]
                expect_identical(lines[[i]][-(1:3)], c(found[1:3],order[i],cell))
                expect_match(words, paste(found[6L],"with",group), fixed=TRUE)
            }
        }
        expect_match(r$publication$comparison_MIC90[match("model",order)], "22.8 to 123", fixed=TRUE)
        expect_match(r$publication$comparison_MIC90[match("cluster_jackknife_t",order)],
                     "16.1 to 174.3", fixed=TRUE)
    }
})

test_that("unbounded fits match empirical profiles by transformed design and offset", {
    d <- data.frame(x=c(-1,1,-1,1,2,-2,2,-2), shift=c(0,0,1,1,0,0,1,1),
                    mic=c("1","2","4","8",rep(">8",4)), plate="P")
    a <- import_mic_table(d,list(P=c(.5,1,2,4,8)),"mic","plate",default_unit="mg/L")
    p <- data.frame(x=c(1,2),shift=0)
    r <- mic_contrast_report(a,bounds~I(x^2)+offset(shift),p,"E","D",single_pair=TRUE,
                             uncertainty=c("model","cluster_jackknife_t"))
    expect_true(all(is.na(r$table$ratio)))
    expect_equal(r$table$n_reference_profile, c(2,2))
    expect_equal(r$table$reference_MIC90_turnbull_right, c(2,2))
    expect_equal(r$table$comparison_MIC90_turnbull_left, c(8,8))
    expect_equal(nrow(r$quantiles), 8)
})

test_that("weighted empirical cells survive an unbounded or unobserved contrast", {
    d <- data.frame(mic=c("1","2","4",">4","1",">4"), plate="p",
        g=c("a","a","a","b","b","c"), n=c(8,1,1,4,0,0))
    a <- import_mic_table(d, list(p=c(.5,1,2,4)), "mic", "plate", default_unit="mg/L", count="n")
    run <- function(groups) mic_contrast_report(a, bounds~g, data.frame(g=groups), "E", "D",
                                                single_pair=TRUE)
    t <- run(c("a","b"))
    expect_identical(t$table$status, "unbounded_contrast")
    expect_true(is.na(t$table$ratio))
    expect_equal(c(t$table$reference_MIC90_turnbull_left, t$table$reference_MIC90_turnbull_right), c(1,2))
    expect_equal(c(t$table$comparison_MIC90_turnbull_left, t$table$comparison_MIC90_turnbull_right), c(4,Inf))
    expect_equal(t$table$n_comparison_profile, 4)
    expect_match(t$publication$comparison_MIC90, "(4, Inf) mg/L (4 readings)", fixed=TRUE)
    q <- subset(t$quantiles, profile==2 & prob==.9)
    expect_equal(q$turnbull_status, "right_unbounded")
    expect_true(is.na(q$estimate))
    absent <- run(c("a","c"))
    expect_identical(absent$table$status, "unobserved_factor_level")
    expect_equal(absent$table$reference_MIC90_turnbull_right, 2)
    expect_equal(subset(absent$quantiles, profile==2 & prob==.9)$turnbull_status, "no_matching_profile")
    expect_match(absent$publication$comparison_MIC90, "0 readings", fixed=TRUE)
    a$data$x <- 1
    near <- mic_contrast_report(a, bounds~g+x, data.frame(g=c("a","c"), x=c(1+1e-15,1)),
                                "E", "D", single_pair=TRUE)
    expect_equal(near$table$n_reference_profile, 0)
    expect_identical(near$table$reference_MIC90_turnbull_status, "no_matching_profile")
})
