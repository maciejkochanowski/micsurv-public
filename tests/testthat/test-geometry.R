geo_fixture <- function() {
    d <- data.frame(yr=rep(c(.1,.2,.3),each=4),group=rep(c("a","b"),each=2,times=3),
        farm=rep(c("F1","F2","F3","F4"),3),plate="A",mic=rep(c("<=1",">4"),6),
        n=c(10,30,30,30,5,5,10,10,20,20,10,10))
    import_mic_table(d,list(A=c(1,2,4)),"mic","plate",default_unit="mg/L",count="n")
}
# These tests describe a series with one standard population.
geo_series <- function(i=geo_fixture(),...,standard="series") {
    mic_trajectory(i,"yr",c(.1,.2,.3),"S","D","group",single_pair=TRUE,standard=standard,...)
}

test_that("a single population defines a series, including shared sampling units",{
    x <- geo_series(pairs="all")
    expect_equal(x$design$n,c(100,30,60))
    expect_equal(x$diagnostics$strata$weight,c(90,100)/190)
    a <- subset(x$thresholds,threshold==1)
    expect_equal(a$reference_lower[1],(90*.75+100*.5)/190)
    expect_equal(a$delta_lower[1],-.25*90/190)
    expect_equal(a$delta_lower[2],a$delta_lower[1]+a$delta_lower[3])
    expect_equal(x$distances$W1,3*abs(a$delta_lower))
    expect_equal(x$distances$D,abs(a$delta_lower))
    expect_equal(x$thresholds$contribution[1:3],rep(1/3,3))
    expect_true(all(is.na(x$thresholds$contribution[7:9])))
    expect_equal(sum(unlist(lapply(x$diagnostics$budgets,function(z) z$contrast))),.05)
    y <- geo_series(weighting="cluster",cluster="farm",pairs="all")
    expect_equal(y$design$units,rep(4,3))
    expect_equal(y$distances$W1,rep(0,3))
    expect_equal(y$thresholds$ci_upper,rep(1,9))
    expect_equal(y$thresholds$ci_lower,rep(-1,9))
    expect_equal(geo_series(standardize="equal")$diagnostics$strata$weight,c(.5,.5))
})

test_that("compression, duplicates and input order preserve a trajectory",{
    d <- geo_fixture()$data
    d <- d[rep(rev(seq_len(nrow(d))),rev(d$n)),c("yr","group","farm","plate","mic")]
    imp <- import_mic_table(d,list(A=c(1,2,4)),"mic","plate",default_unit="mg/L")
    expect_equal(geo_series(imp)$thresholds,geo_series()$thresholds,tolerance=1e-12)
    expect_equal(geo_series(imp,cluster="farm")$thresholds,
                 geo_series(cluster="farm")$thresholds,tolerance=1e-12)
    expect_error(geo_series(weighting="cluster"),"cluster")
    expect_error(geo_series(count=NULL),"frequency")
    expect_error(geo_series(grid=c(2,1)),"increasing")
    expect_error(geo_series(grid=c(1,1)),"increasing")
    expect_error(geo_series(grid=NULL),"grid")
    expect_error(mic_geometry(imp),"mic_review")
})

test_that("support and panel changes are explicit",{
    d <- geo_fixture()$data[,c("yr","group","farm","plate","mic","n")]
    get_import <- function(s) import_mic_table(s,list(A=c(1,2,4),B=c(1,4)),
        "mic","plate",default_unit="mg/L",count="n")
    dropped <- get_import(d[-c(7,8),])
    expect_error(geo_series(dropped),"support")
    out <- geo_series(dropped,support="overlap")
    expect_equal(out$design$n,c(40,10,40))
    expect_equal(out$design$excluded,c(60,0,20))
    d$plate[5] <- "B"
    expect_error(geo_series(get_import(d)),"Multiple panels")
    d$plate[5:8] <- "B"
    z <- geo_series(get_import(d),grid="both")
    expect_equal(unique(z$distances$grid),c("shared","union"))
    expect_equal(sum(unlist(lapply(z$diagnostics$budgets,function(b) b$contrast))),.05)
    expect_match(z$warnings[1],"different plates")
    expect_error(geo_grids(list(c(1,2),c(3,4)),"shared"),"No shared")
    expect_equal(geo_grids(list(c(1,2),c(3,4)),"union")$union,1:4)
})

test_that("a stored review reuses the originally protected family",{
    rev <- mic_review(geo_fixture(),bounds~yr+group,
        data.frame(yr=c(.1,.2),group="a"),"S","D",single_pair=TRUE,
        aft=FALSE,intervals=TRUE)
    a <- mic_geometry(rev)
    expect_identical(a$thresholds$ci_lower,rev$result$ci_lower)
    expect_identical(a$thresholds$ci_upper,rev$result$ci_upper)
    expect_identical(a$diagnostics$rows$weight,rev$population$weights)
    expect_equal(a$distances$ci_lower,sum(pmax(0,rev$result$ci_lower,-rev$result$ci_upper)))
    expect_equal(a$distances$ci_upper,sum(pmax(abs(rev$result$ci_lower),abs(rev$result$ci_upper))))
    expect_equal(mic_geometry(rev,c(1,2))$thresholds$ci_lower,rev$result$ci_lower[1:2])
    z <- mic_geometry(rev,c(.5,1,2,4))
    expect_true(is.na(z$distances$ci_lower))
    expect_equal(z$thresholds$direction[1],"unavailable")
    expect_equal(z$thresholds$ci_lower[2:4],rev$result$ci_lower)
})

test_that("the three year FDA example uses all and only the selected version",{
    d <- read.csv(system.file("extdata","narms_ecoli_gentamicin_2010_2014.csv",
                              package="micsurv",mustWork=TRUE))
    x <- import_mic_table(d[d$plate=="CMV2AGNF",],list(CMV2AGNF=2^(-2:4)),
        "MIC_mg_L","plate","operator",default_unit="mg/L",source="FDA",count="n")
    s <- mic_trajectory(x,"year",2011:2013,"Escherichia coli","Gentamicin",
        c("product_code","state"),pairs="all",grid="both",single_pair=TRUE,standard="series")
    expect_equal(nrow(s$thresholds),21)
    # One standard population: the changes add up along the series.
    at <- summary(s,threshold=.5)$thresholds$delta_lower
    expect_equal(at[1]+at[3],at[2],tolerance=1e-12)
    # Default: each pair is standardised to its own two years and equals the
    # two-year series and the review of the same two years.
    p <- mic_trajectory(x,"year",2011:2013,"Escherichia coli","Gentamicin",
        c("product_code","state"),pairs="all",grid="both",single_pair=TRUE)
    expect_identical(p$standard,"pair")
    two <- function(a,b) {
        xi <- import_mic_table(d[d$plate=="CMV2AGNF" & d$year %in% c(a,b),],list(CMV2AGNF=2^(-2:4)),
            "MIC_mg_L","plate","operator",default_unit="mg/L",source="FDA",count="n")
        mic_trajectory(xi,"year",c(a,b),"Escherichia coli","Gentamicin",
            c("product_code","state"),grid="both",single_pair=TRUE)$thresholds$delta_lower
    }
    pick <- function(a,b) p$thresholds$delta_lower[p$thresholds$reference==a & p$thresholds$comparison==b]
    expect_equal(pick(2011,2012),two(2011,2012),tolerance=1e-12)
    expect_equal(pick(2012,2013),two(2012,2013),tolerance=1e-12)
    xr <- import_mic_table(d[d$plate=="CMV2AGNF" & d$year %in% 2011:2012,],list(CMV2AGNF=2^(-2:4)),
        "MIC_mg_L","plate","operator",default_unit="mg/L",source="FDA",count="n")
    rv <- mic_review(xr,bounds~year+product_code+state,data.frame(year=c("2011","2012"),
        product_code="GB",state="GA"),"Escherichia coli","Gentamicin",single_pair=TRUE)
    expect_equal(pick(2011,2012)[1:7],rv$result$delta_lower,tolerance=1e-10)
    expect_match(gsub("[[:space:]]+"," ",paste(capture.output(print(p)),collapse=" ")),
        "the weights come from the isolates of those two periods")
    expect_equal(s$distances$W1,c(.4748182123102174,.2021640313693804,.30449121716277305))
    expect_equal(summary(s,threshold=.5)$thresholds$delta_lower,
        c(.3373345910519443,.15088054136880436,-.18645404968313994))
})
