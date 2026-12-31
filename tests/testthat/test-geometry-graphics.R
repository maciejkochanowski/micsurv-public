geometry_plot_input <- function() {
    d <- data.frame(year=rep(2011:2013,each=3),plate=rep(c("A","B","B"),each=3),
        MIC=rep(c("<=1","4",">4"),3),n=c(30,60,10,75,15,10,20,50,30))
    import_mic_table(d,list(A=c(1,4),B=c(1,2,4)),"MIC","plate",
                     default_unit="mg/L",count="n")
}

test_that("a labelled threshold keeps both grids and their original protection",{
    x <- mic_trajectory(geometry_plot_input(),"year",2011:2013,"Species","Drug",standard="series",
                        grid="both",pairs="all",single_pair=TRUE)
    a <- summary(x,threshold=1)
    expect_s3_class(a,"summary.mic_geometry")
    expect_identical(a$distances,x$distances)
    expect_identical(a$thresholds,subset(x$thresholds,threshold==1))
    expect_equal(nrow(a$thresholds),6)
    expect_length(a$statement,6L)
    expect_true(any(grepl("a decrease",a$statement)))
    expect_true(any(grepl("an increase",a$statement)))
    expect_identical(a$diagnostics$budgets,x$diagnostics$budgets)
    expect_identical(unique(summary(x,threshold=2)$distances$grid),"union")
    expect_error(summary(x,threshold=c(1,2)),"one threshold")
    expect_error(summary(x,threshold=3),"one threshold")
    expect_error(summary(x,2),"by name")
    expect_output(print(a),"different plates")
    expect_output(print(x),"percentage points")
    expect_output(print(x),"mean_steps")
})

test_that("geometry plots preserve device layout and distinguish missing limits",{
    v <- mic_review(geometry_plot_input(),bounds~year,data.frame(year=2011:2012),
        "Species","Drug",single_pair=TRUE,aft=FALSE,thresholds=c(1,4))
    x <- mic_geometry(v,grid="both")
    s <- summary(x,threshold=2)
    expect_identical(s$thresholds$direction,"unavailable")
    expect_match(s$statement,"No limits are available")
    expect_true(is.na(s$distances$ci_lower))
    y <- mic_trajectory(geometry_plot_input(),"year",2011:2013,"Species","Drug",standard="series",
                        grid="both",pairs="all",single_pair=TRUE)
    f <- tempfile(fileext=".pdf")
    grDevices::pdf(f,width=6,height=5)
    on.exit({grDevices::dev.off();unlink(f)})
    set.seed(417)
    before <- .Random.seed
    m <- graphics::par("mar")
    for (z in list(x,y)) {
        expect_silent(plot(z))
        expect_silent(plot(z,view="thresholds",threshold=2))
        expect_silent(plot(z,view="trajectory",threshold=1))
        expect_silent(plot(z,view="resolution"))
        expect_silent(plot(z,view="resolution",grid="shared",pair=1L))
        expect_identical(graphics::par("mar"),m)
    }
    expect_silent(plot(y,view="thresholds",grid="union",pair=3,main="MIC changes"))
    expect_error(plot(y,pair=2),"only for thresholds")
    expect_error(plot(y,grid="custom"),"stored grid")
    expect_error(plot(y,view="thresholds",pair=4),"one pair")
    expect_error(plot(y,view="resolution",threshold=1),"full grid")
    expect_error(plot(y,grid="shared",threshold=2),"one threshold")
    expect_identical(before,.Random.seed)
})
