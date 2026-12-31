decision_input <- function() {
    d <- data.frame(g=rep(c("a","b"),each=4),p="A",farm=rep(1:4,2),
                    v=rep(c("<=1","4","8",">8"),2),n=c(50,22,18,10,10,35,25,30))
    import_mic_table(d,list(A=c(1,4,8)),"v","p",default_unit="mg/L",count="n")
}

decision_review <- function(...) mic_review(decision_input(),bounds~g,data.frame(g=c("a","b")),
    "Example","Drug",single_pair=TRUE,B=0,...)

test_that("fast reviews reuse the extended family without prediction fits",{
    v <- decision_review(intervals=TRUE)
    a <- decision_review()
    e <- decision_review(extended=TRUE,cv_folds=2L,cv_repeats=1L)
    expect_identical(v$result,e$result)
    expect_identical(v$intervals,e$intervals)
    expect_identical(v$report$distribution$confidence_budget,e$report$distribution$confidence_budget)
    expect_identical(v$report$aft$table,a$report$aft$table)
    expect_null(v$prediction)
    expect_null(v$diagnostics)
    expect_null(a$intervals)
    expect_null(summary(a)$intervals)
    expect_error(decision_review(intervals=NA),"intervals")
    expect_error(decision_review(intervals=TRUE,scale_sensitivity=TRUE),"extended")
    expect_error(summary(a,interval=c(1,4)),"intervals=TRUE")
    expect_error(summary(v,threshold=3),"threshold")
    expect_error(summary(v,interval=c(1,3)),"already")
    expect_error(summary(v,interval=c(4,1)),"left")
    expect_error(summary(v,threshold=1,interval=c(1,4)),"either")
    expect_error(summary(v,1),"by name")
    expect_output(print(v),"in each interval of MICs")
})

test_that("summaries subset estimates without changing the multiplicity allocation",{
    v <- decision_review(intervals=TRUE,extra_intervals=data.frame(left=1,right=2),
                         aft=FALSE,cdf_intersection=TRUE)
    s <- summary(v)
    expect_s3_class(s,"summary.mic_review")
    expect_equal(nrow(s$intervals),4L)
    expect_equal(s$intervals$right[s$intervals$adjacent],c(4,8))
    expect_equal(review_adjacent(v$intervals,v$resolution$shared)$right,c(4,8))
    t <- summary(v,threshold=1)
    expect_equal(t$thresholds$delta_lower,.4)
    expect_identical(t$thresholds$status,"supported")
    expect_identical(t$model$status,"unavailable")
    expect_false(t$model$reportable)
    expect_match(t$statement,"an increase")
    expect_output(print(t),"From the MICs alone")
    i <- summary(v,interval=c(1,2))
    expect_length(i$thresholds$threshold,0L)
    expect_false(i$intervals$adjacent)
    expect_identical(i$intervals$status,"unresolved")
    expect_identical(i$confidence_budget,s$confidence_budget)
    expect_identical(i$intervals$ci_lower,v$intervals$ci_lower[1L])
    expect_lt(i$intervals$delta_lower,i$intervals$delta_upper)
    expect_match(i$statement,"between .* of the isolates")
    expect_match(i$statement,"they include no change")
    expect_equal(s$sample$reported,v$resolution$sample$reported)
    expect_true(any(s$sample$reported=="> 8"))
    expect_true(any(s$sample$reported=="<= 1"))
    expect_equal(s$ratios,v$resolution$ratios)
})

test_that("a change in fitted direction keeps interval-only evidence and removes the ratio advice",{
    # Construct just the components of a review needed by the advice rule.
    r <- list(distribution=list(table=data.frame(direction="unresolved"),
        intervals=data.frame(direction="increase"),n_excluded=0),
        primary="loglogistic",aft=list(quantiles=NULL),aft_status="ok")
    panel <- list(estimable=TRUE)
    audit <- list(summary=data.frame(family=r$primary,status="not_excluded"))
    advise <- function(...) review_advice(r,panel,NULL,audit,NULL,.05,...)
    expect_equal(advise()$status,"conditional_ratio")
    sc <- list(status="ok",table=data.frame(prob=c(.5,.9,.5,.9),ratio=c(.6,.4,1.1,.7)))
    got <- advise(sensitivity=sc)
    expect_equal(got$status,"measured_contrasts")
    expect_true(any(grepl("same spread of MICs",got$notes)))
    expect_false(any(grepl("holds for the chosen model",got$notes)))
    r$distribution$intervals$direction <- "unresolved"
    expect_equal(advise(sensitivity=sc)$status,"unresolved")
})

test_that("no common wells remain explicit and drawing summaries preserves the RNG",{
    d <- data.frame(g=rep(c("a","b"),each=2),p=rep(c("A","B"),each=2),
                    v=c("<=1",">2","<=4",">8"),n=c(30,10,10,30))
    x <- import_mic_table(d,list(A=c(1,2),B=c(4,8)),"v","p",default_unit="mg/L",count="n")
    v <- mic_review(x,bounds~g,data.frame(g=c("a","b")),"E","G",single_pair=TRUE,
                    intervals=TRUE,aft=FALSE)
    expect_output(print(summary(v)),"No two common")
    expect_match(summary(v)$statement,"cannot be separated")
    expect_false(summary(v)$model$reportable)
    clustered <- decision_review(intervals=TRUE,cluster="farm",weighting="cluster",aft=FALSE)
    expect_equal(summary(clustered)$n_shared_clusters,4)
    expect_equal(summary(clustered)$intervals$delta_lower,rep(0,3))
    ordinary <- decision_review()
    fast <- decision_review(intervals=TRUE)
    f <- tempfile(fileext=".pdf")
    grDevices::pdf(f)
    set.seed(91)
    before <- .Random.seed
    tryCatch({
        mar <- graphics::par("mar")
        for (u in list(v,clustered,ordinary,fast)) {
            expect_silent(summary(u))
            expect_silent(plot(u,view="decision"))
            expect_equal(graphics::par("mar"),mar)
        }
    },finally=grDevices::dev.off())
    expect_identical(before,.Random.seed)
    unlink(f)
})
