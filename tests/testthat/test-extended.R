extended_input <- function(cluster=FALSE) {
    d <- data.frame(group=rep(c("a","b"),each=4),
        reading=rep(c("<=1","2","4",">4"),2),farm=paste0("farm",rep(1:4,2)),
        panel="A",n=c(40,20,20,20,10,20,35,35))
    if (!cluster) d$farm <- NULL
    import_mic_table(d,list(A=c(1,2,4)),"reading","panel",default_unit="mg/L",count="n")
}
extended_call <- function(x=extended_input(),...) mic_review(x,bounds~group,
    data.frame(group=c("a","b")),"E","G",single_pair=TRUE,B=0,...)
test_that("the extension is opt-in and does not change standard reports",{
    a <- extended_call()
    expect_identical(names(a),names(extended_call(extended=FALSE)))
    expect_null(a$intervals)
    expect_null(a$prediction)
    expect_null(a$diagnostics)
    expect_error(extended_call(extra_intervals=data.frame(left=1,right=2)),"extended")
    expect_error(extended_call(extended=TRUE,cv_folds=1),"folds")
    expect_error(extended_call(extended=NA),"extended")
    b <- extended_call(extended=TRUE,cv_folds=2L,cv_repeats=1L)
    expect_equal(nrow(b$intervals),3L)
    expect_equal(a$result$delta_lower,b$result$delta_lower)
    expect_equal(a$resolution$ratios,b$resolution$ratios)
    expect_true(all(b$result$ci_lower<=a$result$ci_lower))
    budget <- b$report$distribution$confidence_budget
    expect_equal(sum(budget$contrast,budget$group,budget$interval),.05)
    expect_equal(sum(budget$group),.025)
    expect_equal(budget$interval,rep(.025/6,3))
    expect_equal(nrow(b$diagnostics$summary),21L)
    expect_output(print(b),"left out of the fit \\(Brier score")
    expect_equal(b$warning,a$warning)
    expect_equal(b$report$aft$table,a$report$aft$table)
    f <- tempfile(fileext=".pdf")
    grDevices::pdf(f)
    tryCatch(for (v in c("thresholds","intervals","prediction","diagnostics"))
        expect_silent(plot(b,view=v)),finally=grDevices::dev.off())
    unlink(f)
})
test_that("unidentified bands respect right closure, limits, and reference reversal",{
    d <- data.frame(g=rep(0:1,each=5),n=rep(1:5,2))
    d$bounds <- data.frame(left=c(0,1,1,2,4,0,1,2,4,8),
        right=c(1,2,4,4,Inf,2,2,4,8,Inf))
    cuts <- data.frame(left=1,right=2)
    run <- function(d,a=0,b=1,method="hoeffding") mic_distribution_contrast(d,"g",a,b,
        c(2,1),count="n",inference=method,intervals=cuts,threshold_weights=c(3,1))
    v <- run(d)
    x <- v$intervals
    expect_equal(x$reference_lower,2/15)
    expect_equal(x$reference_upper,5/15)
    expect_equal(x$comparison_lower,2/15)
    expect_equal(x$comparison_upper,3/15)
    expect_equal(x$ambiguous,4)
    expect_false(x$identified)
    expect_equal(sum(v$confidence_budget$contrast,v$confidence_budget$interval),.05)
    expect_equal(v$confidence_budget$contrast,c(1,3)*.05/6)
    for (m in c("adaptive","hoeffding")) {
        u <- run(d,method=m)$intervals
        r <- run(d,1,0,m)$intervals
        expect_equal(r$ci_lower,-u$ci_upper)
        expect_equal(r$delta_lower,-u$delta_upper)
        full <- d[rep(seq_len(nrow(d)),d$n),]
        full$n <- 1
        expect_equal(u,run(full,method=m)$intervals,tolerance=1e-10)
    }
    d$bounds <- log2(d$bounds)
    attr(d$bounds,"scale") <- "log2"
    expect_equal(run(d)$intervals,x)
    expect_error(mic_bands(1,data.frame(left=2,right=2)),"left")
    expect_error(mic_bands(1,data.frame(left=0,right=1)),"left")
    expect_equal(nrow(mic_bands(1)),0L)
})
test_that("projection bands share the enlarged family and cluster mass",{
    r <- extended_call()$report$aft
    a <- mic_shift_bounds(r,intervals=TRUE)
    expect_equal(a$comparisons,12)
    expect_equal(a$margin,sqrt(.01*log(480)))
    expect_equal(a$intervals$delta_lower,c(0,.15,.15))
    expect_equal(a$intervals$ci_lower,a$intervals$delta_lower-a$margin)
    expect_false("intervals" %in% names(mic_shift_bounds(r)))
    expect_error(mic_shift_bounds(r,intervals=3),"intervals")
    b <- extended_call(extended_input(TRUE),cluster="farm",weighting="cluster",
                       extended=TRUE,cv_folds=2,cv_repeats=1)
    expect_null(b$diagnostics)
    expect_true(b$prediction$clustered)
    expect_equal(b$report$distribution$range_square_sum,1)
    expect_equal(b$intervals$delta_lower,rep(0,3))
    expect_equal(b$intervals$ci_lower,rep(-1,3))
    k <- b$prediction$splits
    expect_identical(k[1:4,1]>0,k[5:8,1]>0)
    expect_error(mic_prediction_check(b,splits=k),"cluster")
    w <- mic_prediction_check(b,folds=5L,repeats=1L)
    expect_match(w$unavailable,"Fewer clusters")
})
test_that("panel gaps retain bounds and ordinal fitting does not require successful AFT",{
    d <- data.frame(g=rep(c("a","b"),each=3),panel=rep(c("A","B"),each=3),
        reading=c("<=1","2",">2","<=4","8",">8"),n=c(10,20,6,6,20,10))
    obj <- import_mic_table(d,list(A=c(1,2),B=c(4,8)),"reading","panel",
                             default_unit="mg/L",count="n")
    run <- function(...) mic_review(obj,bounds~g,data.frame(g=c("a","b")),"E","G",
        single_pair=TRUE,B=0,extended=TRUE,cv_folds=2,cv_repeats=1,aft=FALSE,...)
    a <- run()
    expect_equal(nrow(a$intervals),0L)
    expect_match(a$unavailable$intervals,"common")
    expect_null(a$report$aft)
    expect_true("PO" %in% a$prediction$fits$model)
    b <- run(extra_intervals=data.frame(left=1,right=4))
    expect_false(b$intervals$identified)
    expect_true(b$intervals$delta_lower<b$intervals$delta_upper)
    expect_equal(nrow(b$prediction$contrasts),0L)
    expect_false(any(b$prediction$summary$target=="shared"))
})
test_that("prediction validation uses balanced paired folds and restores RNG",{
    r <- extended_call()
    set.seed(144)
    before <- .Random.seed
    x <- mic_prediction_check(r,folds=3,repeats=2,seed=8)
    expect_identical(.Random.seed,before)
    expect_equal(rowSums(x$splits),2*x$categories$count)
    expect_equal(nrow(x$summary),12L)
    expect_equal(nrow(x$iterations),24L)
    expect_equal(nrow(x$failures),0L)
    expect_true(all(x$summary$brier>=0 & x$summary$brier<=1))
    expect_true(all(x$calibration$predicted>=0 & x$calibration$predicted<=1))
    y <- mic_prediction_check(r,3,2,splits=x$splits)
    expect_equal(x$summary,y$summary)
    expect_error(mic_prediction_check(r,3,2,splits=x$splits+1),"exactly once")
    expect_error(mic_prediction_check(r,1),"folds")
    b <- x$calibration
    expect_equal(b$predicted[b$model=="empirical"],c(.4,.6,.8,.1,.3,.65))
    expect_equal(x$contrasts$predicted[x$contrasts$model=="empirical"],c(.30,.30,.15))
    for (k in split(b,interaction(b$model,b$block))) expect_true(all(diff(k$predicted)>=0))
})
test_that("relaxations preserve the rectangle and the certificate constraints",{
    r <- extended_call()$report$aft
    a <- mic_panel_audit(r)
    b <- mic_panel_audit(r,decompose=TRUE)
    expect_equal(a$summary,b$summary)
    expect_equal(a$wells,b$wells)
    s <- b$diagnostics$summary
    expect_equal(s$slack,s$dual,tolerance=1e-7)
    for (d in split(s,s$family)) {
        v <- d$slack
        expect_true(v[1]+1e-7>=max(v[2:4]))
        expect_true(min(v[2],v[4])+1e-7>=v[5])
        expect_true(v[5]+1e-7>=v[6])
    }
    expect_error(mic_panel_audit(r,decompose=NA),"decompose")
    expect_equal(nrow(b$diagnostics$cells),6L)
    expect_equal(unique(s$units),c("log2_mg_L","link"))
})
