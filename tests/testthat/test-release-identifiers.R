test_that("decimal identifiers use the original values in comparisons and omissions", {
    run <- function(ids) {
        d <- expand.grid(arm=ids,h=c("x","y"),mic=c("1","2","4"))
        d$panel <- "P"
        x <- import_mic_table(d,list(P=c(1,2,4)),"mic","panel",default_unit="mg/L",by="arm")
        expect_equal(nrow(x$summary),2)
        r <- mic_review(x,bounds~arm+h,data.frame(arm=ids,h="x"),
                        "Example","Drug",single_pair=TRUE,aft=FALSE)
        expect_true(r$comparability$estimable)
        expect_equal(nrow(r$comparability$edges),2)
        expect_true(all(r$omissions$reason==""))
        expect_equal(r$resolution$groups$n,c(6,6))
        expect_equal(r$resolution$groups$left_count,c(2,2))
        expect_equal(r$resolution$groups$right_count,c(0,0))
        expect_equal(r$report$distribution$group_index,rep(1:2,6))
        r$result
    }
    a <- run(c("0.1","0.2"))
    expect_equal(run(c(.1,.2)),a)
    expect_equal(run(factor(c("0.1","0.2"))),a)
    # Different doubles with matching default as.character output.
    expect_equal(run(c(1,1+.Machine$double.eps)),a)
})

test_that("one empirical jump has the same generalized inverse in all encodings", {
    p <- .55+c(-1,0,1)*2^-53
    d <- expand.grid(g=c("A","B"),s=c("X","Y"),mic=c("1","2"))
    d$n <- ifelse(d$mic=="1",55,45)
    d$bounds <- mic_to_interval(d$mic,panel=c(1,2))
    expect_equal(mic_quantile_bounds(d$bounds,p,d$n)$upper,c(1,1,2))
    for (strata in list(NULL,"s")) for (aggregate in c(FALSE,TRUE)) {
        z <- if (aggregate) d else d[rep(seq_len(nrow(d)),d$n),]
        x <- mic_distribution_contrast(z,"g","A","B",1,count=if (aggregate) "n",
            probs=p,strata=strata)
        expect_equal(x$quantiles$lower,rep(c(0,0,1),2))
        expect_equal(x$quantiles$upper,rep(c(1,1,2),2))
    }
})

test_that("an unattainable joint alert cannot support a conditional ratio", {
    d <- data.frame(arm=rep(c("a","b"),each=8),panel="P",
        mic=rep(c("<=0.25","0.5","1","2","4","8","16",">16"),2),
        n=c(1,6,35,8,8,35,6,1,1,6,8,35,35,8,6,1))
    x <- import_mic_table(d,list(P=2^(-2:4)),"mic","panel",default_unit="mg/L",count="n")
    run <- function(B,cl=.999) mic_review(x,bounds~arm,data.frame(arm=c("a","b")),
        "Example","Drug",single_pair=TRUE,B=B,conf.level=cl,seed=151L)
    r <- run(99)
    expect_false(r$warning$reachable)
    expect_true(is.na(r$advice$warning))
    expect_false(r$advice$status=="conditional_ratio")
    expect_true(any(grepl("cannot give a p below the chosen level",r$advice$notes)))
    expect_true(run(999)$warning$reachable)
    expect_true(run(1999,.9995)$warning$reachable)
    expect_true(run(9999)$advice$warning)
    expect_null(run(0)$warning)
})

test_that("a single extended review preserves the original and new targets", {
    d <- expand.grid(arm=c("A","B"),lab=c("x","y"),
                     reading=c("<=1","2","4",">4"))
    d$panel <- "P"
    d$n <- c(15,9,13,9,51,38,47,40,27,42,30,39,7,11,10,12)
    x <- import_mic_table(d,list(P=c(1,2,4)),"reading","panel",default_unit="mg/L",count="n")
    run <- function(...) mic_review(x,bounds~arm+lab,data.frame(arm=c("A","B"),lab="x"),
                  "Example","Drug",single_pair=TRUE,B=0L,...)
    r <- run()
    expect_null(r$scale_sensitivity)
    expect_null(r$prediction)
    expect_error(run(smoothing=TRUE),"extended")
    y <- run(extended=TRUE,cv_folds=2L,cv_repeats=1L,scale_sensitivity=TRUE,
             order_index=TRUE,smoothing=TRUE,cdf_intersection=TRUE)
    expect_equal(y$population$rows,r$population$rows)
    expect_equal(y$population$weights,r$population$weights)
    expect_identical(y$report$aft$table,r$report$aft$table)
    expect_equal(y$order_index$table$index,mic_order_index(r)$table$index)
    expect_equal(y$scale_sensitivity$status,"ok")
    expect_equal(y$scale_sensitivity$table$ratio[1],r$report$aft$table$ratio[1])
    expect_equal(nrow(y$prediction$summary),12)
    expect_equal(nrow(y$prediction$smoothing$summary),4)
    expect_equal(nrow(y$prediction$fold_diagnostics),6)
    expect_output(print(y),"each group has a spread of its own")
    f <- tempfile(fileext=".pdf")
    grDevices::pdf(f)
    on.exit({grDevices::dev.off();unlink(f)})
    expect_silent(plot(y,view="scales"))
})

test_that("import keeps numeric labels and reports collisions in printed values", {
    d <- data.frame(id=c(1,1+.Machine$double.eps,NA),panel="p",mic=1)
    x <- import_mic_table(d,list(p=c(1,2)),"mic","panel",by="id",default_unit="mg/L")
    expect_identical(x$data$id,d$id)
    expect_equal(nrow(x$summary),3)
    expect_equal(x$group_audit$missing,1)
    expect_true(x$group_audit$display_collision)
})

test_that("a non-binary jump is independent of identical strata of different sizes", {
    d <- data.frame(g=rep(0:1,each=4),s=rep(c(1,1,2,2),2),n=rep(c(4,6,6,9),2))
    d$bounds <- data.frame(left=rep(0:1,4),right=rep(1:2,4))
    p <- .4+c(-1,0,1)*2^-54
    for (standard in c("equal","pooled")) for (stratum in list(NULL,"s")) {
        z <- mic_distribution_contrast(d,"g",0,1,1,count="n",strata=stratum,
                                      standardize=standard,probs=p)
        expect_equal(z$quantiles$upper,rep(c(1,1,2),2))
    }
})
