prediction_fixture <- function(origin=0,unit=1,expand=FALSE,counts=NULL,alternate=FALSE) {
    if (is.null(counts)) counts <- rep(c(40,20,20,20,10,20,35,35),2)
    d <- data.frame(arm=rep(c("a","b"),each=8),
        year=origin+unit*rep(rep(0:1,each=4),2),lab=rep(rep(c("x","y"),each=4),2),
        mic=rep(c("<=1","2","4",">4"),4),panel="P",n=counts)
    if (alternate) d$panel[d$lab=="y"] <- "Q"
    if (expand) {
        d <- d[rep(seq_len(nrow(d)),d$n),]
        d$n <- NULL
    }
    import_mic_table(d,list(P=c(1,2,4),Q=c(1,2,4)),"mic","panel",
                     default_unit="mg/L",count=if (!expand) "n")
}

prediction_fixture_report <- function(origin=0,unit=1,expand=FALSE,counts=NULL,
                                      formula=bounds~arm+year,alternate=FALSE) {
    mic_distribution_report(prediction_fixture(origin,unit,expand,counts,alternate),formula,
        data.frame(arm=c("a","b"),year=origin),"E","G",single_pair=TRUE,aft=FALSE)
}

test_that("PO and PO-G use frequency-weighted training scales and preserve coding equivalence",{
    run <- function(...) mic_prediction_check(prediction_fixture_report(...),
                                              folds=5L,repeats=1L,smoothing=TRUE)
    a <- run()
    pick <- function(tab,field) tab[tab$model %in% c("PO","PO-G"),field]
    for (x in list(run(2010),run(2010,12,TRUE))) {
        expect_identical(x$splits,a$splits)
        expect_equal(nrow(x$summary),12L)
        expect_equal(nrow(x$fold_diagnostics),12L)
        expect_true(all(x$fold_diagnostics$status=="ok"))
        expect_true(all(x$fold_diagnostics$rank==3))
        expect_true(all(x$fold_diagnostics$gradient<1e-3))
        for (key in c("calibration","held_out"))
            expect_lt(max(abs(pick(x[[key]],"predicted")-pick(a[[key]],"predicted"))),1e-6)
        expect_lt(max(abs(pick(x$summary,"brier")-pick(a$summary,"brier"))),1e-6)
    }
    expect_equal(a$scaling$column,rep("year",6L))
    expect_equal(a$scaling$center,rep(.5,6L))
    expect_equal(a$scaling$scale,rep(.5,6L))
    expect_equal(a$summary$brier[a$summary$model=="PO" & a$summary$target=="native"],
                 .1991141,tolerance=1e-6)
    # Adding observations only to the first held-out fold changes the
    # full-data fit. Its training-only scales, predictions and tuning stay put.
    n <- a$categories$count
    s <- a$splits
    n[1] <- n[1]+50
    s[1,1] <- s[1,1]+50
    b <- mic_prediction_check(prediction_fixture_report(counts=n),5L,1L,splits=s,smoothing=TRUE)
    first <- function(d) d[d$fold==1,,drop=FALSE]
    expect_false(isTRUE(all.equal(a$scaling,b$scaling)))
    expect_equal(first(a$scaling),first(b$scaling))
    expect_equal(first(a$smoothing$weights),first(b$smoothing$weights))
    expect_equal(first(a$smoothing$held_out)$predicted,first(b$smoothing$held_out)$predicted)
    expect_equal(pick(first(a$held_out),"predicted"),pick(first(b$held_out),"predicted"))
})

test_that("prediction rejects unsupported formulas through every report path",{
    obj <- prediction_fixture(counts=c(40,20,20,20,10,20,35,35,10,20,35,35,40,20,20,20))
    review <- function(f,extended=FALSE) mic_review(obj,f,data.frame(arm=c("a","b"),lab="x"),
        "E","G",single_pair=TRUE,B=0L,extended=extended,cv_folds=2L,cv_repeats=1L)
    check <- function(r) mic_prediction_check(r,2L,1L)
    a <- review(bounds~arm+lab)
    b <- review(bounds~arm*lab)
    expect_equal(a$report$aft$table$ratio,1,tolerance=.001)
    expect_equal(b$report$aft$table$ratio,2.118463,tolerance=.001)
    expect_equal(nrow(check(a)$summary),12L)
    expect_equal(nrow(check(a$report$aft)$summary),12L)
    for (v in list(b,b$report,b$report$aft,unserialize(serialize(b,NULL))))
        expect_error(check(v),"additive")
    expect_match(review(bounds~arm*lab,TRUE)$unavailable$prediction,"additive")
    expect_equal(nrow(review(bounds~arm+lab,TRUE)$prediction$summary),12L)
    for (f in list(bounds~arm*year,bounds~arm+I(year+1),bounds~arm+offset(year),
                   bounds~0+arm+year))
        expect_error(check(prediction_fixture_report(formula=f)),"additive")
    legacy <- b$report
    legacy$design[c("terms","xlevels","contrasts")] <- NULL
    expect_error(check(legacy),"additive")
    legacy$aft$analysis_data$.mic_row[1] <- 999L
    expect_error(check(legacy),"Recreate")
    legacy <- a$report
    legacy$design[c("terms","xlevels","contrasts")] <- NULL
    expect_equal(check(legacy)$summary,check(a)$summary)
    legacy$aft <- NULL
    expect_error(check(legacy),"Recreate")
    old <- options(contrasts=c("contr.sum","contr.poly"))
    on.exit(options(old),add=TRUE)
    expect_equal(unname(prediction_design_data(a)$design[,2]),rep(rep(0:1,each=4),2))
})

test_that("ordinal diagnostics distinguish boundary and nonidentifiable designs",{
    d <- prediction_fixture_report(counts=rep(c(20,0,0,15),4))
    x <- mic_prediction_check(d,2L,1L)
    expect_true(any(x$fold_diagnostics$boundary))
    expect_true(any(x$fold_diagnostics$status=="boundary"))
    d$analysis_data$year <- 2010
    expect_error(mic_prediction_check(d,2L,1L),"constant")
    d <- prediction_fixture_report()
    z <- prediction_design_data(d)
    n <- z$keys$count
    n[z$design[,2]==1] <- 0
    expect_error(ordinal_training(z,n,list()),"variance")
})

test_that("optional training-cell smoothing is separate and needs independent matched profiles",{
    r <- prediction_fixture_report()
    basic <- mic_prediction_check(r,2L,1L)
    p <- mic_prediction_check(r,2L,1L,smoothing=TRUE)
    expect_null(basic$smoothing)
    expect_identical(basic$summary,p$summary)
    expect_identical(basic$splits,p$splits)
    expect_equal(nrow(p$smoothing$summary),4L)
    expect_true(all(p$smoothing$weights$lambda>=0 & p$smoothing$weights$lambda<=1))
    fixed <- subset(p$smoothing$weights,model=="shrink10")
    expect_equal(fixed$lambda,10/ifelse(fixed$fold==0,110,60))
    expect_error(mic_prediction_check(r,2L,1L,smoothing=1),"TRUE or FALSE")
    r$design$cluster <- ".mic_row"
    clustered <- mic_prediction_check(r,2L,1L,smoothing=TRUE)
    expect_match(clustered$smoothing$unavailable,"cluster")
    r <- prediction_fixture_report(alternate=TRUE)
    unmatched <- mic_prediction_check(r,2L,1L,smoothing=TRUE)
    expect_match(unmatched$smoothing$unavailable,"same panel")
    expect_equal(nrow(unmatched$summary),12L)
    expect_error(prediction_smooth_counts(c(1,2),c(1,3),c(1,1),c(1,1),TRUE),
                 "two training records")
})

test_that("analytical inner LOO matches deletion of individual records on unequal grids",{
    y <- list(c(1,1,1,2,3),c(1,2,3,3),c(1,2,3,4,4,4),c(1,2,2,3,4))
    alt <- c(2,1,4,3)
    grids <- list(1:2,1:2,1:3,1:3)
    bins <- lapply(1:4,function(i) outer(y[[i]],grids[[i]],"<="))
    k <- lengths(grids)
    n <- rep(lengths(y),k)
    le <- unlist(lapply(bins,colSums))
    pool <- c(1:2,1:2,3:5,3:5)
    score <- function(lambda) sum(vapply(1:4,function(i) {
        target <- colMeans(bins[[alt[i]]])
        sum(vapply(seq_along(y[[i]]),function(j) {
            own <- colMeans(bins[[i]][-j,,drop=FALSE])
            mean((bins[[i]][j,]-((1-lambda)*own+lambda*target))^2)
        },numeric(1)))
    },numeric(1)))
    a <- prediction_smooth_counts(le,n,pool,rep(k,k),TRUE)
    opt <- optimize(score,c(0,1),tol=1e-10)
    expect_equal(score(a$lambda),opt$objective,tolerance=1e-8)
    expect_true(all(a$cdf>=0 & a$cdf<=1))
})
