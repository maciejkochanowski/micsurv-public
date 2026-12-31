test_that("the pinned NARMS snapshot reproduces the published FDA table 62a", {
    f <- system.file("extdata", "narms_ecoli_gentamicin_2014.csv", package="micsurv",
                     mustWork=TRUE)
    d <- read.csv(f, stringsAsFactors=FALSE)
    expect_equal(nrow(d), 10L)
    expect_equal(unique(d$plate), "CMV3AGNF")
    expect_equal(unique(d$species), "Escherichia coli")
    expect_equal(unique(d$antibiotic), "gentamicin")
    expect_equal(unique(d$year), 2014L)
    published <- list(GB=c(.5,42,54.6,2.4,.5), PC=c(1,31.7,57.1,8.3,2))
    for (product in names(published)) {
        rows <- d[d$product_code==product, ]
        rows <- rows[order(rows$MIC_mg_L), ]
        expect_equal(sum(rows$n), 205)
        expect_equal(rows$operator, c("<=", "=", "=", "=", ">"))
        expect_equal(rows$MIC_mg_L, c(.25,.5,1,2,16))
        expect_equal(round(100*rows$n/205,1), published[[product]])
    }
})

test_that("installed example reproduces the beta analysis offline", {
    result <- new.env(parent=globalenv())
    script <- system.file("examples","narms_analysis.R",package="micsurv",mustWork=TRUE)
    invisible(capture.output(sys.source(script,envir=result)))
    expect_equal(nrow(result$cohort), 10L)
    expect_equal(sum(result$cohort$n), 410L)
    expect_equal(result$sensitivity$n, rep(410L,3))
    expect_equal(result$effects$fold_change, 1.119927, tolerance=1e-5)
    expect_equal(result$quantiles$estimate, c(.534002,.900333,.598043,1.008307), tolerance=1e-5)
    expect_true(all(result$quantiles$conf.low < result$quantiles$estimate &
                    result$quantiles$estimate < result$quantiles$conf.high))
    expect_equal(result$diagnosis$quantiles$left, c(.5,.5,.5,1))
    expect_equal(result$diagnosis$quantiles$right, c(1,1,1,2))
    expect_true(all(result$diagnosis$summary$converged))
})
