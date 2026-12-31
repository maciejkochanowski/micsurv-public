test_that("integrated report exposes a single audited cohort, adaptive results and aligned AFT", {
    d <- expand.grid(group=c("A","B"),country=c("X","Y"),age=1:4,k=1:5,
                     stringsAsFactors=FALSE)
    d$mic <- as.character(2^(d$k-3+(d$group=="B")))
    d$plate <- "P"
    a <- import_mic_table(d,list(P=2^(-3:4)),"mic","plate",default_unit="mg/L")
    z <- mic_distribution_report(a,bounds~group+country+age,
        data.frame(group=c("A","B"),country="X",age=2),"E","G",single_pair=TRUE,
        adjustment="overlap",inference="adaptive")
    expect_equal(z$distribution$n,nrow(d))
    expect_equal(z$distribution$source_rows,z$analysis_data$.mic_row)
    expect_equal(z$aft_status,"ok")
    expect_equal(z$aft_marginal$ratio,c(2,2),tolerance=1e-5)
    expect_true(all(is.finite(z$aft_marginal$ratio_ci_lower)))
    expect_true(all(is.finite(z$aft_marginal$ratio_ci_upper)))
    expect_equal(nrow(z$distribution$population_ratios),2)
    expect_s3_class(summary(z),"summary.mic_distribution_report")
})
