test_that("population quantile bands invert CDF bounds with correct endpoints", {
    tab <- data.frame(threshold=c(1,2,4,8),cdf_lower=c(.1,.45,.6,.7),
                      cdf_upper=c(.2,.6,.8,.85))
    q <- mdc_invert_cdf(tab,c(.5,.9))
    expect_equal(q$lower,c(1,8))
    expect_equal(q$upper,c(4,Inf))
    tab$cdf_upper <- c(.5,.65,.9,1)
    q <- mdc_invert_cdf(tab,.5)
    expect_equal(q$lower,0)
    expect_equal(q$upper,4)
})

test_that("population quantiles are separated from sample identification and model predictions", {
    d <- data.frame(g=c("A","B"),n=c(500,500))
    d$bounds <- data.frame(left=c(1,8),right=c(2,Inf))
    z <- mic_distribution_contrast(d,"g","A","B",c(1,2,4,8),count="n",
        inference="adaptive",population_quantiles=TRUE)
    a <- subset(z$population_quantiles,group=="A")
    b <- subset(z$population_quantiles,group=="B")
    expect_equal(a$lower,c(1,1))
    expect_equal(a$upper,c(2,2))
    expect_equal(b$lower,c(8,8))
    expect_equal(b$upper,c(Inf,Inf))
    expect_equal(z$population_ratios$ratio_lower,c(4,4))
    expect_equal(z$population_ratios$ratio_upper,c(Inf,Inf))
    expect_true(all(diff(z$cdf$reference_cdf_lower)>=0))
    expect_true(all(diff(z$cdf$reference_cdf_upper)>=0))
})
