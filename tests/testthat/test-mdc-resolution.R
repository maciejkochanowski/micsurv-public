test_that("a centred stake contracts at the root sum of squared range scale", {
    for(n in c(40,1250,2500,1e5)) {
        w <- c(1/n,0)
        b <- mdc_e_terms(c(0,0),w,rev(w),rep(n,2))$bets
        expect_length(b,35)
        expect_equal(b[15L],min(.04*n,2/sqrt(2/n)))
    }
    # Shared IDs have both masses; heterogeneity and replication enter V.
    a <- c(.3,.7)/5000
    z <- c(.6,.4)/5000
    v <- sum(5000*(a+z)^2)
    expect_equal(mdc_e_terms(c(0,0),a,z,c(5000,5000))$bets[15L],2/sqrt(v))
})

test_that("the adaptive test resolves a small effect with sufficiently many independent units", {
    d <- data.frame(g=c(0,0,1,1),n=c(5000000,5000000,5050000,4950000))
    d$bounds <- data.frame(left=c(1,0,1,0),right=c(2,1,2,1))
    run <- function(d,ref=0,cmp=1,...) mic_distribution_contrast(d,"g",ref,cmp,1,
        inference="adaptive",population_quantiles=FALSE,...)
    a <- run(d,count="n")
    b <- run(d,1,0,count="n")
    expect_gt(a$table$ci_lower,0)
    expect_equal(a$table$ci_upper,-b$table$ci_lower,tolerance=1e-10)
    expect_lt(a$table$ci_upper-a$table$ci_lower,.004)
    d$n <- c(1000,1000,1010,990)
    x <- run(d,count="n")
    y <- run(d[rep(1:4,d$n),])
    expect_equal(x$table,y$table,tolerance=1e-10)
})
