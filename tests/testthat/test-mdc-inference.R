test_that("centered e-values obey the null bound with heterogeneous Bernoulli units", {
    d <- expand.grid(a=0:1,b=0:1,c=0:1)
    p <- c(.07,.55,.81)
    prob <- apply(d,1,function(y) prod(ifelse(y==1,p,1-p)))
    A <- c(.6,.4,0)
    C <- c(0,.3,.7)
    # Shared unit b contributes to both sides; outcomes can be dependent inside it.
    score <- sweep(as.matrix(d),2,C-A,"*")
    delta <- sum((C-A)*p)
    ev <- apply(score,1,function(y) exp(mdc_log_evalue(y,A,C,rep(1,3),delta)))
    expect_lte(sum(prob*ev),1+1e-12)
    # A single-arm mean has nonzero centering total; the correction is essential.
    single <- sweep(as.matrix(d),2,C,"*")
    ev <- apply(single,1,function(y) exp(mdc_log_evalue(y,rep(0,3),C,rep(1,3),sum(C*p))))
    expect_lte(sum(prob*ev),1+1e-12)
})

test_that("adaptive contrasts preserve orientation, compressed counts and the confidence budget", {
    d <- data.frame(g=c("A","A","B","B"),n=c(180,20,140,60))
    d$bounds <- data.frame(left=c(0,2,0,2),right=c(1,4,1,4))
    run <- function(d,ref="A",cmp="B",...) mic_distribution_contrast(d,"g",ref,cmp,
        thresholds=c(1,2,4),inference="adaptive",population_quantiles=TRUE,...)
    a <- run(d,count="n")
    b <- run(d[rep(seq_len(nrow(d)),d$n),])
    rev <- run(d,"B","A",count="n")
    expect_equal(a$table,b$table,tolerance=1e-9)
    expect_equal(rev$table$ci_lower,-a$table$ci_upper,tolerance=1e-9)
    expect_equal(rev$table$ci_upper,-a$table$ci_lower,tolerance=1e-9)
    expect_equal(sum(a$confidence_budget$contrast)+sum(a$confidence_budget$group),.05)
    expect_true(all(a$table$ci_lower<=a$table$delta_lower))
    expect_true(all(a$table$ci_upper>=a$table$delta_upper))
    expect_error(run(d,count="n",threshold_weights=c(0,1,1)),"threshold")
})

test_that("adaptive inference remains finite at all-success and zero-success boundaries", {
    d <- data.frame(g=c("A","B"),n=c(100,100))
    d$bounds <- data.frame(left=c(0,8),right=c(1,Inf))
    z <- mic_distribution_contrast(d,"g","A","B",c(1,8),count="n",inference="adaptive")
    expect_true(all(is.finite(z$table$ci_lower)))
    expect_true(all(z$table$ci_lower>0))
    expect_true(all(z$table$ci_upper<=1))
    expect_true(all(z$table$ci_lower<=z$table$ci_upper))
})
