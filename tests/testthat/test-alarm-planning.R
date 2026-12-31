alarm_example <- function(B,mc_series=0L) {
    d <- data.frame(arm=rep(c("a","b"),each=8),panel="p",
        mic=rep(c("<=0.25","0.5","1","2","4","8","16",">16"),2),
        n=c(1,6,35,8,8,35,6,1,1,6,8,35,35,8,6,1))
    z <- import_mic_table(d,list(p=2^(-2:4)),"mic","panel",default_unit="mg/L",count="n")
    mic_review(z,bounds~arm,data.frame(arm=c("a","b")),"Example","Drug",
        single_pair=TRUE,B=B,conf.level=.999,seed=151L,mc_series=mc_series)
}

test_that("the bootstrap threshold is attainable before the ratio is advised",{
    x <- alarm_example(99L)
    expect_true(panel_alarm_eligible(x$report$aft))
    expect_equal(x$warning$resolution,.01)
    expect_false(x$warning$reachable)
    expect_true(is.na(x$warning$alert))
    expect_true(is.na(x$advice$warning))
    expect_false(x$advice$status=="conditional_ratio")
    expect_output(print(x$warning),"unreachable")
    expect_true(panel_budget(999L,.001)$reachable)
    y <- alarm_example(999L)
    expect_true(y$warning$reachable)
    expect_equal(y$warning$resolution,.001)
    z <- alarm_example(9999L)
    expect_equal(z$warning$p.warning,.0003)
    expect_true(z$warning$alert)
    expect_true(z$advice$warning)
    expect_false(z$advice$status=="conditional_ratio")
    disabled <- alarm_example(0L)
    expect_null(disabled$warning)
    expect_match(disabled$unavailable$warning,"disabled")
    expect_equal(x$result,disabled$result)
    expect_true(is.na(panel_budget(0L,.05)$reachable))
    # A numerical error in a required check cannot count as a clean check.
    failed <- review_advice(x$report,x$comparability,x$resolution,x$audit,
                            NULL,.001,required=TRUE)
    expect_false(failed$status=="conditional_ratio")
    expect_true(any(grepl("failed",failed$notes)))
})

test_that("uncertainty over full bootstrap series preserves the primary draw",{
    r <- alarm_example(0L)$report$aft
    set.seed(192)
    old <- .Random.seed
    x <- mic_panel_bootstrap(r,99,seed=62L,alpha=.05,mc_series=4L)
    expect_identical(old,.Random.seed)
    expect_equal(x$p.warning,mic_panel_bootstrap(r,99,seed=62L)$p.warning)
    p <- vapply(63:66,function(s) mic_panel_bootstrap(r,99,seed=s)$p.warning,numeric(1))
    expect_equal(x$mc$p.values,p)
    expect_equal(x$mc$alarms,sum(p<=.05))
    expect_equal(x$mc$failed,0)
    expect_equal(c(x$mc$low,x$mc$high),as.numeric(binom.test(sum(p<=.05),4)$conf.int))
    expect_null(mic_panel_bootstrap(r,99,seed=151,alpha=.001,mc_series=3L)$mc)
    expect_error(mic_panel_bootstrap(r,alpha=1),"alpha")
    expect_error(mic_panel_bootstrap(r,mc_series=-1),"mc_series")
})

test_that("fixed-total allocation searches both neighbours and flags poor information",{
    g <- list(2^(0:4),2^(-3:3))
    st <- data.frame(location_ref=c(1,-5000),location_cmp=.5,scale_ref=c(.7,.8),scale_cmp=1.2)
    x <- mic_panel_power(g,c(0,.5),c(.8,1.2),75,scenarios=st,
        B=99,studies=3,seed=15,check_null=TRUE)
    a <- x$fixed_total
    expect_equal(a$n_reference+a$n_comparison,rep(150,3))
    i <- 2:148
    j <- x$information$information
    expect_equal(a$n_reference[3],i[which.min(1/(i*j[1])+1/((150-i)*j[2]))])
    expect_equal(a$n_reference[3],88)
    expect_equal(x$sensitivity[[1]]$result$seed,13)
    expect_equal(x$sensitivity[[1]]$result$control_seed,12)
    expect_identical(x$sensitivity[[2]]$status,"unresolved")
    expect_match(x$sensitivity[[2]]$reason,"information")
    expect_error(mic_panel_power(g,c(0,.5),c(.8,1.2),75,scenarios=st[1]),"location_ref")
})

test_that("power and control must both be resolved with no missing studies",{
    alt <- data.frame(low=.9,high=.99,failed=0)
    ctrl <- data.frame(low=.01,high=.04,failed=0)
    d <- panel_assessment(alt,ctrl,c(.8,.9),.05)
    expect_identical(d$confirmed,c(TRUE,FALSE))
    expect_identical(d$status,c("confirmed","inconclusive"))
    expect_false(panel_assessment(alt,ctrl,.8,.04)$confirmed)
    expect_true(is.na(panel_assessment(alt,NULL,.8,.05)$confirmed))
    expect_equal(panel_assessment(alt,ctrl,.7,.005)$status,"outside_limits")
    ctrl$failed <- 1
    expect_equal(panel_assessment(alt,ctrl,.7,.05)$status,"fit_failure")
    v <- panel_rates(rbind(joint=c(.01,NA,.6)),.05)
    expect_true(is.na(v$rate))
    expect_equal(v$failed,1)
    expect_equal(v$low,binom.test(1,3)$conf.int[1])
    expect_equal(v$high,binom.test(2,3)$conf.int[2])
})
