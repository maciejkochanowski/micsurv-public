review_input <- function(cluster=FALSE,same=FALSE) {
    d <- data.frame(arm=rep(c("a","b"),each=4),
        reading=rep(c("<=1","2","4",">4"),2),
        panel=if(same) "A" else rep(c("A","B"),each=4),
        n=c(40,20,20,20,10,20,35,35),site=rep(letters[1:4],2),
        laboratory=rep(c("L","M"),4),test_method="X")
    import_mic_table(d,list(A=c(1,2,4),B=c(1,2,4)),
        "reading","panel",default_unit="mg/L",count="n")
}

test_that("a reported well, panel version and fitted ratio answer separate questions",{
    z <- mic_review(review_input(),bounds~arm,data.frame(arm=c("a","b")),
        "E","G",single_pair=TRUE,B=99,seed=12)
    expect_false(z$comparability$estimable)
    expect_equal(z$comparability$components,2)
    expect_length(z$comparability$missing,0)
    expect_equal(z$resolution$widened,0)
    expect_equal(z$result$delta_lower,c(.30,.30,.15))
    expect_equal(z$result$raw_lower,z$result$delta_lower)
    expect_true(is.finite(z$warning$p.warning))
    expect_equal(sum(grepl("Simulated check whether",capture.output(print(z)))),1L)
    expect_match(z$advice$notes[1],"one of the recorded MICs")
    expect_error(mic_panel_comparability(z,c(1,2)),"including zero")
    expect_error(mic_resolution_report(z,conf.level=.99),"constructing")
    w <- mic_review(review_input(same=TRUE),bounds~arm,data.frame(arm=c("a","b")),
        "E","G",single_pair=TRUE,B=0,aft=FALSE)
    expect_true(w$comparability$estimable)
    expect_equal(w$comparability$components,1)
    expect_null(w$warning)
    expect_null(w$report$aft)
    expect_equal(z$result,w$result)
})

test_that("the contrast rank is checked even when two measurement factors are aliased",{
    d <- data.frame(group=c("a","b","b","c"),panel=c("A","A","B","B"))
    d$method <- d$panel
    expect_true(measurement_rank(d,c("a","c"))$estimable)
    d$lab <- c("i","ii","ii","ii")
    expect_false(measurement_rank(d,c("a","c"))$estimable)
    expect_false(measurement_rank(d,c("a","d"))$estimable)
    expect_equal(length(unique(panel_network(d$group,d$panel,rep(1,4))$component)),1)
})

test_that("farm weights change the target, preserve shared IDs and disable iid warnings",{
    x <- review_input()
    run <- function(w) mic_review(x,bounds~arm,data.frame(arm=c("a","b")),
        "E","G",single_pair=TRUE,cluster="site",weighting=w,omit="site",aft=FALSE)
    z <- run("cluster")
    u <- run("isolate")
    expect_equal(z$result$delta_lower,c(0,0,0))
    expect_equal(z$report$distribution$effective_units$comparison,4)
    expect_lt(u$report$distribution$effective_units$comparison,4)
    expect_equal(z$report$distribution$n_shared_clusters,4)
    expect_equal(nrow(z$omissions),12)
    expect_equal(z$omissions$lower_pp,rep(0,12))
    expect_null(z$audit)
    expect_null(z$warning)
    expect_error(mic_review(x,bounds~arm,data.frame(arm=c("a","b")),
        "E","G",single_pair=TRUE,weighting="cluster"),"cluster")
})

test_that("open bounds survive a disjoint panel and offset checks do not interpolate",{
    d <- data.frame(g=c("a","a","b","b"),v=c("<=1",">2","<=4",">8"),
        p=c("A","A","B","B"),n=c(30,10,10,30))
    x <- import_mic_table(d,list(A=c(1,2),B=c(4,8)),"v","p",default_unit="mg/L",count="n")
    z <- mic_review(x,bounds~g,data.frame(g=c("a","b")),"E","G",single_pair=TRUE,
                    inference="adaptive",aft=FALSE)
    expect_length(z$resolution$shared,0)
    expect_equal(z$resolution$uninformative,80)
    expect_equal(z$resolution$sample$reported,c("<= 1","> 2","> 8","> 8"))
    expect_true(any(!z$result$identified))
    expect_true(any(z$comparability$offsets$upper_pp>z$comparability$offsets$lower_pp))
    expect_equal(nrow(z$resolution$ratios),2)
})

test_that("different panels can reverse the contrast under a hypothetical offset",{
    d <- data.frame(g=rep(c("a","b"),each=3),v=rep(c("<=1","2",">2"),2),
                    p="P",n=c(60,15,25,30,65,5))
    x <- import_mic_table(d,list(P=c(1,2)),"v","p",default_unit="mg/L",count="n")
    z <- mic_review(x,bounds~g,data.frame(g=c("a","b")),"E","G",single_pair=TRUE,
                    aft=FALSE)
    o <- subset(z$comparability$offsets,reference==1)
    expect_equal(o$lower_pp[2:3],c(30,-35))
    expect_equal(o$min_abs_reversal,rep(1,3))
    expect_false(o$reversal[2])
    expect_true(o$reversal[3])
})

test_that("likelihood statistic respects the null and arm order",{
    a <- matrix(c(21,8,2,1),nrow=1)
    b <- matrix(c(5,7,9,13),nrow=1)
    grid <- list(c(1,2,4),c(1,2,4))
    expect_equal(grouped_logistic(list(a,a),grid,TRUE)$likelihood,0,tolerance=1e-8)
    l <- grouped_logistic(list(a,b),grid,TRUE)
    expect_equal(l$likelihood,grouped_logistic(list(b,a),grid,TRUE)$likelihood,tolerance=1e-8)
    expect_gt(l$likelihood,0)
    set.seed(102)
    w <- panel_resample(list(c(a),c(b)),grid,99,TRUE)
    expect_true(w$p.candidate>=.01 && w$p.candidate<=1)
})

test_that("unequal planning validates both study sizes, controls and reproducibility",{
    plan <- function(...) mic_panel_power(list(2^(0:4),2^(-3:3)),c(0,.5),c(.8,1.2),75,...)
    expect_equal(plan()$allocated$n_reference,plan()$balanced$joint_candidate_n)
    expect_error(plan(allocation=0),"positive")
    set.seed(93)
    old <- .Random.seed
    w <- plan(allocation=2,studies=4,seed=17,check_null=TRUE,B=99)
    expect_identical(.Random.seed,old)
    expect_equal(w$allocated$n_comparison,2*w$allocated$n_reference)
    expect_equal(w$control_trials,mic_panel_power(list(2^(0:4),2^(-3:3)),c(0,.5),c(.8,.8),
                 75,studies=4,seed=16,B=99)$trials)
    expect_false(any(w$assessment$confirmed))
    expect_true(all(is.na(plan(studies=2,B=99)$assessment$confirmed)))
})

test_that("a missing group stratum cannot disappear silently from a review",{
    d <- data.frame(arm=c("a","a","b","b","a"),site=c("X","X","X","X","Y"),
        reading=c("<=1",">2","<=1",">2",">2"),n=c(30,10,15,25,40),plate="P")
    x <- import_mic_table(d,list(P=c(1,2)),"reading","plate",default_unit="mg/L",count="n")
    run <- function(...) mic_review(x,bounds~arm+site,
        data.frame(arm=c("a","b"),site="X"),"E","G",single_pair=TRUE,aft=FALSE,...)
    expect_error(run(),"support")
    r <- run(support="overlap")
    expect_equal(r$report$distribution$n,80)
    expect_equal(r$report$distribution$n_excluded,40)
    expect_equal(r$result$delta_lower,c(.375,.375))
    expect_equal(r$result$raw_lower,r$result$delta_lower)
    expect_true(any(grepl("restricted",r$advice$notes)))
    expect_equal(sum(r$comparability$edges$n),80)
    expect_equal(sum(r$resolution$groups$n),80)
})
