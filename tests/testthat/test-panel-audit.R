test_panel_report <- function(cluster=FALSE, expanded=FALSE, reverse=FALSE) {
    d <- data.frame(arm=rep(c("a","b"),each=4),
        reading=c("<=1","2","4",">4","<=0.5","1","2",">2"),
        panel=rep(c("A","B"),each=4), n=c(40,20,20,20,10,20,35,35),
        site=rep(letters[1:4],2))
    if (expanded) {
        d <- d[rep(seq_len(nrow(d)), d$n),]
        d$n <- NULL
    }
    x <- import_mic_table(d,list(A=c(1,2,4),B=c(.5,1,2)),
        "reading","panel",default_unit="mg/L",count=if (!expanded) "n")
    arms <- if (reverse) c("b","a") else c("a","b")
    mic_contrast_report(x,bounds~arm,data.frame(arm=arms),"Example","Drug",
        cluster=if(cluster) "site",uncertainty="model",single_pair=TRUE)
}

test_that("common grid is the outward projection of both panels", {
    r <- test_panel_report()
    c <- mic_common_grid(r)
    expect_equal(c$grid,c(1,2))
    expect_equal(c$widened,70)
    expect_equal(c$audit$shared_left,c(0,1,2,2,0,0,1,2))
    expect_equal(c$audit$shared_right,c(1,2,Inf,Inf,1,1,2,Inf))
    expect_identical(c$data$.mic_row,r$analysis_rows)
    expect_true(all(c$audit$shared_left<=c$audit$left &
                    c$audit$shared_right>=c$audit$right))
    expect_equal(nobs(fit_micsurv(bounds~arm,c$data,count=n)),200)
    expect_null(c$data$reading)
    r$design$panels$B <- c(.25,.5)
    expect_error(mic_common_grid(r),"No shared")
    expect_error(mic_common_grid(list()),"0.4.10")
})

test_that("frequency rows and expanded independent rows agree", {
    r <- test_panel_report()
    full <- test_panel_report(expanded=TRUE)
    a <- mic_panel_audit(r)
    b <- mic_panel_audit(full)
    expect_equal(a$summary,b$summary,tolerance=1e-6)
    expect_equal(a$wells$certain,c(40,60,80,10,30,65))
    expect_equal(a$wells$lower[1],stats::binom.test(40,100,conf.level=1-.05/6)$conf.int[1])
    expect_equal(a$wells$upper[1],stats::binom.test(40,100,conf.level=1-.05/6)$conf.int[2])
    s <- mic_shift_bounds(r)
    expect_equal(s$pairs,mic_shift_bounds(full)$pairs,tolerance=1e-12)
    expect_equal(s$margin,sqrt(.01*log(360)))
    expect_equal(s$shared$lower,c(.1,-.05))
    expect_equal(s$shared$upper,s$shared$lower)
    expect_equal(s$units,200)
    expect_equal(as.numeric(tapply(s$weights$weight,s$weights$arm,sum)),c(1,1))
    expect_output(print(a),"does not show that one of them is right")
    expect_output(print(s),"changed by one factor")
    expect_error(mic_panel_audit(r,1),"conf.level")
})

test_that("cluster mass is accumulated before squaring, including shared IDs", {
    r <- test_panel_report(cluster=TRUE)
    expect_error(mic_panel_audit(r),"independent")
    s <- mic_shift_bounds(r)
    expect_equal(s$units,4)
    expect_equal(s$margin,sqrt(sum(c(.5,.4,.55,.55)^2)*log(360)/2))
    expect_true(all(s$pairs$conf.low == -1 & s$pairs$conf.high == 1))
})

test_that("reversal inverts the open set and negates equal-well effects", {
    u <- mic_shift_bounds(test_panel_report())
    v <- mic_shift_bounds(test_panel_report(reverse=TRUE))
    expect_equal(u$shared$conf.low,-v$shared$conf.high)
    expect_equal(c(v$lower,v$upper),1/c(u$upper,u$lower))
    r <- test_panel_report()
    r$design$predictors <- c("arm","panel")
    expect_error(mic_shift_bounds(r),"every adjustment stratum")
    r$design$different <- character()
    expect_error(mic_shift_bounds(r),"one group")
})

test_that("a binding difference at a ratio boundary gives an open set", {
    p <- shift_projection(c(1,2),c(1,2),matrix(c(.5,.8,-.4,.1),2),
                          matrix(c(.5,.8,-.4,.1),2),.001,.95)
    expect_equal(c(p$lower,p$upper),c(1,2))
    expect_equal(sum(p$pairs$binding),3) # two wells bind the same lower edge
    x <- shift_projection(c(1,2),c(1,2),matrix(c(.5,.8,-.4,-.5),2),
                          matrix(c(.5,.8,-.4,-.5),2),.001,.95)
    expect_true(x$empty)
    # Completely unknown cells cannot imply a direction.
    x <- shift_projection(1,1,-1,1,.001,.95)
    expect_equal(c(x$lower,x$upper),c(0,Inf))
})

test_that("disjoint bounds rule out common-scale models with a dual certificate", {
    x <- cbind(one=1,arm=rep(0:1,each=5))
    w <- rep(2^(-2:2),2)
    y <- c(5,20,500,980,995,300,400,500,600,700)
    a <- panel_families(x,w,rep(1000,10),y,y,.95)
    expect_true(all(a$summary$status=="excluded"))
    expect_true(all(a$summary$slack_log2>0))
    expect_equal(a$summary$dual_log2,a$summary$slack_log2,tolerance=1e-7)
    for (proof in a$certificate) {
        expect_equal(sum(proof$weight),1,tolerance=1e-7)
        expect_true(sum(proof$scale_coef*proof$weight)> -1e-7)
    }
    allfree <- panel_families(x,w,rep(1000,10),rep(0,10),rep(1000,10),.95)
    expect_true(all(allfree$summary$status=="not_excluded"))
    expect_true(all(allfree$limits$lower==0 & allfree$limits$upper==1))
})

test_that("incomplete reporting can only weaken well constraints", {
    r <- test_panel_report()
    r$analysis_data$bounds$left[3] <- 0
    a <- mic_panel_audit(r)
    expect_equal(a$wells$certain[1],40)
    expect_equal(a$wells$possible[1],60)
    b <- mic_shift_bounds(r)
    expect_equal(b$shared$upper[1]-b$shared$lower[1],.2)
    r$analysis_data$.mic_row <- rev(r$analysis_rows)
    expect_error(mic_panel_audit(r),"inconsistent")
})

test_that("shared-well counts, orientation and simultaneous inference agree", {
    r <- test_panel_report()
    w <- mic_well_report(r)
    expect_equal(w$wells$above_ref,c(60,40))
    expect_equal(w$wells$above_cmp,c(70,35))
    expect_equal(w$wells$difference_pp,c(10,-5))
    expect_equal(w$wells$p_fisher[1],fisher.test(matrix(c(60,40,70,30),2L))$p.value)
    expect_equal(w$wells$p_holm,p.adjust(w$wells$p_fisher,"holm"))
    expect_equal(w$wells$low_pp[1],100*(binom.test(70,100,conf.level=.9875)$conf.int[1]-
                                        binom.test(60,100,conf.level=.9875)$conf.int[2]))
    expect_equal(w$wells,mic_well_report(test_panel_report(expanded=TRUE))$wells)
    direct <- mic_well_report(r,method="direct")$wells
    rev <- mic_well_report(test_panel_report(reverse=TRUE),method="direct")$wells
    expect_equal(rev$low_pp,-direct$high_pp)
    expect_equal(rev$high_pp,-direct$low_pp)
    expect_true(all(direct$low_pp<=direct$difference_pp & direct$high_pp>=direct$difference_pp))
    expect_output(print(w),"reference")
    expect_error(mic_well_report(test_panel_report(cluster=TRUE)),"independent")
    r$analysis_data$bounds$left[3] <- 1
    expect_error(mic_well_report(r),"one panel category")
    expect_error(mic_panel_bootstrap(r),"one panel category")
})

test_that("grouped bootstrap restores RNG, refits and handles changed panels", {
    r <- test_panel_report()
    set.seed(319)
    old <- .Random.seed
    b <- mic_panel_bootstrap(r,B=199,seed=19)
    expect_identical(.Random.seed,old)
    expect_equal(b$simulated,mic_panel_bootstrap(test_panel_report(expanded=TRUE),
                                               B=199,seed=19)$simulated)
    expect_equal(b$p.value,(1+sum(b$simulated>=b$deviance-1e-9))/200)
    expect_equal(b$cells$observed,c(40,20,20,20,10,20,35,35))
    expect_equal(sum(b$cells$expected),200)
    expect_output(print(b),"does not describe these MICs")
    expect_error(mic_panel_bootstrap(r,B=10),"at least")
    expect_error(mic_panel_bootstrap(r,seed=-1),"seed")
    expect_error(mic_panel_bootstrap(test_panel_report(cluster=TRUE)),"independent")
    r$design$predictors <- c("arm","other")
    expect_error(mic_panel_bootstrap(r),"unadjusted")
})

test_that("batched grouped Newton estimates agree with direct likelihood fits", {
    set.seed(219)
    grid <- list(c(.25,.5,2,8),c(.5,1,2))
    counts <- lapply(grid,function(g) t(rmultinom(15,100,diff(c(0,plogis(log2(g)),1)))))
    fit <- grouped_logistic(counts,grid)
    for (i in seq_len(15L)) {
        prob <- function(theta,j)
            diff(c(0,plogis(theta[j]+exp(theta[3])*log2(grid[[j]])),1))
        nll <- function(theta) -sum(vapply(1:2,function(j)
            sum((counts[[j]][i,]+.01)*log(prob(theta,j))),numeric(1)))
        ref <- optim(c(0,0,0),nll,method="BFGS",control=list(reltol=1e-13,ndeps=rep(1e-5,3)))
        expect_equal(ref$convergence,0L)
        for (j in 1:2) expect_equal(fit$prob[[j]][i,],prob(ref$par,j),tolerance=1e-5)
    }
})

test_that("a focused spread check uses the same draws and accounts for both tests", {
    b <- mic_panel_bootstrap(test_panel_report(),199,seed=985)
    expect_equal(b$p.spread,(1+sum(b$simulated.spread>=b$spread-1e-9))/200)
    expect_equal(b$p.combined,min(1,2*b$p.value,2*b$p.spread))
    rb <- mic_panel_bootstrap(test_panel_report(reverse=TRUE),199,seed=985)
    expect_equal(rb$spread,b$spread,tolerance=1e-7)
    a <- list(c(5,70),c(21,34,10,7,3))
    fit <- panel_resample(a,list(1,2^(-1:2)),99)
    expect_true(is.na(fit$p.combined) && is.na(fit$p.spread))
    expect_true(is.finite(fit$p.value))
    # Equal counts and identical grids imply a zero contrast of slopes.
    x <- list(matrix(c(5,55,9,6),nrow=1L))
    expect_lt(grouped_logistic(c(x,x),list(c(1,2,4),c(1,2,4)))$spread,1e-12)
})

test_that("joint warning counts inclusive paired ranks even in the presence of ties", {
    brute <- function(z) vapply(z,function(a) sum(z>=a-1e-9),numeric(1))
    d <- c(4,4+1e-10,2,2,6,6,5)
    s <- c(6,5,4,4,3,8,7)
    key <- pmin(2*brute(d),brute(s))
    expect_equal(panel_joint_rank(d,s),mean(key<=key[1L]))
    expect_equal(panel_joint_rank(d,rep(3,7)),1)
    expect_true(is.na(panel_joint_rank(d,rep(NA_real_,7))))
    expect_error(panel_joint_rank(d,c(1,NA)),"incomplete")
    b <- mic_panel_bootstrap(test_panel_report(),199,seed=100)
    z <- pmin(2*brute(c(b$deviance,b$simulated)),brute(c(b$spread,b$simulated.spread)))
    expect_equal(b$p.joint,mean(z<=z[1]))
    expect_equal(b$p.combined,min(1,2*b$p.value,2*b$p.spread))
    expect_true(b$p.joint>=1/200)
})

test_that("expected information agrees with numerical derivatives and falls after coarsening", {
    g <- list(2^(0:4),2^(-3:3))
    info <- mic_panel_information(g,c(0,.5),c(.8,1.2))
    expect_equal(info$first_fraction[1],.5)
    check <- function(grid,loc,scale) {
        f <- function(mu,tau) diff(c(0,plogis((log2(grid)-mu)/exp(tau)),1))
        tau <- log(scale)
        h <- 1e-5
        a <- (f(loc+h,tau)-f(loc-h,tau))/(2*h)
        b <- (f(loc,tau+h)-f(loc,tau-h))/(2*h)
        I <- crossprod(cbind(a,b)/sqrt(f(loc,tau)))
        I[2,2]-I[1,2]^2/I[1,1]
    }
    expect_equal(info$information,c(check(g[[1]],0,.8),check(g[[2]],.5,1.2)),tolerance=1e-7)
    expect_equal(info$information,mic_panel_information(lapply(g,"*",8),c(3,3.5),c(.8,1.2))$information)
    shared <- mic_panel_information(rep(list(2^(0:3)),2),c(0,.5),c(.8,1.2))
    expect_true(all(shared$information < info$information))
    expect_error(mic_panel_information(list(1,c(1,2)),0:1,c(1,1)),"two wells")
    expect_error(mic_panel_information(g,0:1,c(1,0)),"positive")
    expect_error(mic_panel_information(g,c(-5000,.5),c(.8,1.2)),"information")
    expect_error(mic_panel_information(list(c(2,1),c(1,2)),0:1,c(1,1)),"Invalid panel")
})

test_that("power plans distinguish the spread approximation and joint simulation", {
    g <- list(2^(0:4),2^(-3:3))
    plan <- function(...) mic_panel_power(g,c(0,.5),c(.8,1.2),...)
    x <- plan(n=75)
    expect_equal(x$balanced$spread_n,c(120,161))
    expect_equal(x$balanced$joint_candidate_n,c(135,180))
    expect_equal(x$approx_spread,.601,tolerance=.001)
    expect_true(plan(n=c(120,150))$approx_spread>.80)
    expect_null(x$simulation)
    set.seed(815)
    old <- .Random.seed
    sim <- plan(n=75,studies=4,B=99,seed=431)
    expect_identical(old,.Random.seed)
    expect_equal(sim$simulation$rate,unname(colMeans(sim$trials<=.05)))
    expect_equal(sim$trials,plan(n=75,studies=4,B=99,seed=431)$trials)
    expect_output(print(sim),"joint candidates")
    same <- mic_panel_power(g,c(0,.5),c(.8,.8),n=75)
    expect_equal(same$approx_spread,.05)
    expect_true(all(is.infinite(same$balanced$spread_n)))
    expect_output(print(same),"no difference in\\s+spread")
    expect_false(any(grepl("false alarm|Inf",capture.output(print(same)))))
    expect_error(plan(n=1),"sample sizes")
    expect_error(plan(n=75,alpha=.05,target=.01),"target")
    expect_error(plan(n=75,studies=3,B=99,alpha=.001),"Increase B")
})

test_that("a new two-group report prints just the joint warning", {
    b <- mic_panel_bootstrap(test_panel_report(),199,seed=65)
    msg <- gsub("\\s+"," ",paste(capture.output(print(b)),collapse=" "))
    expect_length(gregexpr("p = ",msg,fixed=TRUE)[[1L]],1L)
    expect_match(msg,"^The model with one shift between the groups does not describe these MICs")
    expect_match(msg,paste0("(p = ",format(b$p.joint,digits=4),", limit 0.05)"),fixed=TRUE)
    b$p.joint <- NA_real_
    expect_match(gsub("\\s+"," ",paste(capture.output(print(b)),collapse=" ")),
                 paste0("^Only the shape of the MIC distributions could be checked, not their spread: p = ",
                        format(b$p.value,digits=4)))
})
