rank_table <- function(lo,hi=lo,mass=rep(1/length(lo),length(lo))) {
    data.frame(lo=lo,hi=hi,mass=mass)
}

rank_extrema <- function(x) unlist(x[c("lower","upper","outer_lower","outer_upper")],
                                   use.names=FALSE)

test_that("ordinal distances keep both tails and charge for every crossed cut", {
    a <- rank_table(0)
    b <- rank_table(c(0,1),mass=c(.8,.2))
    c <- rank_table(c(0,3),mass=c(.8,.2))
    fail <- function(...) stop("unexpected optimization")
    ab <- geo_bounds(a,b,3,solver=fail)
    expect_equal(rank_extrema(ab),rep(.2,4))
    expect_identical(ab$upper_status,"identified")
    expect_equal(rank_extrema(geo_bounds(a,c,3)),rep(.6,4))
    expect_equal(rank_extrema(geo_bounds(c,c,3)),rep(0,4))
    expect_equal(rank_extrema(geo_bounds(rank_table(1),a,1)),rep(1,4))
    expect_equal(geo_bounds(a,c,3)$lower,
                 ab$lower+geo_bounds(b,c,3)$lower,tolerance=1e-10)
})

test_that("one common allocation can rule out both outer endpoints", {
    # Each cut separately can match, but half of A must stay at rank 1.
    a <- rank_table(c(0,1),c(2,1))
    b <- rank_table(c(0,2))
    z <- geo_bounds(a,b,2)
    expect_equal(rank_extrema(z),c(.5,1,0,1))
    expect_equal(rank_extrema(geo_bounds(b,a,2)),rank_extrema(z))
    expect_identical(z$lower_status,"sharp")
    expect_lte(z$diagnostics$duality_gap,1e-8)
    # Two individually maximal discrepancies would require all of A to
    # occupy different ranks simultaneously.
    wide <- rank_table(0,2)
    y <- geo_bounds(wide,rank_table(0:2,mass=c(.25,.5,.25)),2)
    expect_equal(rank_extrema(y),c(0,1,0,1.5))
    expect_identical(y$upper_status,"sharp")
    expect_length(y$witnesses$upper$increments,2L)
    # A mass of one may split, even when it came from one observation.
    g <- geo_bounds(wide,b,2)
    expect_equal(rank_extrema(g),c(0,1,0,1))
    expect_equal(g$witnesses$lower$a$mass,c(.5,.5))
    expect_equal(g$witnesses$lower$a$rank,c(0,2))
})

test_that("allocations preserve weighted interval masses after pooling", {
    a <- rank_table(c(2,0,1,0),c(3,2,1,2),c(.4,.1,.25,.25))
    b <- rank_table(c(0,1,2,3),c(0,3,3,3),c(.2,.3,.5,0))
    z <- geo_bounds(a,b,3)
    a0 <- rank_table(c(0,1,2),c(2,1,3),c(.35,.25,.4))
    expect_equal(rank_extrema(z),rank_extrema(geo_bounds(a0,b[3:1,],3)))
    cdf <- function(x) vapply(0:2,function(i) sum(x$mass[x$rank<=i]),numeric(1))
    for (name in c("lower","upper")) {
        w <- z$witnesses[[name]]
        for (x in list(w$a,w$b)) {
            expect_true(all(x$rank>=x$lo & x$rank<=x$hi & x$mass>0))
            expect_equal(sum(x$mass),1)
        }
        expect_equal(sum(abs(cdf(w$a)-cdf(w$b))),z[[name]],tolerance=1e-8)
        expect_equal(as.vector(rowsum(w$a$mass,w$a$lo)),a0$mass)
        expect_equal(as.vector(rowsum(w$b$mass,w$b$lo)),b$mass[1:3])
    }
    widened <- geo_bounds(rank_table(0,3),b,3)
    expect_lte(widened$lower,z$lower+1e-8)
    expect_gte(widened$upper,z$upper-1e-8)
})

test_that("no unattained numerical endpoint comes with a witness", {
    a <- rank_table(c(0,1),c(2,1))
    b <- rank_table(c(0,2))
    bad <- function(...) list(status=2L)
    expect_warning(x <- geo_bounds(a,b,2,solver=bad),"projected lower")
    expect_identical(x$lower_status,"outer")
    expect_null(x$witnesses$lower)
    expect_equal(x$lower,x$outer_lower)
    expect_identical(x$upper_status,"sharp")
    expect_match(x$diagnostics$lower_reason,"primal")
    fail_dual <- function(direction,...) {
        if (direction=="max") stop("no dual")
        lpSolve::lp(direction,...)
    }
    expect_warning(y <- geo_bounds(a,b,2,solver=fail_dual),"no dual")
    expect_identical(y$lower_status,"outer")
    expect_null(y$witnesses$lower)
    exact <- geo_bounds(rank_table(0,16),rank_table(c(0,8,16)),16)
    expect_identical(exact$upper_status,"sharp")
    expect_equal(exact$upper,8)
    outer <- geo_bounds(rank_table(0,17),rank_table(c(0,8,17)),17)
    expect_identical(outer$upper_status,"outer")
    expect_identical(outer$lower_status,"sharp")
    expect_null(outer$witnesses$upper)
    expect_match(outer$diagnostics$upper_reason,"16")
    expect_identical(geo_bounds(rank_table(0),rank_table(17),17)$upper_status,
                     "identified")
})

test_that("ordered quantile matching and batched potentials agree with the LP", {
    set.seed(417101)
    for (j in c(1L,3L,5L,7L)) {
        partition <- function(k) {
            cuts <- sort(sample.int(j,k))
            lo <- c(0L,cuts)
            hi <- c(cuts-1L,j)
            x <- matrix(stats::rexp(4L*length(lo)),4L)
            x[1L,1L] <- 0
            list(lo=lo,hi=hi,m=x/rowSums(x))
        }
        a <- partition(max(1L,j-2L))
        b <- partition(max(1L,j-1L))
        z <- geo_batch(a$m,b$m,a$lo,a$hi,b$lo,b$hi,j)
        for (i in seq_len(nrow(z))) {
            t <- geo_bounds(rank_table(a$lo,a$hi,a$m[i,]),
                            rank_table(b$lo,b$hi,b$m[i,]),j)
            expect_equal(as.numeric(z[i,]),rank_extrema(t),tolerance=1e-8)
        }
    }
})

test_that("the primary mixed-panel design has an independent population check", {
    p <- function(s) (stats::plogis((-2:4)/s)+stats::plogis((-2:4-.4)/s))/2
    a <- rank_table(c(0,5,6),c(4,5,7),diff(c(0,p(.8)[5:6],1)))
    b <- rank_table(0:7,mass=diff(c(0,p(1.4),1)))
    t <- geo_bounds(a,b,7)
    expect_equal(rank_extrema(t),c(.242399109442277,2.307700360806605,
                                   .242399109442277,2.708694806669816),tolerance=1e-10)
    expect_equal(t$lower,t$outer_lower,tolerance=1e-10)
    expect_gt(t$upper,sum(abs(p(.8)-p(1.4))))
})

test_that("invalid supports and masses fail before optimization", {
    a <- rank_table(1)
    expect_error(geo_bounds(a,a,0),"thresholds")
    expect_error(geo_bounds(rank_table(1.5),a,2),"rank")
    expect_error(geo_bounds(rank_table(2,1),a,2),"rank")
    expect_error(geo_bounds(rank_table(-1,1),a,2),"rank")
    expect_error(geo_bounds(a,rank_table(0,3),2),"rank")
    expect_error(geo_bounds(a,rank_table(0,mass=.8),2),"masses")
    expect_error(geo_bounds(a,rank_table(0:1,mass=c(-.5,1.5)),2),"masses")
    expect_error(geo_bounds(a,rank_table(1,mass=NA_real_),2),"masses")
    expect_error(geo_batch(matrix(c(.5,.5),1),matrix(1),0:1,1:2,0,0,2),"disjoint")
    expect_error(geo_batch(matrix(1),matrix(1),0,17,1,1,17),"16")
})
