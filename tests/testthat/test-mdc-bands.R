test_that("normal domination uses a conservative fixed fifth-moment bound", {
    eta <- c(.05/2,.05/16,.05/(9*140),1e-14)
    v <- .00311
    h <- sqrt(v/2*(-log(eta)))
    a <- pinelis_margin(v,eta)
    expect_true(all(a<=h+1e-15))
    expect_lt(a[3],h[3])
    expect_equal(a[4],h[4])
    expect_error(pinelis_margin(1,0),"tail")
    t <- (-64:112)/16
    # Compare against an independently integrated set of moments.
    marks <- seq(1,length(t),by=11)
    check <- vapply(t[marks],function(z) stats::integrate(
        function(y) y^5*stats::dnorm(y+z),0,Inf,rel.tol=1e-11,abs.tol=1e-24)$value,numeric(1))
    expect_true(all(abs(mdc_moment5[marks]/check-1)<1e-9))
})

test_that("count inversion protects independent nonidentical Bernoulli means", {
    # Test the entire attainable count range, including the endpoints.
    for (m in c(3,14,150,300)) {
        k <- 0:m
        a <- .025/42
        lo <- vapply(k,mdc_count_lower,numeric(1),m=m,alpha=a)
        expect_true(all(diff(lo)>=0))
        expect_equal(lo[1],0)
        expect_true(all(lo[-1] <= (k[-1]-1)/m))
        expect_lte(max(stats::pbinom(k[-1]-1,m,lo[-1],lower.tail=FALSE)),a+1e-12)
    }
    # The joint envelope is checked by exact enumeration on heterogeneous
    # success probabilities, with a different probability in every trial.
    p <- seq(.01,.53,length.out=12)
    y <- as.matrix(expand.grid(rep(list(0:1),length(p))))
    mass <- apply(y,1,function(z) prod(ifelse(z==1,p,1-p)))
    a <- .05
    L <- vapply(0:12,function(k)
        mdc_lower_bound(as.numeric(seq_len(12)<=k)/12,rep(0,12),rep(1/12,12),
                        rep(1,12),a,"count"),numeric(1))
    expect_lte(sum(mass[L[rowSums(y)+1]>mean(p)]),a)
})

test_that("count eligibility comes from the fixed design and preserves aggregation", {
    d <- data.frame(g=rep(0:1,each=4),s=rep(c("a","a","b","b"),2),
                    n=c(41,32,15,62,69,4,73,4),id=rep(letters[1:4],2))
    d$bounds <- data.frame(left=rep(c(0,1),4),right=rep(c(1,2),4))
    run <- function(d,ref=0,cmp=1,...) mic_distribution_contrast(d,"g",ref,cmp,c(1,2),
        strata="s",inference="count",cdf_intersection=TRUE,
        intervals=data.frame(left=1,right=2),...)
    x <- run(d,count="n")
    y <- run(d[rep(seq_len(nrow(d)),d$n),])
    rev <- run(d,1,0,count="n")
    expect_identical(x$inference_used,"count")
    expect_identical(y$inference_used,"count")
    expect_equal(x$table,y$table,tolerance=1e-12)
    expect_equal(x$intervals,y$intervals,tolerance=1e-12)
    expect_equal(x$table$ci_lower,-rev$table$ci_upper,tolerance=1e-11)
    expect_equal(x$intervals$ci_lower,-rev$intervals$ci_upper,tolerance=1e-11)
    expect_equal(x$intersection$status,"ok")
    expect_gt(x$intersection$tightened,0L)
    expect_identical(run(d,count="n",standardize="equal")$inference_used,"pinelis")
    z <- run(d,count="n",cluster="id")
    expect_identical(z$inference_used,"pinelis")
    expect_match(z$method,"unavailable")
    d$n[1] <- d$n[1]+1
    expect_identical(run(d,count="n")$inference_used,"pinelis")
    expect_error(run(d,count="n",population_quantiles=FALSE),"population_quantiles")
})

test_that("single family intersections retain direct limits when unavailable", {
    d <- data.frame(g=rep(0:1,each=2),n=c(30,170,50,150))
    d$bounds <- data.frame(left=c(0,2,0,2),right=c(2,4,2,4))
    edge <- data.frame(left=c(1,2),right=4)
    for (method in c("hoeffding","pinelis","count","adaptive")) {
        run <- function(merge) mic_distribution_contrast(d,"g",0,1,c(2,4),count="n",
            inference=method,population_quantiles=TRUE,cdf_intersection=merge,
            intervals=edge)
        x <- run(FALSE)
        y <- run(TRUE)
        expect_equal(y$intersection$unmatched,1L)
        expect_equal(y$confidence_budget,x$confidence_budget)
        expect_equal(y$intervals[1,],x$intervals[1,])
        expect_equal(y$intersection$thresholds,x$table[c("ci_lower","ci_upper")])
        expect_true(all(y$table$ci_lower>=x$table$ci_lower))
        expect_true(all(y$table$ci_upper<=x$table$ci_upper))
        expect_equal(y$population_ratios,x$population_ratios)
    }
    a <- list(table=data.frame(ci_lower=.2,ci_upper=.9,
        reference_cdf_lower=.2,reference_cdf_upper=.3,
        comparison_cdf_lower=.5,comparison_cdf_upper=.8))
    expect_warning(b <- mdc_intersect_bands(a,1,FALSE),"Incompatible")
    expect_identical(b$table,a$table)
    expect_identical(b$intersection$status,"incompatible_retained_direct")
})

test_that("shift bounds use the same fixed margin for pairs and intervals", {
    d <- data.frame(g=rep(c(.1,.2),each=4),panel="A",
        result=rep(c("<=1","2","4",">4"),2),n=c(40,20,20,20,10,20,35,35))
    x <- import_mic_table(d,list(A=c(1,2,4)),"result","panel",default_unit="mg/L",count="n")
    r <- mic_contrast_report(x,bounds~g,data.frame(g=c(.1,.2)),
        "Example","Drug",single_pair=TRUE)
    a <- mic_shift_bounds(r,intervals=TRUE,inference="pinelis")
    b <- mic_shift_bounds(r,intervals=TRUE)
    expect_equal(a$levels,c("0.1","0.2"))
    expect_true(a$margin<=b$margin)
    expect_equal(a$intervals$ci_lower,pmax(-1,a$intervals$delta_lower-a$margin))
    expect_equal(a$pairs$conf.high,pmin(1,a$pairs$upper+a$margin))
    expect_error(mic_shift_bounds(r,inference="adaptive"),"arg")
})
