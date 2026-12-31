test_that("sample quantile bounds describe every compatible completion, not a Turnbull fit", {
    b <- data.frame(left=c(0,1),right=c(8,2))
    q <- mic_quantile_bounds(b, probs=c(.5,.9), count=c(9,1))
    expect_equal(q$lower,c(0,0))
    expect_equal(q$upper,c(8,8))
    expect_equal(q$n,c(10,10))
    q2 <- mic_quantile_bounds(b[2:1,],probs=c(.5,.9),count=c(1,9))
    expect_equal(q,q2)
    expect_equal(mic_quantile_bounds(data.frame(left=c(0,2,8),right=c(1,4,Inf)),
        probs=c(1/3,2/3,.9))$upper,c(1,4,Inf))
    expect_equal(mic_quantile_bounds(data.frame(left=c(0,NA),right=c(8,NA)),
        probs=.9,count=c(1,0))$upper,8)
    expect_error(mic_quantile_bounds(data.frame(left=2,right=2)),"bounds")
    expect_error(mic_quantile_bounds(b,probs=1),"prob")
    expect_error(mic_quantile_bounds(b,count=c(0,0)),"positive")
})

test_that("MDC separates ambiguity of measurement from sampling uncertainty", {
    d <- data.frame(group=c("A","A","B"),n=c(9,1,10))
    d$bounds <- data.frame(left=c(0,1,2),right=c(8,2,4))
    z <- mic_distribution_contrast(d,"group","A","B",thresholds=c(2,8),count="n")
    expect_equal(z$table$reference_lower,c(0,0))
    expect_equal(z$table$reference_upper,c(.9,0))
    expect_equal(z$table$comparison_lower,c(1,0))
    expect_equal(z$table$delta_lower,c(.1,0))
    expect_equal(z$table$delta_upper,c(1,0))
    expect_equal(z$table$identified,c(FALSE,TRUE))
    expect_equal(z$range_square_sum,.2)
    expect_equal(z$margin,sqrt(.2/2*log(4/.05)))
    expect_equal(z$table$ci_lower,pmax(-1,z$table$delta_lower-z$margin))
    expect_equal(z$table$ci_upper,pmin(1,z$table$delta_upper+z$margin))
    expect_equal(z$table$threshold,c(2,8))
    expect_equal(z$quantiles$lower[z$quantiles$group=="A"],c(0,0))
    expect_equal(z$quantiles$upper[z$quantiles$group=="A"],c(8,8))
    reverse <- mic_distribution_contrast(d[3:1,],"group","B","A",c(2,8),count="n")
    expect_equal(reverse$table$delta_lower,-z$table$delta_upper)
    expect_equal(reverse$table$delta_upper,-z$table$delta_lower)
    expect_equal(reverse$table$ci_lower,-z$table$ci_upper)
})

test_that("exact strata use a common target and refuse unsupported comparisons by default", {
    d <- data.frame(g=rep(c("A","B"),each=2),s=rep(c("X","Y"),2),
                    n=c(90,10,10,90))
    d$bounds <- data.frame(left=c(1,0,1,0),right=c(2,1,2,1))
    z <- mic_distribution_contrast(d,"g","A","B",1,strata="s",count="n")
    expect_equal(z$table$reference_lower,.5)
    expect_equal(z$table$comparison_lower,.5)
    expect_equal(z$table$delta_lower,0)
    expect_error(mic_distribution_contrast(d[-4,],"g","A","B",1,
        strata="s",count="n"),"support")
    o <- mic_distribution_contrast(d[-4,],"g","A","B",1,
        strata="s",count="n",support="overlap")
    expect_equal(o$n_excluded,10)
    expect_equal(o$table$delta_lower,0)
    expect_equal(sum(o$strata$weight),1)
    expect_error(mic_distribution_contrast(d,"g","A","B",c(1,1),
        strata="s",count="n"),"threshold")
})

test_that("whole clusters have one bounded-difference contribution across arms and strata", {
    d <- data.frame(g=c("A","A","B","B"),farm=c("shared","a","shared","b"),
                    n=c(100,1,2,1))
    d$bounds <- data.frame(left=c(1,0,0,1),right=c(2,1,1,2))
    z <- mic_distribution_contrast(d,"g","A","B",1,count="n",cluster="farm",
        weighting="cluster")
    expect_equal(z$table$reference_lower,.5)
    expect_equal(z$table$comparison_lower,.5)
    expect_equal(z$range_square_sum,1.5)
    expect_equal(z$n_clusters,3)
    expect_equal(z$n_shared_clusters,1)
    d$farm[1] <- NA
    expect_error(mic_distribution_contrast(d,"g","A","B",1,count="n",
        cluster="farm",weighting="cluster"),"cluster")
    expect_error(mic_distribution_contrast(d,"g","A","B",1,count="n",
        weighting="cluster"),"cluster")
})

test_that("audited report works without an AFT fit and uses documented panel grids", {
    d <- data.frame(mic=c("<=8",">8","<=2",">2"),plate=c("wide","wide","narrow","narrow"),
        group=rep(c("A","B"),each=2),drug="G",organism="E")
    a <- import_mic_table(d,list(wide=c(4,8),narrow=c(1,2)),
        "mic","plate",default_unit="mg/L")
    z <- mic_distribution_report(a,bounds~group,data.frame(group=c("A","B")),"E","G",aft=FALSE)
    expect_equal(z$distribution$table$threshold,c(1,2,4,8))
    expect_equal(z$aft_status,"not_requested")
    expect_equal(z$distribution$n,4)
    expect_equal(sum(z$row_audit$stage=="mdc"),4)
    d$mic[1] <- "unresolved"
    a <- import_mic_table(d,list(wide=c(4,8),narrow=c(1,2)),
        "mic","plate",default_unit="mg/L")
    expect_error(mic_distribution_report(a,bounds~group,data.frame(group=c("A","B")),
        "E","G",aft=FALSE),"import problems")
})

test_that("Turnbull support cell and sharp sample bounds are separately available", {
    b <- data.frame(left=c(0,1),right=c(8,2))
    q <- quantile_profile_support(1:2,b,c(9,1),NULL,NULL,.9,1e-7,10000L)
    expect_equal(q$turnbull_left,1)
    expect_equal(q$turnbull_right,2)
    expect_equal(q$sample_quantile_lower,0)
    expect_equal(q$sample_quantile_upper,8)
})


test_that("frequency expansion preserves isolate-weighted estimands and bounds", {
    d <- data.frame(g=c("A","A","B","B"),s=c("X","X","X","X"),n=c(9,1,3,7))
    d$bounds <- data.frame(left=c(0,1,2,4),right=c(8,2,4,Inf))
    expanded <- d[rep(seq_len(nrow(d)),d$n),,drop=FALSE]
    a <- mic_distribution_contrast(d,"g","A","B",c(1,2,4,8),strata="s",count="n")
    b <- mic_distribution_contrast(expanded,"g","A","B",c(1,2,4,8),strata="s")
    expect_equal(a$table,b$table,tolerance=1e-12)
    expect_equal(a$quantiles,b$quantiles)
    expect_equal(a$margin,b$margin,tolerance=1e-12)
})

test_that("MDC remains available independently of a nonestimable AFT contrast", {
    d <- data.frame(group=rep(c("A","B"),each=8),
        mic=c(rep(c("1","2"),each=4),rep(">8",8)),
        plate="P",organism="E",drug="G")
    a <- import_mic_table(d,list(P=c(1,2,4,8)),"mic","plate",default_unit="mg/L")
    z <- mic_distribution_report(a,bounds~group,data.frame(group=c("A","B")),"E","G")
    expect_equal(z$distribution$n,16)
    expect_equal(z$distribution$table$delta_lower[z$distribution$table$threshold==8],1)
    expect_true(z$aft_status %in% c("error","unavailable"))
    expect_equal(z$distribution$quantiles$upper[z$distribution$quantiles$group=="B"],
        c(Inf,Inf))
})

test_that("sharp quantile bounds agree with exhaustively enumerated compatible completions", {
    sets <- list(c(0,1),c(0,2),c(0,4),c(1,2),c(1,4),c(2,4))
    combinations <- expand.grid(a=seq_along(sets),b=seq_along(sets),c=seq_along(sets))
    for (i in seq_len(nrow(combinations))) {
        b <- do.call(rbind,sets[as.integer(unlist(combinations[i,]))])
        choices <- lapply(seq_len(nrow(b)),function(j) c(b[j,1]+1e-6,mean(b[j,]),b[j,2]))
        x <- as.matrix(do.call(expand.grid,choices))
        qs <- unname(t(apply(x,1,sort)))
        p <- c(1/3,2/3,.9)
        z <- mic_quantile_bounds(data.frame(left=b[,1],right=b[,2]),p)
        expect_equal(apply(qs,2,min),z$lower+1e-6,tolerance=1e-10)
        expect_equal(apply(qs,2,max),z$upper,tolerance=1e-10)
    }
})
