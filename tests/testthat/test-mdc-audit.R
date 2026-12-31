test_that("a finite median does not mask an unbounded MIC90", {
    d <- data.frame(g=rep(c("A","B"),each=2),n=rep(c(800,200),2))
    d$bounds <- data.frame(left=rep(c(1,2),2),right=rep(c(2,Inf),2))
    for(method in c("adaptive","hoeffding")) for(p in list(c(.5,.9),c(.9,.5))) {
        z <- mic_distribution_contrast(d,"g","A","B",c(1,2),count="n",
            inference=method,population_quantiles=TRUE,probs=p)
        q <- z$population_quantiles
        expect_equal(q$status,ifelse(q$prob==.5,"bounded","open_limit"))
        expect_true(all(is.infinite(q$upper[q$prob==.9])))
    }
})

test_that("panel endpoints on the log2 scale keep the raw exceedance decisions", {
    grid <- c(.002,.004,.008,.015,.016,.03,.031,.032,.06,.063,.064,.12,.125,.25,.5,1,2)
    d <- data.frame(g=rep(c("A","B"),each=length(grid)))
    run <- function(sc) {
        d$bounds <- mic_to_interval(rep(grid,2),panel=grid,scale=sc)
        mic_distribution_contrast(d,"g","A","B",grid,population_quantiles=TRUE)
    }
    a <- run("raw")
    b <- run("log2")
    expect_true(all(b$table$identified))
    expect_equal(a$table,b$table)
    expect_equal(a$cdf,b$cdf)
    expect_equal(a$confidence_budget,b$confidence_budget)
})

test_that("weighted empirical decimal ties survive frequency expansion", {
    d <- expand.grid(s=1:2,g=c("A","B"),hi=0:1)
    d$n <- ifelse(d$hi==1,11,99)
    d$bounds <- data.frame(left=d$hi,right=1+d$hi)
    a <- mic_distribution_contrast(d,"g","A","B",1,count="n",strata="s",probs=.9)
    b <- mic_distribution_contrast(d[rep(1:8,d$n),],"g","A","B",1,strata="s",probs=.9)
    expect_equal(a$quantiles$upper,c(1,1))
    expect_equal(a$quantiles,b$quantiles)
    expect_equal(mic_quantile_bounds(d$bounds,.9+1e-12,count=d$n)$upper,2)
})

test_that("raw outcome and frequency are not eligible adjustment variables", {
    d <- data.frame(g=rep(c("A","B"),each=2),mic=c(1,2,1,2),n=c(80,20,20,80),plate="P")
    imp <- import_mic_table(d,list(P=c(1,2)),"mic","plate",default_unit="mg/L",count="n")
    for (m in c("strata","overlap")) {
        expect_error(mic_distribution_report(imp,bounds~g,data.frame(g=c("A","B")),"E","G",
            single_pair=TRUE,aft=FALSE,adjustment=m,strata="mic"),"outcome")
    }
    expect_error(mic_distribution_contrast(imp$data,"g","A","B",1,count="n",strata="n"),"frequency")
})
