order_fixture <- function(expanded=FALSE, reverse=FALSE, clustered=FALSE, equal=FALSE) {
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
    mic_distribution_report(x,bounds~arm,data.frame(arm=arms),"Example","Drug",
        cluster=if(clustered) "site",aft=FALSE,single_pair=TRUE,
        standardize=if (equal) "equal" else "pooled")
}

test_that("ordered comparisons preserve frequencies, direction and open endpoints", {
    r <- order_fixture()
    a <- mic_order_index(r)
    expect_equal(a$grids[[1]],1:2)
    expect_equal(a$table,mic_order_index(order_fixture(TRUE))$table)
    # On the common grid, proportions are (40,20,40)% vs (30,35,35)%.
    win <- .4*.7+.2*.35
    tie <- .4*.3+.2*.35+.4*.35
    expect_equal(a$table$win,win)
    expect_equal(a$table$tie,tie)
    expect_equal(a$table$index,win+tie/2)
    expect_equal(a$table$latent_lower,win)
    expect_equal(a$table$latent_upper,win+tie)
    expect_equal(a$table$margin,sqrt(.5*.02*log(4/.05)))
    expect_output(print(a),"higher")
    z <- mic_order_index(order_fixture(reverse=TRUE))$table
    expect_equal(z$index,1-a$table$index)
    expect_equal(z$low,1-a$table$high)
    expect_equal(z$latent_lower,1-a$table$latent_upper)
    expect_error(mic_order_index(order_fixture(clustered=TRUE)),"independent")
    r$design$panels$A <- c(4,8)
    expect_error(mic_order_index(r),"shared")
    r <- order_fixture()
    r$analysis_data$bounds$left[3] <- 1
    expect_error(mic_order_index(r),"crosses")
})

test_that("the index distinguishes tied categories and partial latent order", {
    d <- data.frame(arm=rep(0:1,each=2),h=c("x","y"),
        reading=c("<=1","<=1","2","<=1"),panel="P",n=c(50,5,50,5))
    run <- function(d,weight) {
        x <- import_mic_table(d,list(P=c(1,2,4)),"reading","panel",
            default_unit="mg/L",count="n")
        r <- mic_distribution_report(x,bounds~arm+h,data.frame(arm=0:1,h="x"),
            "Example","Drug",single_pair=TRUE,aft=FALSE,standardize=weight)
        mic_order_index(r)
    }
    expect_equal(run(d,"pooled")$table$index,105/110)
    z <- run(d,"equal")
    expect_equal(z$table$index,.75)
    expect_equal(z$strata$weight,c(.5,.5))
    d$reading[] <- "<=1"
    all_ties <- run(d,"equal")$table
    expect_equal(all_ties$tie,1)
    expect_equal(all_ties$index,.5)
    expect_equal(c(all_ties$latent_lower,all_ties$latent_upper),c(0,1))
})

test_that("a local shared grid retains information from the original intervals", {
    d <- data.frame(arm=rep(c("a","b"),each=2),h=c("x","y"),
        reading=c("<=1","<=2",">1",">2"),panel=c("P","Q","R","Q"))
    x <- import_mic_table(d,list(P=c(1,4),R=1,Q=2),"reading","panel",default_unit="mg/L")
    r <- mic_distribution_report(x,bounds~arm+h,data.frame(arm=c("a","b"),h="x"),
        "Example","Drug",single_pair=TRUE,aft=FALSE)
    z <- mic_order_index(r)
    expect_equal(unname(unlist(z$grids)),1:2)
    expect_equal(z$table$index,1)
    expect_equal(z$table$latent_lower,1)
})

test_that("adaptive upper envelopes retain all exact ties and extreme counts", {
    low <- function(x,n,y,m) direct_well_lower(x,n,y,m,.025)
    for (x in c(0,5)) for (y in c(0,8)) {
        d <- y/8-x/5
        expect_lte(low(x,5,y,8),d)
        expect_gte(-low(y,8,x,5),d)
    }
    expect_error(low(1,1e9,1,1e9),"too large")
    expect_error(direct_well_lower(0,1,0,1,1e-14),"unresolved")
})

test_that("a shared-category tie need not leave the original MIC order unresolved", {
    d <- data.frame(arm=c("a","b"),reading=c("<=1","4"),panel=c("P","Q"),n=100)
    x <- import_mic_table(d,list(P=c(1,4),Q=c(2,4)),"reading","panel",default_unit="mg/L",count="n")
    r <- mic_distribution_report(x,bounds~arm,data.frame(arm=c("a","b")),
        "Example","Drug",single_pair=TRUE,aft=FALSE)
    a <- mic_order_index(r)
    p <- mic_order_index(r,inference="pinelis")
    expect_equal(a$grids[[1]],4)
    expect_equal(a$table$index,.5)
    expect_equal(a$table$tie,1)
    expect_equal(c(a$table$latent_lower,a$table$latent_upper),c(1,1))
    expect_equal(p$table$index,a$table$index)
    expect_lte(p$table$margin,a$table$margin)
    expect_equal(p$tail_probability,.05/4)
    r$distribution$adjustment <- "overlap"
    expect_error(mic_order_index(r),"exact adjustment")
})
