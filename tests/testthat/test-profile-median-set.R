test_that("a single exact-profile herd cannot bound the median ratio", {
    d <- data.frame(herd=rep(1:20,each=2),period=rep(0:1,20),host="A",w=1)
    d$host[d$period==1 & d$herd!=1] <- "B"
    d$bounds <- data.frame(left=rep(1,nrow(d)),right=rep(2,nrow(d)))
    p <- data.frame(period=0:1,host="A")
    z <- profile_median_set(d,p,"herd","w",.95)
    expect_equal(c(z$reference_clusters,z$comparison_clusters,z$shared_clusters),c(20,1,1))
    expect_equal(c(z$ratio_low,z$ratio_high),c(0,Inf))
    expect_identical(z$status,"uninformative")
    d$w[1:2] <- 10000
    expect_equal(profile_median_set(d,p,"herd","w",.95)$ratio_high,Inf)
    p$host[2] <- "unobserved"
    expect_identical(profile_median_set(d,p,"herd","w",.95)$status,"unobserved_profile")
})

test_that("profile bounds retain censoring, weights and reciprocal direction", {
    d <- data.frame(herd=rep(1:16,each=2),g=rep(0:1,16),n=1:2)
    d$bounds <- data.frame(left=2^d$g,right=2^(1+d$g))
    p <- data.frame(g=0:1)
    z <- profile_median_set(d,p,"herd","n",.95)
    expect_equal(c(z$ratio_low,z$ratio_high),c(1,4))
    expect_identical(z$status,"bounded")
    inv <- profile_median_set(d,p[2:1,,drop=FALSE],"herd","n",.95)
    expect_equal(c(inv$ratio_low,inv$ratio_high),1/c(z$ratio_high,z$ratio_low))
    exp <- d[rep(seq_len(nrow(d)),d$n),]
    expect_equal(profile_median_set(exp,p,"herd",NULL,.95),z)
    d$bounds$right[d$g==1] <- Inf
    z <- profile_median_set(d,p,"herd","n",.95)
    expect_equal(c(z$ratio_low,z$ratio_high),c(1,Inf))
    expect_identical(z$status,"one_sided")
})

test_that("report exports exact-profile bounds even when the AFT scale is unavailable", {
    d <- data.frame(herd=rep(1:16,2),g=rep(0:1,each=16),plate="p",v=rep(c("1","2"),each=16))
    i <- import_mic_table(d,list(p=c(.5,1,2,4)),"v","plate",default_unit="mg/L")
    r <- mic_contrast_report(i,bounds~g,data.frame(g=0:1),"org","drug",single_pair=TRUE,
                             cluster="herd",uncertainty="cluster_jackknife_t")
    expect_true(is.na(r$table$ratio))
    expect_identical(r$publication$profile_median_set_status,"bounded")
    expect_equal(c(r$profile_median_set$ratio_low,r$profile_median_set$ratio_high),c(1,4))
    expect_match(r$publication$limitation,"exact-profile")
})
