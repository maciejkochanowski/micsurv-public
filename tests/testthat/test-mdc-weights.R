mdc_overlap_fixture <- function() {
    d <- expand.grid(group=c("A","B"),country=c("X","Y"),age=seq_len(6),
                     stringsAsFactors=FALSE)
    d$n <- ifelse(d$group=="A",2+d$age,9-d$age)+2*(d$country=="Y")
    d$bounds <- data.frame(left=ifelse(d$group=="A",.5,1),right=ifelse(d$group=="A",1,2))
    d
}
test_that("overlap adjustment balances continuous and categorical terms without MIC", {
    d <- mdc_overlap_fixture()
    run <- function(d) mic_distribution_contrast(d,"group","A","B",c(.5,1,2),
        strata=c("country","age"),count="n",adjustment="overlap",
        adjustment_formula=~country+age+I(age^2))
    z <- run(d)
    expect_equal(sum(z$row_weights[d$group[z$rows]=="A"]),1)
    expect_equal(sum(z$row_weights[d$group[z$rows]=="B"]),1)
    expect_true(all(z$adjustment_diagnostics$balance$abs_smd < 1e-6))
    expect_equal(z$table$delta_lower,c(0,1,0))
    expect_equal(z$n_excluded,0)
    d$bounds$left <- 0
    d$bounds$right <- 8
    expect_equal(run(d)$row_weights,z$row_weights,tolerance=1e-10)
    r <- run(d[nrow(d):1,])
    expect_equal(r$row_weights[match(seq_len(nrow(d)),nrow(d)+1L-r$rows)],
                 z$row_weights,tolerance=1e-8)
})

test_that("unsupported categorical cells and disjoint continuous support are not extrapolated", {
    d <- mdc_overlap_fixture()
    d$country[1] <- "ONLY_A"
    run <- function(...) mic_distribution_contrast(d,"group","A","B",1,
        strata=c("country","age"),count="n",adjustment="overlap",...)
    expect_error(run(),"support")
    z <- run(support="overlap")
    expect_gte(z$n_excluded,d$n[1])
    expect_false(1L %in% z$rows)
    d$age[d$group=="B"] <- d$age[d$group=="B"]+100
    expect_error(run(support="overlap"),"support")
})

test_that("overlap weights respect independent units and compressed frequencies", {
    d <- mdc_overlap_fixture()
    run <- function(d,...) mic_distribution_contrast(d,"group","A","B",c(.5,1,2),
        strata=c("country","age"),adjustment="overlap",inference="adaptive",...)
    a <- run(d,count="n")
    expanded <- d[rep(seq_len(nrow(d)),d$n),,drop=FALSE]
    b <- run(expanded)
    expect_equal(a$table,b$table,tolerance=1e-8)
    d$farm <- paste(d$country,d$age)
    c <- run(d,count="n",cluster="farm",weighting="cluster")
    expect_equal(c$n_shared_clusters,12)
    expect_equal(c$range_square_sum,1/3,tolerance=1e-8)
    expect_equal(c$adjustment_diagnostics$effective_units$reference,12,tolerance=1e-8)
    expect_error(run(d,count="n",cluster="farm",weighting="cluster",
                     adjustment_formula=~country+age+group),"adjustment")
})
