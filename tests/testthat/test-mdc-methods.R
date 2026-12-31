test_that("a checkerboard design cannot pass the joint support screen", {
    d <- data.frame(g=c("A","A","B","B"),x=c(0,1,0,1),y=c(0,1,1,0),n=rep(100,4))
    d$bounds <- data.frame(left=c(0,0,1,1),right=c(1,1,2,2))
    run <- function(d,...) mic_distribution_contrast(d,"g","A","B",1,
        strata=c("x","y"),adjustment="overlap",...)
    z <- run(d,count="n")
    a <- z$adjustment_diagnostics
    expect_true(a$smd_ok)
    expect_false(a$balance_ok)
    expect_equal(a$joint_support$overlap_mass,0)
    expect_equal(a$joint_support$unmatched_reference,1)
    expect_equal(a$joint_support$unmatched_comparison,1)
    expect_match(paste(capture.output(print(z)),collapse=" "),"No common joint")
    expect_equal(run(d[rep(1:4,d$n),])$adjustment_diagnostics$joint_support,a$joint_support)
    d$y <- d$x
    good <- run(d,count="n")$adjustment_diagnostics
    expect_true(good$balance_ok)
    expect_equal(good$joint_support$overlap_mass,1)
    d$y <- rev(d$x)
    expect_equal(run(d[4:1,],count="n")$adjustment_diagnostics$joint_support$overlap_mass,1)
})

test_that("quantile inversion exposes endpoint topology and a conservative numerical fallback", {
    d <- data.frame(g=c("A","B"),n=c(2000,2000))
    d$bounds <- data.frame(left=c(1,2),right=c(2,4))
    z <- mic_distribution_contrast(d,"g","A","B",c(1,2,4),count="n",inference="adaptive")
    q <- z$population_quantiles
    expect_identical(q$lower_open,rep(TRUE,4))
    expect_identical(q$upper_closed,rep(TRUE,4))
    r <- z$population_ratios
    expect_identical(r$lower_open,c(TRUE,TRUE))
    expect_identical(r$upper_open,c(TRUE,TRUE))
    expect_equal(r$ratio_lower,c(1,1))
    expect_equal(r$direction,c("increase","increase"))
    expect_equal(r$log2_width,c(2,2))
    d$bounds <- data.frame(left=c(1e-300,1e200),right=c(2e-300,2e200))
    z <- mic_distribution_contrast(d,"g","A","B",c(1e-300,2e-300,1e200,2e200),
        count="n",inference="adaptive")
    expect_true(all(z$population_ratios$status=="numeric_limit"))
    expect_true(all(z$population_ratios$direction=="unresolved"))
    expect_equal(z$population_ratios$ratio_lower,c(0,0))
})

test_that("the low-level API respects the imported outcome mapping", {
    d <- data.frame(g=c("A","B"),m=c(1,2),op=c("=","="),plate="P",n=c(10,10))
    a <- import_mic_table(d,list(P=c(1,2)),"m","plate","op",default_unit="mg/L",count="n")
    for(v in c("m","op",".mic_row"))
        expect_error(mic_distribution_contrast(a$data,"g","A","B",1,strata=v,count="n"),"outcome")
    expect_error(mic_distribution_contrast(a$data,"g","A","B",1,adjustment="overlap",
        adjustment_formula=~m,count="n"),"outcome")
})

test_that("a CDF plot and a survival plot are complements, including their interval endpoints", {
    x <- data.frame(reference_cdf_lower=.2,reference_cdf_upper=.7,
        reference_sample_cdf_lower=.3,reference_sample_cdf_upper=.6)
    expect_equal(mdc_plot_band(x,"reference","cdf"),list(lo=.2,hi=.7,l=.3,u=.6))
    expect_equal(mdc_plot_band(x,"reference","exceedance"),list(lo=.3,hi=.8,l=.4,u=.7))
})

test_that("a report identifies extrapolation separately from fit success", {
    b <- data.frame(panel_min=c(.5,.5,.5,1),panel_max=c(4,8,2,4))
    expect_equal(mdc_panel_span(c(1,6,9),b,c(.25,.75,0,0)),c(1,.75,0))
    b$panel_max[1] <- NA
    expect_true(is.na(mdc_panel_span(1,b,c(.25,.75,0,0))))
    d <- data.frame(g=rep(c("A","B"),each=3),mic=rep(c("1","2",">2"),2),
                    n=c(30,50,20,20,50,30),plate="P")
    a <- import_mic_table(d,list(P=c(.5,1,2)),"mic","plate",default_unit="mg/L",count="n")
    z <- mic_distribution_report(a,bounds~g,data.frame(g=c("A","B")),"E","G",
        single_pair=TRUE,inference="adaptive")
    s <- summary(z)
    expect_true(s$aft_marginal$extrapolated[2L])
    expect_equal(s$aft_marginal$comparison_panel_mass[2L],0)
    expect_equal(s$conf.level,.95)
    expect_equal(s$confidence_budget,z$distribution$confidence_budget)
    expect_identical(s$aft_message,z$aft_message)
    expect_equal(s$effective_units$reference,100)
    expect_equal(s$effective_units$comparison,100)
    display <- paste(capture.output(print(s)),collapse=" ")
    expect_match(display,"e-value")
    expect_match(display,"isolate counts as independent")
    expect_match(display,"extrapolat")
    expect_match(display,"all 3 concentrations")
    z$aft_status <- "error"
    z$aft_message <- "Model unavailable for test"
    expect_match(paste(capture.output(print(summary(z))),collapse=" "),z$aft_message)
})
