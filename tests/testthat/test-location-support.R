separation_cells <- function(interaction = FALSE) {
    d <- expand.grid(year=0:1, host=c("A","B"), k=1:5)
    d$mic <- as.character(2^(-1:3))[d$k]
    if (interaction) {
        d$mic[d$year==1 & d$host=="B"] <- ">8"
    } else {
        d$mic[d$year==1 & d$host=="A"] <- ">8"
        d$mic[d$year==0 & d$host=="B"] <- "<=0.25"
    }
    d$b <- mic_to_interval(d$mic,panel=2^(-2:3))
    d$n <- 6L
    d
}

test_that("improving directions suppress ratios for additive and interaction designs", {
    for (interaction in c(FALSE,TRUE)) {
        d <- separation_cells(interaction)
        form <- if (interaction) b~year*host else b~year+host
        profiles <- data.frame(year=0:1,host=if (interaction) "B" else "A")
        z <- compare_micsurv_dist(form,d,profiles,count=n)
        expect_true(all(z$table$ratio_status=="unbounded_contrast"))
        expect_true(all(is.na(z$table$ratio) & is.na(z$table$ratio_low) & is.na(z$table$ratio_high)))
        expect_true(all(z$table$profile_support=="both_observed"))
        expect_true(all(z$table$n_reference_profile==30 & z$table$n_comparison_profile==30))
        expect_true(all(grepl("one-sided",z$table$ratio_reason)))
        for (f in c("loglogistic","lognormal","weibull"))
            expect_error(fit_micsurv(form,d,count=n,dist=f),class="micsurv_location_unbounded")
        p <- tempfile(fileext=".pdf")
        grDevices::pdf(p)
        graph <- plot(z)
        grDevices::dev.off()
        expect_true(file.info(p)$size>0 && all(is.na(graph$ratio)))
        path <- tempfile(fileext=".csv")
        utils::write.csv(z$table,path,row.names=FALSE)
        expect_identical(utils::read.csv(path)$ratio_status,z$table$ratio_status)
    }
})

test_that("a bounded target in a model with a divergent nuisance term has its own status", {
    d <- separation_cells(TRUE)
    out <- compare_micsurv_dist(b~year*host,d,data.frame(year=0:1,host="A"),count=n)
    expect_true(all(out$table$ratio_status=="no_finite_joint_fit"))
})

test_that("one informative well restores finite estimates across different encodings", {
    d <- separation_cells()
    d$mic[d$year==1 & d$host=="A" & d$k==1] <- "8"
    d$b <- mic_to_interval(d$mic,panel=2^(-2:3))
    d$host <- relevel(d$host,"B")
    d$shift <- .3
    for (family in c("loglogistic","lognormal","weibull")) {
        m <- fit_micsurv(b~year+host+offset(shift),d,dist=family,count=n)
        z <- cluster_contrast(m,data.frame(year=0:1,host="A",shift=.3))$table
        expect_true(is.finite(z$ratio) && is.finite(z$conf.high) && z$conf.low>0)
    }
})

test_that("exact profile counts respect omitted and zero-frequency rows", {
    source(system.file("examples","narms_adjusted.R",package="micsurv"),local=TRUE)
    a <- cluster_contrast(year_factor,adjusted_profiles)$table
    expect_equal(c(a$n_reference_profile,a$n_comparison_profile),c(88,61))
    missing <- dat$year==2014 & dat$product=="GB" & dat$state=="GA"
    dat$n[missing] <- 0L
    dat$year_group[1] <- NA
    model <- fit_micsurv(bounds~year_group+product+state,dat,count=n,na.action=na.omit)
    b <- cluster_contrast(model,adjusted_profiles)$table
    expect_equal(b$n_comparison_profile,0)
    expect_equal(b$held_fixed,"product, state")
    expect_equal(b$profile_support,"comparison_model_only")
    expect_equal(b$status,"ok")
    expect_true(is.finite(b$ratio))
    rev <- cluster_contrast(model,adjusted_profiles,contrast=2:1)$table
    expect_equal(rev$profile_support,"reference_model_only")
    c <- compare_micsurv_dist(bounds~year_group+product+state,dat,adjusted_profiles,
                              count=n,na.action=na.omit)
    expect_true(all(c$table$n_reference_profile==b$n_reference_profile &
                    c$table$profile_support==b$profile_support))
})

test_that("European surveillance example reproduces the eight host-country-period cells", {
    source(system.file("examples","europe_poultry.R",package="micsurv"),local=TRUE)
    expect_equal(sum(poultry$n),1615)
    expect_equal(nrow(poultry_table),6)
    expect_true(all(is.finite(poultry_table$ratio)))
    expect_true(all(poultry_table$profile_support=="both_observed"))
})

test_that("the documented NARMS streptomycin panel change retains the source limits", {
    source(system.file("examples","narms_panel_change.R",package="micsurv"),local=TRUE)
    expect_equal(sum(d$n),862)
    expect_true(all(d$bounds$panel_min == ifelse(d$year=="2010",32,2)))
    expect_true(all(d$bounds$panel_max == 64))
    expect_equal(as.integer(tapply(d$n,d$year,sum)),c(452,410))
    expect_true(all(panel_change_table$profile_support=="both_observed"))
})
