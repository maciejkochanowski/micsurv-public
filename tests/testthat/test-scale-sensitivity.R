scale_fixture <- function() {
    d <- data.frame(arm=rep(c(.1,.2),each=6L),
        mic=rep(c("<=1","2","4","8","16",">16"),2L),
        n=c(3,10,26,15,4,0,8,7,9,10,6,9))
    d$b <- mic_to_interval(d$mic,panel=2^(0:4))
    d
}

test_that("quantile-specific ratios use both scales and the full covariance", {
    d <- scale_fixture()
    profiles <- data.frame(arm=c(.1,.2))
    for (family in c("loglogistic","lognormal","weibull")) {
        fit <- fit_micsurv(b~arm,d,count=n,dist=family)
        independent <- lapply(1:2,function(j)
            fit_micsurv(b~1,d,count=d$n*(d$arm==profiles$arm[j]),dist=family))
        s <- mic_scale_sensitivity(fit,"arm",profiles,profile=FALSE)
        expect_identical(s$status,"ok")
        expect_identical(s$common,fit)
        expect_identical(s$analysis_rows,which(d$n>0))
        expect_equal(s$comparison$parameters,c(3,4))
        expect_equal(s$comparison$delta_AIC,c(0,AIC(s$separate)-AIC(fit)),tolerance=1e-7)
        t <- tidy_micsurv(s)
        expect_equal(t$ratio[1:2],rep(exp(.1*coef(fit)[2L]),2L),ignore_attr=TRUE)
        separate <- t[t$model=="separate",]
        q <- predict_mic_quantiles(s,profiles)
        q <- q[q$model=="separate",]
        for (j in 1:2) {
            a <- q[q$profile==j,]
            ref <- predict_mic_quantiles(independent[[j]],data.frame(id=1))
            expect_equal(a$estimate,ref$estimate,tolerance=1e-6)
            expect_equal(a$std.error_log,ref$std.error_log,tolerance=1e-6)
            z <- (log(a$estimate)-unname(coef(independent[[j]])))/independent[[j]]$scale
            p <- switch(family,loglogistic=plogis(z),lognormal=pnorm(z),
                        weibull=-expm1(-exp(z)))
            expect_equal(p,a$prob,tolerance=1e-6)
        }
        expect_equal(separate$ratio,q$estimate[3:4]/q$estimate[1:2])
        expect_equal(separate$std.error_log,sqrt(q$std.error_log[1:2]^2+q$std.error_log[3:4]^2))
        expect_true(q$extrapolated[4L])
        par <- s$diagnostics$separate$theta
        for (i in 1:2) {
            z <- switch(family,loglogistic=qlogis(separate$prob[i]),
                        lognormal=qnorm(separate$prob[i]),weibull=log(-log1p(-separate$prob[i])))
            g <- function(p) .1*p[2L]+z*(exp(p[4L])-exp(p[3L]))
            grad <- apply(diag(4)*1e-6,1,function(e) (g(par+e)-g(par-e))/2e-6)
            expect_equal(drop(grad%*%vcov(s$separate)%*%grad),separate$std.error_log[i]^2)
        }
        if (family=="weibull")
            expect_gt(abs(log(separate$ratio[1L])-.1*coef(s$separate)[2L]),.01)
    }
})

test_that("likelihood profiles reoptimize nuisance terms and reverse with the contrast", {
    d <- scale_fixture()
    f <- fit_micsurv(b~arm,d,count=n,dist="weibull")
    p <- data.frame(arm=c(.1,.2))
    s <- mic_scale_sensitivity(f,"arm",p)
    rev <- mic_scale_sensitivity(f,"arm",p[2:1,,drop=FALSE])
    expect_true(all(s$table$profile_status=="ok"))
    expect_true(all(rev$table$profile_status=="ok"))
    expect_equal(s$table$profile.low,1/rev$table$profile.high,tolerance=1e-6)
    expect_equal(s$table$profile.high,1/rev$table$profile.low,tolerance=1e-6)
    expect_true(all(s$table$profile.low<s$table$ratio & s$table$ratio<s$table$profile.high))
    # Independently impose the Weibull median ratio, using raw interval masses.
    t <- s$table[3L,]
    for (r in c(t$profile.low,t$profile.high)) {
        objective <- function(a) {
            scales <- exp(a[2:3])
            shift <- log(r)-diff(scales)*log(log(2))
            j <- match(d$arm,p$arm)
            cdf <- function(x) pweibull(x,shape=1/scales[j],scale=exp(a[1L]+(j-1)*shift))
            -sum(d$n*log(pmax(1e-100,cdf(d$b$right)-cdf(d$b$left))))
        }
        fit <- optim(c(1,0,0),objective,method="L-BFGS-B",
                     lower=c(-10,-4,-4),upper=c(10,4,4))
        expect_equal(2*(fit$value+as.numeric(logLik(s$separate))),qchisq(.95,1),tolerance=1e-5)
    }
})

test_that("pooled covariate masses and supplied arm weights target different populations", {
    d <- scale_fixture()
    d$b <- NULL
    a <- data.frame(d,lab="A")
    b <- data.frame(d,lab="B")
    b$n <- rev(b$n)*2L
    extra <- data.frame(d[1:6,],lab="C")
    mix <- rbind(a,b,extra)
    mix$b <- mic_to_interval(mix$mic,panel=2^(0:4))
    profiles <- data.frame(arm=c(.1,.2),lab="A")
    model <- fit_micsurv(b~arm+lab,mix,count=n)
    s <- mic_scale_sensitivity(model,profiles=profiles,thresholds=c(2,4),profile=FALSE)
    expect_identical(s$status,"ok")
    expect_equal(s$population$n_shared_profiles,2L)
    expect_equal(s$population$excluded_observations,sum(extra$n))
    i <- model$analysis_rows
    for (j in 1:2)
        expect_equal(sum(s$population$row_weights[s$arm==j & mix$lab[i]=="B"]),2/3)
    expect_equal(s$standardized$conditional[1:2],s$standardized$marginal[1:2],tolerance=1e-7)
    r <- mic_scale_sensitivity(model,profiles=profiles,thresholds=c(2,4),
            weights=as.numeric(mix$lab[i]=="A"),profile=FALSE)
    expect_equal(r$standardized$conditional,r$standardized$marginal)
    expect_equal(r$cdf$difference_pp,100*(r$cdf$comparison-r$cdf$reference))
    for (k in c("common","separate")) {
        z <- r$cdf[r$cdf$model==k,]
        q <- r$quantiles[r$quantiles$model==k & r$quantiles$prob==.5,]
        expect_equal(z$reference,plogis(log(z$threshold/q$estimate[1L])/unname(r[[k]]$scale[1L])))
    }
    expect_error(mic_scale_sensitivity(model,profiles=profiles,weights=1),"row masses")
    expect_error(mic_scale_sensitivity(model,profiles=profiles,probs=c(0,.5)),"probabilities")
    missing <- mic_scale_sensitivity(model,profiles=transform(profiles,lab="absent"))
    expect_identical(missing$status,"profile_unavailable")
    expect_true(nzchar(missing$reason))
})

test_that("boundary tables and clustered samples do not produce spurious intervals", {
    d <- scale_fixture()
    p <- data.frame(arm=c(.1,.2))
    for (counts in list(c(0,0,8,0,0,0),c(0,0,7,1,0,0),c(5,3,0,0,0,0))) {
        d$n[7:12] <- counts
        common <- fit_micsurv(b~arm,d,count=n)
        s <- mic_scale_sensitivity(common,profiles=p)
        expect_identical(s$status,"scale_boundary")
        expect_null(s$separate)
        expect_match(s$reason,"Comparison")
    }
    d <- scale_fixture()
    fit <- fit_micsurv(b~arm,d,count=n,cluster=1:nrow(d))
    r <- mic_scale_sensitivity(fit,profiles=p)
    expect_true(all(is.na(r$table$conf.low)))
    expect_true(all(is.na(r$quantiles$conf.high)))
    expect_true(all(r$table$profile_status=="clustered"))
})

test_that("report and graphics use the same ratios, positions and extrapolation flags", {
    d <- scale_fixture()
    d$plate <- "M"
    i <- import_mic_table(d[c("arm","mic","plate","n")],list(M=2^(0:4)),
        "mic","plate",default_unit="mg/L",count="n")
    p <- data.frame(arm=c(.1,.2))
    r <- mic_contrast_report(i,bounds~arm,p,"E. coli","drug",single_pair=TRUE)
    s <- mic_scale_sensitivity(r,profile=FALSE)
    expect_equal(s$table$ratio[1L],r$table$ratio)
    expect_output(print(s),"Population")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    x <- plot_micsurv(s)
    expect_equal(x$ratio,s$table$ratio)
    expect_equal(x$extrapolated,s$table$extrapolated)
    expect_equal(x$label,rep(c("MIC50","MIC90"),2))
    expect_equal(x$y,c(2.14,1.14,1.86,.86))
    expect_equal(x$symbol,c(21,21,24,24))
    s$table$profile.low <- c(0,s$table$conf.low[-1L])
    s$table$profile.high <- c(Inf,s$table$conf.high[-1L])
    open <- plot(s,interval="profile")
    expect_equal(open$low[1L],0)
    expect_equal(open$high[1L],Inf)
})

test_that("a change of year origin preserves the interaction profile likelihood", {
    d <- expand.grid(mic=c("<=1","2","4","8","16",">16"),lab=c("A","B"),g=0:1)
    d$n <- c(3,10,26,15,4,0,4,11,30,17,6,1,8,7,9,10,6,9,3,7,8,13,16,14)
    d$b <- mic_to_interval(d$mic,panel=2^(0:4))
    run <- function(origin) {
        d$year <- origin+d$g
        f <- fit_micsurv(b~year*lab,d,count=n)
        s <- mic_scale_sensitivity(f,profiles=data.frame(year=origin+0:1,lab="A"),probs=.9)
        expect_identical(s$status,"ok")
        expect_identical(s$table$profile_status,c("ok","ok"))
        s$table[c("ratio","conf.low","conf.high","profile.low","profile.high")]
    }
    expect_equal(run(2010),run(0),tolerance=1e-6)
})
