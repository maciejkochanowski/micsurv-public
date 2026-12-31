# Retrospective surveillance, USA, 2010-2014. One isolate per retained sample.
source(system.file("examples", "narms_adjusted.R", package = "micsurv", mustWork = TRUE),
       local = TRUE)
dat$t <- dat$year - 2010
imported$data$t <- dat$t
# 1 mg/L is a common descriptive threshold, included in all three panels.
stopifnot(all(dat$bounds$left >= 1 | dat$bounds$right <= 1))
dat$above_1 <- dat$bounds$left >= 1
families <- c("loglogistic","lognormal","weibull")
models <- setNames(lapply(families, function(family) {
    fit_micsurv(bounds ~ t + product + state, dat, dist=family,count=n)
}), families)
trends <- do.call(rbind, lapply(families, function(family) {
    fit <- models[[family]]
    e <- subset(tidy_micsurv(fit), term == "t")
    data.frame(family=family, n=nobs(fit), ratio_per_year=e$fold_change,
               low95=e$conf.low, high95=e$conf.high, shift_per_year=e$log2_shift,
               shift_low95=e$log2.low, shift_high95=e$log2.high, AIC=AIC(fit))
}))
# Test whether one constant yearly shift adequately describes these five years.
linear_fit <- models[["loglogistic"]]
ll_linear <- logLik(linear_fit)
ll_factor <- logLik(year_factor)
lr <- 2*as.numeric(ll_factor-ll_linear)
df <- attr(ll_factor,"df") - attr(ll_linear,"df")
year_shape <- data.frame(likelihood_ratio=lr, df=df, p=pchisq(lr,df,lower.tail=FALSE))
binary_model <- glm(above_1 ~ t + product + state, family=binomial(), data=dat, weights=n)
log_odds <- coef(binary_model)[["t"]]
margin <- qnorm(.975)*sqrt(vcov(binary_model)["t","t"])
binary_trend <- data.frame(threshold_mg_L=1, odds_ratio_per_year=exp(log_odds),
                           low95=exp(log_odds-margin), high95=exp(log_odds+margin))
# The year-only model leaves the sequence of annual locations unrestricted.
by_year <- fit_micsurv(bounds ~ year_group, dat,count=n)
diag_year <- turnbull_diagnostic(by_year, by="year_group")
profiles <- data.frame(year_group=factor(2010:2014,levels=levels(dat$year_group)))
quant <- predict_mic_quantiles(by_year, profiles)
empirical <- diag_year$quantiles
empirical$year <- as.integer(empirical$group)
quant$year <- as.integer(as.character(profiles$year_group[quant$profile]))
annual_quantiles <- merge(quant, empirical[c("year","prob","left","right")],by=c("year","prob"))
annual_counts <- do.call(rbind, lapply(split(dat, dat$year), function(d) {
    data.frame(year=d$year[1], n=sum(d$n), n_left=sum(d$n[d$bounds$censoring=="left"]),
               n_right=sum(d$n[d$bounds$censoring=="right"]), above_1=sum(d$n[d$above_1]),
               pct_above_1=100*weighted.mean(d$above_1,d$n), plates=paste(sort(unique(d$plate)),collapse="+"))
}))
annual <- merge(annual_counts, annual_quantiles, by="year",sort=FALSE)
annual <- annual[order(annual$year,annual$prob),]
print(trends, row.names=FALSE)
print(binary_trend, row.names=FALSE)
print(year_shape, row.names=FALSE)
print(annual_contrasts[,c("term","fold_change","conf.low","conf.high")], row.names=FALSE)
print(annual[,c("year","n","pct_above_1","prob","estimate","conf.low","conf.high","left","right")],
      row.names=FALSE)
