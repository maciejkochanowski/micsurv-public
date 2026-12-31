# A descriptive example on the published Joerling farm measurements.
# Read Turnbull cells alongside model-based quantiles for each sampled period.
herd_quantiles <- function(directory=system.file("extdata","joerling",package="micsurv",
                                                   mustWork=TRUE)) {
    d <- read.csv(file.path(directory,"frequencies.csv"),colClasses=c(farm="character"))
    grid <- read.csv(file.path(directory,"panel.csv"))$mg_L
    d$period <- factor(d$period,levels=c("1990-2004","2005-2016"))
    d$b <- micsurv::mic_to_interval(d$mic,panel=grid)
    model <- micsurv::fit_micsurv(b~period,d,dist="lognormal",count=n,cluster=farm)
    p <- data.frame(period=levels(d$period))
    q <- micsurv::mic_quantile_report(model,p,probs=c(.5,.9),uncertainty="model")
    q$period <- p$period[q$profile]
    effect <- micsurv::cluster_contrast(model,p,uncertainty="cluster_jackknife_t")$table
    list(quantiles=q[c("period","prob","estimate","turnbull_left","turnbull_right",
                       "frac_right","n_matched","n_profile_clusters","turnbull_status")],
         period_contrast=effect)
}
