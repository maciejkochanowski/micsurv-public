library(micsurv)
poultry <- read.csv(system.file("extdata","europe_poultry","frequencies.csv",
                                package="micsurv",mustWork=TRUE))
poultry$year <- factor(poultry$year, levels=c(2014,2016))
poultry$bounds <- mic_to_interval(poultry$reading, panel=2^(1:6))
profiles <- data.frame(year=c("2014","2016"),host="Turkey",country="France")
adjusted <- compare_micsurv_dist(bounds ~ year + host + country, poultry, profiles,
                                count=n, by="year")
crude <- compare_micsurv_dist(bounds ~ year, poultry, profiles["year"], count=n, by="year")
poultry_table <- do.call(rbind, lapply(list(crude=crude,adjusted=adjusted), function(x) {
    x$table[x$table$profile==2L, c("family","ratio","ratio_low","ratio_high","MIC90",
        "MIC90_low","MIC90_high","MIC90_panel_fraction","MIC90_extrapolated",
        "reference_label","comparison_label","held_fixed","n_reference_profile",
        "n_comparison_profile","profile_support","ratio_status","ratio_ci_note",
        "turnbull_max_abs_difference")]
}))
q90 <- function(object, newdata) {
    do.call(rbind, lapply(object$models, function(m) {
        z <- mic_quantile_report(m,newdata,probs=.9)
        z[2L,c("frac_right","turnbull_left","turnbull_right","panel_status")]
    }))
}
poultry_table <- cbind(poultry_table, rbind(q90(crude,profiles["year"]),q90(adjusted,profiles)))
poultry_table$model <- rep(c("crude","adjusted"),each=3)
if (sys.nframe()==0L) print(poultry_table, row.names=FALSE)
