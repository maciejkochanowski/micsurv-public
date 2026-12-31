# Gentamicin MIC in retail E. coli, 2014 versus 2010 at fixed product and state.
library(micsurv)
counts <- read.csv(system.file("extdata", "narms_ecoli_gentamicin_2010_2014.csv",
                               package = "micsurv", mustWork = TRUE),
                   stringsAsFactors = FALSE)
stopifnot(all(counts$n > 0), sum(counts$n) == 2090)

# All three FDA plates used this gentamicin range. Retain the plate on each row.
grid <- c(.25, .5, 1, 2, 4, 8, 16)
panels <- list(CMV1AGNF = grid, CMV2AGNF = grid, CMV3AGNF = grid)
dat <- counts
dat$year_group <- factor(dat$year, levels = 2010:2014)
dat$product <- factor(dat$product_code, levels = c("GB", "PC"))
dat$state <- factor(dat$state)
imported <- import_mic_table(dat, panels, value = "MIC_mg_L", panel = "plate",
    operator = "operator", default_unit = "mg/L", source = "FDA", count = "n",
    by = c("plate", "year"))
stopifnot(nrow(imported$problems) == 0L)
dat <- imported$data

year_factor <- fit_micsurv(bounds ~ year_group + product + state, dat,
                           count = n, dist = "loglogistic")
annual_contrasts <- subset(tidy_micsurv(year_factor), startsWith(term, "year_group"))

# Predictions for ground beef bought in Georgia. Keep both adjustment variables fixed.
adjusted_profiles <- data.frame(year_group = c("2010", "2014"), product = "GB", state = "GA")
profile_report <- mic_quantile_report(year_factor, newdata = adjusted_profiles,
                                      probs = c(.5, .9))
adjusted_quantiles <- cbind(adjusted_profiles[profile_report$profile, , drop = FALSE],
                            profile_report)
rownames(adjusted_quantiles) <- NULL

if (sys.nframe() == 0L) {
    print(annual_contrasts[c("term", "fold_change", "conf.low", "conf.high", "log2_shift")],
          row.names = FALSE)
    print(adjusted_quantiles[c("year_group", "product", "state", "prob", "estimate",
                               "conf.low", "conf.high", "panel_status")], row.names = FALSE)
}
