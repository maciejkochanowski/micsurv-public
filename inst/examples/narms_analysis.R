# FDA Retail Meats, 2014. Each input row is one MIC frequency cell.
library(micsurv)
narms_counts <- read.csv(system.file("extdata","narms_ecoli_gentamicin_2014.csv",
                                     package="micsurv",mustWork=TRUE))
panels <- list(CMV3AGNF=c(.25,.5,1,2,4,8,16))
imported <- import_mic_table(narms_counts,panels,value="MIC_mg_L",panel="plate",
                             operator="operator",default_unit="mg/L",source="FDA",
                             count="n",by=c("plate","year","product_code"))
stopifnot(nrow(imported$problems)==0)
cohort <- imported$data
cohort$product <- factor(cohort$product_code,levels=c("GB","PC"))
profiles <- data.frame(product=factor(c("GB","PC"),levels=levels(cohort$product)))
comparison <- compare_micsurv_dist(bounds~product,cohort,profiles,count=n,by="product")
stopifnot(all(comparison$table$fit_status=="ok"))
models <- comparison$models
families <- names(models)
primary <- models[["loglogistic"]]
effects <- tidy_micsurv(primary)
q <- predict_mic_quantiles(primary,profiles)
quantiles <- data.frame(product_code=profiles$product[q$profile],q,row.names=NULL)
diagnosis <- comparison$diagnostics[["loglogistic"]]
sensitivity <- subset(comparison$table,profile==1L,
                      select=c(family,n,AIC,BIC,ratio,ratio_low,ratio_high))
names(sensitivity)[5:7] <- c("ratio_PC_GB","low","high")
print(imported$summary,row.names=FALSE)
print(comparison$table[c("family","profile","ratio","MIC90","MIC90_low","MIC90_high",
                         "MIC90_extrapolated","turnbull_max_abs_difference")],row.names=FALSE)
