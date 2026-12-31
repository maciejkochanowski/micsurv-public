# The lower streptomycin well changed from 32 to 2 mg/L.
library(micsurv)
x <- read.csv(system.file("extdata","narms_ecoli_streptomycin.csv",package="micsurv",
                          mustWork=TRUE))
panels <- list(CMV1AGNF=c(32,64), CMV3AGNF=2^(1:6))
imported <- import_mic_table(x,panels,value="MIC_mg_L",panel="plate",operator="operator",
                           default_unit="mg/L",source="FDA",count="n",by=c("year","plate"))
stopifnot(nrow(imported$problems)==0)
d <- imported$data
d$year <- factor(d$year)
profile <- data.frame(year=c("2010","2014"),product_code="GB",state="GA")
streptomycin <- compare_micsurv_dist(bounds~year+product_code+state,d,profile,count=n,by="year")
panel_change_table <- streptomycin$table[streptomycin$table$profile==2L,
    c("family","ratio","ratio_low","ratio_high","ratio_status","n_reference_profile",
      "n_comparison_profile","profile_support","turnbull_max_abs_difference")]
if (sys.nframe()==0L) print(panel_change_table,row.names=FALSE)
