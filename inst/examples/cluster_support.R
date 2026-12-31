# Run after library installation; all objects below are reproducible offline.
library(micsurv)
grid <- 2^(-2:4)
d <- data.frame(product=rep(c("a","b"),each=14),lab=rep(1:2,each=14),
                mic=rep(c("<=0.25","0.5","0.5","1","1","2",">16"),4))
d$mic[20:21] <- "2"
# 53 failed refits are expected for this deliberately confounded design.
nested <- fit_micsurv(mic_to_interval(mic,panel=grid)~product,d,cluster=lab,n_boot=100,seed=30)
crossed_data <- do.call(rbind,lapply(1:5,function(j) transform(d,lab=paste0("L",j))))
crossed_data <- crossed_data[-c(2,35,69,82,130),]
crossed <- fit_micsurv(mic_to_interval(mic,panel=grid)~product,crossed_data,
                       cluster=lab,n_boot=100,seed=30)
effect_fields <- c("term","fold_change","conf.low","conf.high","method","status",
                   "n_clusters","n_contributing","n_essential","n_requested","n_successful","reason")
print(summary(nested)$effects[,effect_fields],row.names=FALSE)
print(summary(crossed)$effects[,effect_fields],row.names=FALSE)
print(nested$bootstrap$group_counts$product)
print(crossed$bootstrap$group_counts$product)
# The condition is expected. Its message describes the scale-identification problem.
flat <- data.frame(g=factor(rep(1:3,each=20)),m=rep(c(1,2,4),each=20))
boundary <- tryCatch(fit_micsurv(mic_to_interval(m,dilution_factor=2)~g,flat),
                     micsurv_scale_boundary=identity)
stopifnot(inherits(boundary,"micsurv_scale_boundary"))
message(conditionMessage(boundary))
flat$m[41:46] <- c(1,1,2,4,8,8)
dispersed <- fit_micsurv(mic_to_interval(m,dilution_factor=2)~g,flat)
print(dispersed$scale)
