# Source with micsurv loaded. Optional live comparator: icenReg.
read_fda <- function(){
    x <- read.csv(system.file("extdata","narms_ecoli_gentamicin_2014.csv",package="micsurv"))
    panel <- c(.25,.5,1,2,4,8,16)
    pos <- match(x$MIC_mg_L,panel)
    stopifnot(!anyNA(pos))
    lo <- c(0,head(panel,-1))[pos]
    lo[x$operator=="<="] <- 0
    lo[x$operator==">"] <- x$MIC_mg_L[x$operator==">"]
    hi <- ifelse(x$operator==">",Inf,x$MIC_mg_L)
    x$label <- paste0(ifelse(x$operator=="=","",x$operator),x$MIC_mg_L)
    x$group <- as.integer(x$product_code=="PC")
    x$L <- lo
    x$U <- hi
    x$panel <- rep(list(panel),nrow(x))
    x
}
mixed_panels <- function(){
    saved <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
    if (saved) previous <- get(".Random.seed",.GlobalEnv)
    on.exit(if (saved) assign(".Random.seed",previous,.GlobalEnv) else rm(".Random.seed",envir=.GlobalEnv))
    set.seed(24109)
    group <- rep(0:1,each=150)
    grids <- list(c(.25,.5,1,2,4,8),c(.5,2,4))
    latent <- 2^(group*.45 + .85*qlogis(runif(length(group))))
    pieces <- lapply(0:1,function(g) {
        v <- latent[group==g]
        panel <- grids[[g+1]]
        # Generate the known true observation interval independently of the parser.
        j <- findInterval(v,panel,left.open=TRUE)+1L
        label <- c(paste0("<=",panel[1]),as.character(panel[-1]),paste0(">",tail(panel,1)))[j]
        x <- data.frame(group=g,label=label,L=c(0,panel)[j],U=c(panel,Inf)[j],n=1)
        x$panel <- rep(list(panel),nrow(x))
        x
    })
    do.call(rbind,pieces)
}
benchmark <- function(d,case,compare_ic=TRUE){
    ix <- rep(seq_len(nrow(d)),d$n)
    expanded <- d[ix,,drop=FALSE]
    bounds <- mic_to_interval(expanded$label,panel=expanded$panel)
    stopifnot(all(bounds$left==expanded$L), all(bounds$right==expanded$U))
    # survival uses NA endpoints for one-sided censoring on log time.
    d$lo <- replace(d$L,d$L==0,NA_real_)
    d$hi <- replace(d$U,!is.finite(d$U),NA_real_)
    profiles <- data.frame(group=0:1)
    results <- lapply(c("loglogistic","lognormal","weibull"), function(dist) {
        model <- fit_micsurv(bounds ~ group,expanded,dist=dist)
        surv <- survival::survreg(survival::Surv(lo,hi,type="interval2")~group,
                                  data=d,weights=n,dist=dist)
        ic <- if (compare_ic) icenReg::ic_par(cbind(L,U) ~ group,data=d,weights=d$n,model="aft",
                              dist=if (dist=="lognormal") "lnorm" else dist)
        q <- predict_mic_quantiles(model,profiles)
        q_ic <- if (!compare_ic) rep(NA_real_,nrow(q)) else vapply(seq_len(nrow(q)),function(i) as.numeric(icenReg::getFitEsts(ic,
                    newdata=profiles[q$profile[i],,drop=FALSE],p=q$prob[i])),numeric(1))
        q_surv <- as.vector(t(predict(surv,profiles,type="quantile",p=c(.5,.9))))
        # Ratios of conditional medians compare both parameterisations on one scale.
        a <- c(q$estimate,tidy_micsurv(model)$fold_change)
        b <- c(q_ic,q_ic[3]/q_ic[1])
        cfit <- c(q_surv,exp(unname(coef(surv)["group"])))
        data.frame(cohort=case,n=sum(d$n),family=dist,
                   target=c("MIC50_A","MIC90_A","MIC50_B","MIC90_B","ratio_B_A"),
                   micsurv=a,survival=cfit,icenReg=b,abs_diff_survival=abs(a-cfit),
                   abs_diff_icenReg=abs(a-b))
    })
    do.call(rbind,results)
}

reference_estimates <- function(compare_ic=TRUE) {
    rbind(benchmark(read_fda(),"NARMS2014",compare_ic),benchmark(mixed_panels(),"mixed_panels",compare_ic))
}
