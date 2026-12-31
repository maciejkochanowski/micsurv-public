# Rscript cluster_validation.R destination [trials per design] [resamples] [cores]
args <- commandArgs(trailingOnly=TRUE)
if (!length(args)) stop("Supply an output directory.")
arg_int <- function(i,default) if(length(args)>=i) as.integer(args[i]) else default
N <- arg_int(2,120L)
B <- arg_int(3,199L)
cores <- arg_int(4,1L)
stopifnot(N>=2,B>=2,cores>=1)
library(micsurv)
standard_icc <- .55^2/(.55^2+.7^2)
schemes <- data.frame(
    scenario=c("nested_2","crossed_4","nested_8","partial_8","crossed_12",
               "crossed_12_icc0","crossed_12_icc60","partial_24_icc60","rare_8"),
    labs=c(2,4,8,8,12,12,12,24,8),
    design=c("nested","crossed","nested","partial","crossed","crossed","crossed","partial","rare"),
    icc=c(rep(standard_icc,5),0,.6,.6,standard_icc),
    min_size=c(rep(14L,5),8L,8L,8L,8L),max_size=c(rep(28L,5),48L,48L,48L,48L))
tasks <- expand.grid(s=seq_len(nrow(schemes)),run=seq_len(N))
simulate <- function(i) {
    task <- tasks[i,]
    scheme <- schemes[task$s,]
    # The first five designs keep the seeds and parameters of the 0.2.1 study.
    data_seed <- 800000 + 1000*task$s + task$run
    boot_seed <- 700000 + 1000*task$s + task$run
    set.seed(data_seed)
    sizes <- sample(scheme$min_size:scheme$max_size,scheme$labs,replace=TRUE)
    id <- rep(seq_len(scheme$labs),sizes)
    within <- ave(seq_along(id),id,FUN=seq_along)
    g <- (id-1L) %% 2L
    paired <- scheme$design=="crossed" | (scheme$design=="partial" & id<=scheme$labs/2L)
    g[paired] <- within[paired] %% 2L
    if (scheme$design=="rare") {
        # Only one or two independently sampled laboratories can observe product B.
        selected <- sample.int(scheme$labs,sample.int(2L,1L))
        g <- as.integer(id %in% selected & within %% 2L==0L)
    }
    u <- rnorm(scheme$labs,sd=.7*sqrt(scheme$icc/(1-scheme$icc)))
    latent <- 2^(u[id]+.5*g+rnorm(length(id),sd=.7))
    grid <- 2^(-3:3)
    labels <- c("<=0.125",as.character(grid[-1L]),">8")
    d <- data.frame(group=g,lab=id,mic=labels[findInterval(latent,grid,left.open=TRUE)+1L])
    ans <- tryCatch({
        m <- suppressWarnings(fit_micsurv(mic_to_interval(mic,panel=grid)~group,d,dist="lognormal",
                                         cluster=lab,n_boot=B,seed=boot_seed))
        e <- tidy_micsurv(m)
        data.frame(status=e$status,shift=e$log2_shift,lower=e$log2.low,upper=e$log2.high,
                   successes=e$n_successful,detail=e$failure_reasons)
    },error=function(e) data.frame(status="fit_failed",shift=NA_real_,lower=NA_real_,
                                   upper=NA_real_,successes=NA_integer_,detail=conditionMessage(e)))
    data.frame(scenario=scheme$scenario,run=task$run,n_labs=scheme$labs,icc=scheme$icc,
               n_obs=length(id),smallest_lab=min(sizes),largest_lab=max(sizes),
               labs_with_B=length(unique(id[g==1])),data_seed=data_seed,boot_seed=boot_seed,ans)
}
runs <- if (cores==1L || .Platform$OS.type=="windows")
    lapply(seq_len(nrow(tasks)),simulate) else
    parallel::mclapply(seq_len(nrow(tasks)),simulate,mc.cores=cores,mc.set.seed=FALSE)
stopifnot(all(vapply(runs,is.data.frame,logical(1))))
runs <- do.call(rbind,runs)
res <- do.call(rbind,lapply(split(runs,runs$scenario),function(v) {
    ok <- is.finite(v$lower) & is.finite(v$upper)
    K <- sum(ok)
    M <- nrow(v)
    covered <- sum(v$lower[ok]<=.5 & v$upper[ok]>=.5)
    conditional <- if (K) covered/K else NA_real_
    # Exact Monte Carlo intervals retain uncertainty even at 0/M and M/M.
    ci <- function(k,n) if (n) as.numeric(stats::binom.test(k,n)$conf.int) else c(NA_real_,NA_real_)
    conditional_ci <- ci(covered,K)
    missing_ci <- ci(M-K,M)
    data.frame(scenario=v$scenario[1],labs=v$n_labs[1],icc=v$icc[1],simulations=M,resamples=B,
               available=K,unavailable=M-K,covered=covered,fit_failed=sum(v$status=="fit_failed"),
               availability=K/M,unavailable_fraction=(M-K)/M,unavailable_mc_low=missing_ci[1],
               unavailable_mc_high=missing_ci[2],conditional_coverage=conditional,
               coverage_mc_low=conditional_ci[1],coverage_mc_high=conditional_ci[2],
               coverage_mcse=if (K) sqrt(conditional*(1-conditional)/K) else NA_real_,
               available_and_cover=covered/M,mean_width=if (K) mean(v$upper[ok]-v$lower[ok]) else NA_real_)
}))
dir.create(args[1],showWarnings=FALSE,recursive=TRUE)
write.csv(runs,file.path(args[1],"cluster_runs.csv"),row.names=FALSE)
write.csv(res,file.path(args[1],"cluster_validation.csv"),row.names=FALSE)
write.csv(schemes,file.path(args[1],"designs.csv"),row.names=FALSE)
print(res[c("scenario","simulations","unavailable","covered","conditional_coverage","available_and_cover")],row.names=FALSE)
