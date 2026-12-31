contrast_fixture <- function(shifts=c(-1,-1,-1,4)) {
    d <- expand.grid(lab=seq_along(shifts), group=c("A","B"), k=0:3,
                     KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
    d$mic <- 2^(d$k + shifts[d$lab]*(d$group=="B"))
    d
}

test_that("delete-lab t limits match direct survreg refits for a two-group contrast", {
    d <- contrast_fixture()
    m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group, d, dist="lognormal",
                     cluster=lab)
    p <- data.frame(group=c("B","A"))
    res <- cluster_contrast(m,p,c(2,1),group="group",
                            uncertainty=c("cluster_jackknife_t","model"))
    z <- res$table[1,]
    loo <- vapply(unique(d$lab),function(g) {
        f <- survival::survreg(survival::Surv(mic/2,mic,type="interval2")~group,
                               data=d[d$lab!=g,],dist="lognormal")
        unname(stats::coef(f)["groupB"])
    },numeric(1))
    theta <- unname(stats::coef(m)["groupB"])
    s <- sqrt(3/4*sum((loo-mean(loo))^2))
    ends <- theta + c(-1,1)*stats::qt(.975,3)*s
    expect_equal(res$deletions$estimate,loo,tolerance=1e-6)
    expect_equal(z$estimate,theta)
    expect_equal(z$std.error,s,tolerance=1e-6)
    expect_equal(c(z$conf.low,z$conf.high),exp(ends),tolerance=1e-6)
    expect_equal(c(z$log2.low,z$log2.high),ends/log(2),tolerance=1e-6)
    expect_equal(c(z$n_clusters,z$n_reference_clusters,z$n_comparison_clusters,z$n_shared_clusters),
                 rep(4L,4L))
    expect_identical(z$status,"ok")
    expect_identical(z$df,3L)
    expect_equal(z$direction_changes,1L)
    expect_identical(z$largest_influence_clusters,"4")
    expect_equal(res$influence$cluster,"4")
    expect_equal(z$max_abs_change_log2,abs(loo[4]-theta)/log(2),tolerance=1e-6)
    expect_equal(z$largest_change_log2,(loo[4]-theta)/log(2),tolerance=1e-6)
    expect_equal(z$ratio_after_largest,exp(loo[4]),tolerance=1e-6)
    expect_match(z$largest_influence_details,"4: ")
    expect_equal(c(z$min_deletion_ratio,z$max_deletion_ratio),range(exp(loo)),tolerance=1e-6)
    expect_equal(res$table$method,c("cluster_jackknife_t","model"))
    expect_identical(cluster_contrast(m,p,uncertainty="cluster_bootstrap")$table$status,"too_few_refits")
    expect_identical(cluster_contrast(m,p)$table$method,"cluster_cr2")
    expect_error(cluster_contrast(m,p,contrast=c(1,1)),"distinct row indices")
    expect_error(cluster_contrast(m,p,group="lab"),"fitted predictor")
})

test_that("absent nuisance levels and nonestimable targets are distinguished", {
    d <- contrast_fixture()
    extra <- d[d$lab==1 & d$group=="A",]
    extra$group <- "C"
    d <- rbind(d,extra)
    # Make the level that disappears the reference level of the fitted factor.
    d$group <- factor(d$group,levels=c("C","B","A"))
    m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group, d, dist="lognormal",
                     cluster=lab)
    p <- data.frame(group=c("A","B","C"))
    kept <- cluster_contrast(m,p,group="group",uncertainty="cluster_jackknife_t")
    expect_identical(kept$table$status,"ok")
    remaining <- droplevels(d[d$lab!=1,])
    remaining$group <- stats::relevel(remaining$group,"A")
    reference <- survival::survreg(survival::Surv(mic/2,mic,type="interval2")~group,
                                   remaining,dist="lognormal")
    expect_equal(kept$deletions$estimate[1],unname(stats::coef(reference)["groupB"]),
                 tolerance=1e-6)
    lost <- cluster_contrast(m,p,c(1,3),"group","cluster_jackknife_t")
    expect_equal(lost$table$n_comparison_clusters,1L)
    expect_equal(lost$table$n_shared_clusters,1L)
    expect_identical(lost$deletions$status[1],"nonestimable")
    expect_true(is.na(lost$deletions$direction_changed[1]))
    expect_true(is.na(lost$table$conf.low))
    expect_identical(lost$table$n_successful,3L)
    expect_identical(lost$table$status,"unreplicated")
})

test_that("frequency cells agree with expanded rows and bootstrap default", {
    d <- contrast_fixture()
    d$n <- ifelse(d$k==1,3L,1L)
    m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group, d, dist="lognormal",
                     cluster=lab, count=n, n_boot=12, seed=982)
    expanded <- d[rep(seq_len(nrow(d)),d$n),]
    one <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,expanded,
                       cluster=lab, dist="lognormal")
    p <- data.frame(group=c("A","B"))
    result <- cluster_contrast(m,p)
    reference <- tidy_micsurv(m)
    expect_identical(result$table$method, "cluster_bootstrap")
    expect_equal(result$table$conf.low,reference$conf.low)
    expect_equal(result$table$conf.high,reference$conf.high)
    expect_equal(result$deletions$estimate,cluster_contrast(one,p)$deletions$estimate,
                 tolerance=1e-6)
    expect_identical(result$table$n_reference_clusters,4L)
    expect_equal(result$table$deletions_failed,0L)
})

test_that("degenerate, unclustered, and single-cluster comparisons retain diagnostics", {
    d <- contrast_fixture(rep(1,4))
    m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,d,cluster=lab)
    p <- data.frame(group=c("A","B"))
    fixed <- cluster_contrast(m,p,uncertainty="cluster_jackknife_t")
    expect_identical(fixed$table$status,"degenerate_draws")
    expect_true(is.na(fixed$table$conf.high))
    expect_true(all(fixed$deletions$largest_influence))
    expect_equal(nrow(fixed$influence),4L)
    m$bootstrap$design <- NULL
    expect_equal(cluster_contrast(m,p,uncertainty="cluster_jackknife_t")$table,fixed$table)
    single <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,d[d$lab==1,],cluster=lab)
    expect_equal(cluster_contrast(single,p,uncertainty="cluster_jackknife_t")$deletions$status,
                 "nonestimable")
    independent <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,d)
    out <- cluster_contrast(independent,p,group="group",uncertainty=c("model","cluster_jackknife_t"))
    expect_equal(out$table$status,c("ok","no_cluster_id"))
    expect_equal(nrow(out$deletions),0L)
})

test_that("a returned bootstrap CI carries its coverage caution into reports and CSV", {
    d <- contrast_fixture()
    m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,d,dist="lognormal",
                     cluster=lab,n_boot=30,seed=102)
    profiles <- data.frame(group=c("A","B"))
    tab <- cluster_contrast(m,profiles)$table
    effects <- tidy_micsurv(m)
    expect_identical(tab$status,"ok")
    expect_equal(tab$n_clusters,4)
    expect_equal(tab$n_contributing,4)
    expect_equal(tab$conf.low,effects$conf.low)
    expect_equal(tab$conf.high,effects$conf.high)
    expect_match(tab$ci_note,"percentile bootstrap coverage can be well below nominal")
    expect_identical(effects$ci_note,tab$ci_note)
    expect_identical(summary(m)$effects$ci_note,tab$ci_note)
    expect_match(gsub("\\s+"," ",paste(capture.output(print(summary(m))),collapse=" ")),
                 "So few units bear on this comparison that the interval can be too narrow")
    path <- tempfile(fileext=".csv")
    on.exit(unlink(path))
    utils::write.csv(tab,path,row.names=FALSE)
    csv <- utils::read.csv(path)
    expect_identical(csv$ci_note,tab$ci_note)
    expect_equal(csv$n_clusters,tab$n_clusters)
    expect_equal(csv$conf.level,.95)
    cmp <- compare_micsurv_dist(mic_to_interval(mic,dilution_factor=2)~group,
                                d,profiles,cluster=lab,n_boot=30,seed=102)$table
    expect_true(all(cmp$n_shared_clusters==4L))
    expect_true(all(cmp$ratio_ci_note==tab$ci_note))
    expect_equal(cmp$ratio_low[cmp$family=="lognormal"],rep(tab$conf.low,2L))
})

test_that("rare-group notes follow support, method and interval availability", {
    d <- contrast_fixture(c(-1,1,0,2,1,-1,2,-2))
    p <- data.frame(group=c("A","B"))
    fit_rare <- function(k) {
        data <- d[d$group=="A" | d$lab<=k,]
        fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,data,
                    dist="lognormal",cluster=lab)
    }
    tab <- cluster_contrast(fit_rare(2),p,uncertainty=c("cluster_jackknife_t","model"),
                            conf.level=.90)$table
    expect_equal(tab$n_clusters,c(8,8))
    expect_equal(tab$n_comparison_clusters,c(2,2))
    expect_equal(tab$n_shared_clusters,c(2,2))
    expect_equal(tab$status,c("ok","ok"))
    expect_true(all(is.finite(tab$conf.high)))
    expect_equal(tab$conf.level,c(.90,.90))
    expect_match(tab$ci_note[1],"every deletion")
    expect_match(tab$ci_note[2],"independent observations")
    unavailable <- cluster_contrast(fit_rare(1),p,uncertainty="cluster_jackknife_t")$table
    expect_identical(unavailable$status,"unreplicated")
    expect_true(is.na(unavailable$conf.low) && is.finite(unavailable$ratio))
    expect_match(unavailable$ci_note,unavailable$reason,fixed=TRUE)
    reversed <- cluster_contrast(fit_rare(2),p,contrast=2:1,uncertainty="cluster_jackknife_t")$table
    expect_identical(reversed$ci_note,tab$ci_note[1])
    wide <- cluster_contrast(fit_rare(8),p,uncertainty="cluster_jackknife_t")$table
    expect_false(grepl("at most two|so few",wide$ci_note))
})

test_that("failed deletions stay attributable to entire clusters", {
    d <- contrast_fixture()
    d <- d[d$group=="A" | d$lab==1,]
    m <- fit_micsurv(mic_to_interval(mic,dilution_factor=2)~group,d,cluster=lab)
    z <- cluster_contrast(m,data.frame(group=c("A","B")),uncertainty="cluster_jackknife_t")
    expect_equal(z$table$n_shared_clusters,1L)
    expect_equal(z$table$deletions_failed,1L)
    expect_equal(z$failures$cluster,"1")
    expect_equal(z$failures$stage,"deletion")
    expect_equal(z$failures$reason,z$deletions$reason[1])
    expect_equal(z$deletions$n_omitted,c(8,4,4,4))
    expect_equal(z$deletions$shared,c(TRUE,FALSE,FALSE,FALSE))
})
