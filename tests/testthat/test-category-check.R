category_fixture <- function(reverse=FALSE, expanded=FALSE, two_panels=FALSE) {
    d <- data.frame(arm=rep(c("a","b"),each=4),
        reading=rep(c("<=0.5","1","2",">2"),2),
        panel="P", n=c(40,20,20,20,10,20,35,35), site=rep(letters[1:4],2))
    panels <- list(P=c(.5,1,2))
    if (two_panels) {
        d$panel <- rep(c("P","Q"),4)
        d$reading[d$panel=="Q"] <- c("<=0.5","2","<=0.5","2")
        panels$Q <- c(.5,2)
    }
    if (expanded) {
        d <- d[rep(seq_len(nrow(d)), d$n),]
        d$n <- NULL
    }
    x <- import_mic_table(d,panels,"reading","panel",default_unit="mg/L",
        count=if (!expanded) "n")
    arms <- if (reverse) c("b","a") else c("a","b")
    mic_distribution_report(x,bounds~arm,data.frame(arm=arms),"Example","Drug",
        aft=FALSE,single_pair=TRUE)
}

test_that("the split reproduces the readings index and the resistant proportion", {
    r <- category_fixture()
    a <- mic_category_check(r, list(low=1, both=c(1,2)), n_boot=0L, seed=2L)
    # Proportions on the grid 0.5, 1, 2 are (40,20,20,20)% and (10,20,35,35)%.
    win <- .2*.4+.35*.6+.35*.8
    tie <- .4*.1+.2*.2+.2*.35+.2*.35
    expect_equal(a$table$index_readings, rep(win+tie/2, 2))
    expect_equal(a$table$index_readings[1], mic_order_index(r)$table$index)
    # One cut keeps half the difference in the proportion above it.
    expect_equal(a$table$index_categories[1], .5+(.7-.4)/2)
    for (k in 1:2) {
        w <- a$within$part[a$within$scheme==a$table$scheme[k]]
        expect_equal(a$table$index_readings[k]-.5,
                     (a$table$index_categories[k]-.5)+sum(w))
    }
    expect_equal(a$table$share_shown[1], (.65-.5)/(win+tie/2-.5))
    expect_equal(a$within$part[a$within$scheme=="low"], c((.2*.4-.2*.1)/2, 0))
    expect_equal(a$within$category[a$within$scheme=="both"], c("<=1","(1, 2]","> 2"))
    expect_equal(a$table, mic_category_check(category_fixture(expanded=TRUE),
        list(low=1, both=c(1,2)), n_boot=0L, seed=2L)$table)
    expect_output(print(a), "versus")
})

test_that("reversing the groups reflects every part of the split", {
    a <- mic_category_check(category_fixture(), 1, n_boot=0L)
    z <- mic_category_check(category_fixture(reverse=TRUE), 1, n_boot=0L)
    expect_equal(z$table$index_readings, 1-a$table$index_readings)
    expect_equal(z$table$index_categories, 1-a$table$index_categories)
    expect_equal(z$within$part, -a$within$part)
    # A ratio of two reflected differences is unchanged.
    expect_equal(z$table$share_shown, a$table$share_shown)
    expect_equal(z$planning$information_kept, a$planning$information_kept)
})

test_that("the planning share is the cube rule on the retained tabulation", {
    a <- mic_category_check(category_fixture(), 1, n_boot=0L)
    p <- c(50,40,55,55)/200
    q <- c(90,110)/200
    expect_equal(a$planning$information_kept, (1-sum(q^3))/(1-sum(p^3)))
    expect_equal(a$planning$isolates_equivalent, 200*a$planning$information_kept)
    expect_equal(a$planning$multiplier, 1/a$planning$information_kept)
    expect_equal(a$planning$readings_vs_exact, 1-sum(p^3))
    expect_equal(a$profile$concentration, c(.5,1,2))
    expect_equal(a$profile$share_shown[a$profile$concentration==1], a$table$share_shown)
    expect_equal(a$best, a$profile$concentration[which.max(a$profile$share_shown)])
})

test_that("a breakpoint is used only where the panel tests it", {
    r <- category_fixture(two_panels=TRUE)
    a <- mic_category_check(r, list(shared=2, mixed=c(1,2)), n_boot=0L)
    # Panel Q has no 1 mg/L well, so that cut is unavailable on the shared grid.
    expect_equal(a$table$untested, c("","1"))
    expect_equal(a$table$index_categories[1], a$table$index_categories[2])
    expect_equal(nrow(a$within[a$within$scheme=="mixed",]), 3L)
    # The parts of the categories a panel cannot separate stay on the lower label.
    expect_equal(a$within$part[a$within$scheme=="mixed"][2], 0)
    expect_error(mic_category_check(r, 8, n_boot=0L), "None of them is a breakpoint of scheme: 8")
})

test_that("limits come from isolates or clusters and a seed makes them repeatable", {
    r <- category_fixture()
    own <- mic_category_check(r, 1, n_boot=200L, seed=1L)
    expect_true(is.na(own$clusters))
    expect_true(own$table$categories_low < own$table$index_categories)
    expect_true(own$table$categories_high > own$table$index_categories)
    expect_error(mic_category_check(r, c(2,1), n_boot=0L), "increasing")
    expect_error(mic_category_check(r, 1, cluster=1:3, n_boot=0L), "match the analysis rows")
    expect_error(mic_category_check(r, 1, cluster="site", n_boot=50L), "at least 100")
    d <- r$analysis_data
    a <- mic_category_check(r, 1, cluster=d$site, n_boot=200L, seed=1L)
    b <- mic_category_check(r, 1, cluster=d$site, n_boot=200L, seed=1L)
    expect_equal(a$table, b$table)
    expect_true(a$table$categories_low < a$table$index_categories)
    expect_true(a$table$categories_high > a$table$index_categories)
    expect_equal(a$clusters, 4L)
    # The caller's stream is restored.
    set.seed(99); u <- runif(1)
    set.seed(99); invisible(mic_category_check(r, 1, cluster=d$site, n_boot=200L, seed=7L))
    expect_equal(runif(1), u)
})

test_that("the share of a difference that may be zero is withheld", {
    d <- data.frame(arm=rep(c("a","b"),each=3), reading=rep(c("<=0.5","1",">1"),2),
        panel="P", n=rep(10,6), site=rep(letters[1:3],2))
    x <- import_mic_table(d,list(P=c(.5,1)),"reading","panel",default_unit="mg/L",count="n")
    r <- mic_distribution_report(x,bounds~arm,data.frame(arm=c("a","b")),"Example","Drug",
        aft=FALSE,single_pair=TRUE)
    a <- mic_category_check(r, 1, cluster=d$site, n_boot=200L, seed=3L)
    expect_equal(a$table$index_readings, .5)
    expect_false(a$table$readings_differ)
    expect_true(is.na(a$table$share_shown))
    expect_false(a$table$readings_differ)
    expect_true(is.na(a$within$share[1]))
})

test_that("readings and categories are judged by the scan", {
    r <- category_fixture(expanded=TRUE)
    d <- r$analysis_data
    a <- mic_category_check(r, list(low=1, both=c(1,2), top=2), n_boot=0L, seed=5L)
    s <- mic_cutoff_scan(d$bounds, d$arm, breakpoint=c(1,2), seed=5L)
    expect_identical(a$table$p_readings, rep(s$p_value, 3))
    expect_identical(a$table$p_categories[c(1,3)], s$breakpoints$p_value)
    # two breakpoints pay for the choice between them, the whole plate for more
    expect_gte(a$table$p_categories[2], min(s$breakpoints$p_value))
    expect_equal(a$scan$statistic, s$table$statistic)
    expect_identical(a$table$readings_differ, a$table$p_readings < .05)
    expect_error(mic_category_check(r, 1, n_boot=0L, n_perm=100L), "at least 999")
    # a change in a small resistant fraction, which the ordering index passes over
    n <- c(150, 120, 25, 5, 150, 120, 10, 20)
    e <- data.frame(arm=rep(rep(c("a","b"),each=4), n), reading=rep(rep(c("<=0.5","1","2",">2"),2), n), panel="P")
    e$isolate <- seq_len(nrow(e))
    x <- import_mic_table(e, list(P=c(.5,1,2)), "reading", "panel", default_unit="mg/L")
    q <- mic_distribution_report(x, bounds~arm, data.frame(arm=c("a","b")), "Example", "Drug", aft=FALSE, single_pair=TRUE)
    z <- mic_category_check(q, 2, cluster="isolate", n_boot=200L, seed=5L)
    expect_true(z$table$readings_low < .5 && z$table$readings_high > .5)
    expect_true(z$table$readings_differ)
    expect_true(is.na(z$table$share_shown))
    # one isolate per cluster is no clustering: permutations, as in the scan
    expect_identical(z$table$p_readings, mic_cutoff_scan(x$data$bounds, e$arm, seed=5L)$p_value)
})

test_that("strata enter the scan of the category check as in mic_cutoff_scan", {
    n <- c(40, 30, 20, 10, 25, 30, 30, 15, 10, 20, 30, 40, 5, 15, 35, 45)
    e <- data.frame(arm=rep(rep(rep(c("a","b"),each=4),2), n), reading=rep(rep(c("<=0.5","1","2",">2"),4), n),
                    site=rep(rep(c("S","T"),each=8), n), panel="P")
    x <- import_mic_table(e, list(P=c(.5,1,2)), "reading", "panel", default_unit="mg/L")
    r <- mic_distribution_report(x, bounds~arm+site, data.frame(arm=c("a","b"), site="S"), "Example", "Drug",
                                 aft=FALSE, single_pair=TRUE)
    a <- mic_category_check(r, 1, n_boot=0L, seed=6L)
    s <- mic_cutoff_scan(x$data$bounds, e$arm, breakpoint=1, strata=e$site, seed=6L)
    expect_equal(a$scan$statistic, s$table$statistic)
    expect_equal(a$table$p_readings, s$p_value, tolerance=.2)
})

test_that("farms are not taken for a difference between groups", {
    # five farms a group; one farm of group b carries all the high readings
    e <- data.frame(arm=rep(c("a","b"),each=100), farm=rep(1:10, each=20), panel="P", reading="1")
    e$reading[rep(1:20, 10) %% 3 == 0] <- "<=0.5"
    e$reading[e$farm == 10] <- ">2"
    x <- import_mic_table(e, list(P=c(.5,1,2)), "reading", "panel", default_unit="mg/L")
    r <- mic_distribution_report(x, bounds~arm, data.frame(arm=c("a","b")), "Example", "Drug", aft=FALSE, single_pair=TRUE)
    single <- mic_category_check(r, 2, n_boot=0L, seed=1L)$table
    farms <- mic_category_check(r, 2, cluster="farm", n_boot=0L, seed=1L)$table
    expect_true(single$readings_differ && single$categories_differ)
    expect_false(farms$readings_differ || farms$categories_differ)
})
