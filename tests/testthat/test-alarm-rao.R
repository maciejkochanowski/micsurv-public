rao_example <- function(short=FALSE) {
    counts <- if (short)
        list(c(8,9,21,20,8,5,4),c(3,9,12,27,12,5,7),c(25,26,20,4),c(27,22,18,8)) else
        list(c(6,14,21,14,14,6,0),c(1,8,21,24,14,5,2),
             c(6,10,18,22,11,8,0),c(6,9,17,17,16,6,4))
    panels <- list(A=2^(-2:3),B=if(short) 2^c(-1,1,3) else 2^(-2:3))
    dat <- do.call(rbind,lapply(1:4,function(i) {
        kind <- if (i<3) "A" else "B"
        x <- panels[[kind]]
        data.frame(arm=kind,stratum=if (i%%2) "a" else "b",panel=kind,
            mic=c(paste0("<=",x[1]),as.character(x[-1]),paste0(">",max(x))),n=counts[[i]])
    }))
    d <- import_mic_table(dat[dat$n>0,],panels,"mic","panel",default_unit="mg/L",count="n")
    mic_contrast_report(d,bounds~arm+stratum,data.frame(arm=c("A","B"),stratum="a"),
        "Example","Drug",single_pair=TRUE,uncertainty="model")
}

test_that("the optional 2 by 2 screen preserves certificates and checks all three components",{
    set.seed(192)
    old <- .Random.seed
    x <- rao_example()
    a <- mic_panel_audit(x,decompose=TRUE)
    b <- mic_panel_audit(x,decompose=TRUE,rao=TRUE,seed=11)
    expect_identical(old,.Random.seed)
    expect_null(a$rao)
    expect_identical(a$certificate,b$certificate)
    expect_identical(a$diagnostics,b$diagnostics)
    expect_identical(b$rao$status,"available")
    expect_equal(min(b$rao$component_tails),.15758180802516256,tolerance=1e-7)
    expect_equal(b$rao$p.value,(b$rao$exceedances+1)/1000)
    expect_equal(b$rao$alert,b$rao$p.value<=.04)
    expect_identical(b$rao,mic_panel_audit(x,rao=TRUE,seed=11)$rao)
    expect_output(print(b),"Rao")
    short <- mic_panel_audit(rao_example(TRUE),rao=TRUE,seed=12)
    expect_identical(short$rao$status,"available")
    expect_equal(min(short$rao$component_tails),.00080789848955,tolerance=1e-7)
    expect_true(short$rao$short)
    expect_true(short$rao$alert)
    expect_error(mic_panel_audit(x,rao=1),"rao")
    expect_error(mic_panel_audit(x,rao=TRUE,seed=-1),"seed")
})

test_that("out-of-scope designs retain the ordinary compatibility audit",{
    x <- rao_example()
    x$comparison$frequency[1] <- x$comparison$frequency[1]+1
    a <- mic_panel_audit(x,rao=TRUE)
    expect_identical(a$rao$status,"ineligible")
    expect_match(a$rao$reason,"15 or 75")
    expect_equal(nrow(a$summary),3)
    x <- rao_example()
    x$analysis_data$bounds$left[2] <- 0
    expect_match(mic_panel_audit(x,rao=TRUE)$rao$reason,"category")
    x <- rao_example()
    x$design$panels$B <- x$design$panels$B*2
    expect_match(mic_panel_audit(x,rao=TRUE)$rao$reason,"geometry")
})
