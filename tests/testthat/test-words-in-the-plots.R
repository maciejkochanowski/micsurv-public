drawn <- function(draw) {
    f <- tempfile(fileext=".pdf"); on.exit(unlink(f))
    grDevices::pdf(f,width=9,height=6,compress=FALSE,useKerning=FALSE)
    usr <- tryCatch({draw(); graphics::par("usr")},finally=grDevices::dev.off())
    list(text=paste(grep(" Tj$",readLines(f,warn=FALSE),value=TRUE,useBytes=TRUE),collapse="\n"),usr=usr)
}
plot_example <- function() {
    d <- data.frame(year=rep(2011:2012,each=4),plate="A",MIC=rep(c("<=1","2","4",">4"),2),
                    n=c(300,60,30,10,250,90,45,15))
    import_mic_table(d,list(A=c(1,2,4)),"MIC","plate",default_unit="mg/L",count="n")
}

test_that("the plot of a review speaks of isolates and shows the differences at a readable scale",{
    r <- mic_review(plot_example(),bounds~year,data.frame(year=2011:2012),"Species","Drug",single_pair=TRUE,aft=FALSE)
    p <- drawn(function() plot(r,view="thresholds"))
    t <- r$report$distribution$table
    expect_true(p$usr[3]<100*min(t$ci_lower) && p$usr[4]>100*max(t$ci_upper))
    expect_lt(p$usr[4]-p$usr[3],2.2*max(abs(100*c(t$ci_lower,t$ci_upper))))
    expect_match(p$text,"isolates with a higher MIC",fixed=TRUE)
    expect_false(grepl("xceedance|threshold",p$text))
})

test_that("one concentration is written in the singular and many plates as their number",{
    plates <- list("first plate"=c(1,4),"second plate"=c(2,4),"third plate"=c(.5,4),"fourth plate"=c(4,8))
    d <- expand.grid(MIC=c("low",">"),plate=names(plates),year=2011:2012,stringsAsFactors=FALSE)
    ends <- vapply(plates[d$plate],range,numeric(2))
    d$MIC <- ifelse(d$MIC=="low",paste0("<=",ends[1L,]),paste0(">",ends[2L,])); d$n <- rep(c(30,10),8)
    x <- import_mic_table(d,plates,"MIC","plate",default_unit="mg/L",count="n")
    r <- mic_review(x,bounds~year,data.frame(year=2011:2012),"Species","Drug",single_pair=TRUE,aft=FALSE)
    p <- drawn(function() plot(r,view="decision"))$text
    expect_match(p,"1 shared concentration",fixed=TRUE)
    expect_false(grepl("1 shared concentrations",p,fixed=TRUE))
    expect_match(drawn(function() plot(mic_geometry(r)))$text,"at 1 concentration =",fixed=TRUE)
    p <- drawn(function() plot(mic_geometry(r),view="trajectory"))$text
    expect_match(p,"4 plates",fixed=TRUE)
    expect_false(grepl("second plate",p,fixed=TRUE))
})
