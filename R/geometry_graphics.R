# Display the stored estimates and error family. A concentration filter never
# reweights the sample or changes the set used to evaluate a distance.
geo_subset <- function(z,threshold) {
    if (is.null(threshold)) return(z)
    if (!is_numeric_vector(threshold) || length(threshold)!=1L ||
        !threshold %in% z$threshold)
        stop("Choose one threshold from the stored grid, in mg/L.",call.=FALSE)
    z[z$threshold==threshold,,drop=FALSE]
}

geo_number <- function(a,k=3) {
    ans <- sprintf("%.*f",k,a)
    small <- !is.na(a) & a!=0 & abs(a)<.5*10^-k
    ans[small] <- sprintf("%.2g",a[small])
    ans[is.na(a)] <- "-"
    ans
}

geo_range <- function(lo,hi,k=3) {
    a <- geo_number(lo,k)
    ifelse(is.na(lo) | is.na(hi),"-",
           ifelse(lo==hi,a,paste0("[",a,", ",geo_number(hi,k),"]")))
}

geo_reading <- function(t,level) {
    result <- ifelse(t$direction=="unavailable",
        "No limits are available, because this concentration was not among those of the review.",
        paste0(format(100*level),"% limits ",mdc_ends(100*t$ci_lower,100*t$ci_upper)," percentage points: ",
            ifelse(t$direction=="unresolved","they include no change.",
                   ifelse(t$direction=="increase","an increase.","a decrease."))))
    paste0(if (length(unique(t$grid))>1L) paste0("Grid ",t$grid,". "),"Above ",t$threshold," mg/L: ",
        mdc_share(t$reference_lower,t$reference_upper)," of the isolates in ",t$reference," and ",
        mdc_share(t$comparison_lower,t$comparison_upper)," in ",t$comparison,
        ", a change of ",mdc_span(100*t$delta_lower,100*t$delta_upper,TRUE)," percentage points. ",result)
}

summary.mic_geometry <- function(object,...,threshold=NULL) {
    if (length(list(...))) stop("Specify threshold by name.",call.=FALSE)
    t <- geo_subset(object$thresholds,threshold)
    d <- object$distances
    d <- d[d$grid %in% t$grid,,drop=FALSE]
    statement <- if (!is.null(threshold)) geo_reading(t,object$conf.level) else mdc_answer(t)
    structure(list(organism=object$organism,antibiotic=object$antibiotic,
        conf.level=object$conf.level,weighting=object$weighting,
        standardize=object$standardize,support=object$support,standard=object$standard,design=object$design,
        thresholds=t,distances=d,statement=statement,warnings=object$warnings,
        diagnostics=object$diagnostics,selected=threshold),class="summary.mic_geometry")
}

print.mic_geometry <- function(x,...) {
    print(summary(x),...)
    invisible(x)
}

# The number of concentrations and pairs that share the error of the limits, whatever is shown
geo_family <- function(x) {
    u <- x$diagnostics
    cuts <- unique(unlist(lapply(u$budgets,function(b) b$threshold)))
    if (!length(cuts)) cuts <- unique(x$thresholds$threshold)
    mdc_family_note(x$conf.level,length(cuts),nrow(unique(x$distances[c("reference","comparison")])),
        if (is.null(u$n_intervals)) 0L else u$n_intervals,isTRUE(u$both))
}

# What the shared grid leaves out, or NULL when it holds every tested concentration
geo_left_out <- function(x) {
    g <- x$diagnostics$grids
    all <- x$diagnostics$tested
    if (!identical(names(g),"shared") || is.null(all)) return(NULL)
    left <- mdc_left_out(all,g$shared)
    if (!is.null(left)) paste(left,"grid = \"both\" compares every tested concentration.")
}

print.summary.mic_geometry <- function(x,...) {
    t <- x$thresholds
    d <- x$distances
    u <- x$diagnostics
    mdc_say(x$organism," / ",x$antibiotic,": MICs in ",mdc_list(x$design$period))
    for (s in utils::head(x$statement,16L)) mdc_say(s)
    if (length(x$statement)>16L) mdc_say(length(x$statement)-16L," more sentences are not printed.")
    if (!is.null(left <- geo_left_out(x))) mdc_say(left)
    mdc_say(geo_family(x))
    # Rows with a shown change are printed wherever they stand; the first others fill the space.
    grids <- length(unique(t$grid))>1L
    show_rows <- function(z,keep=rep(FALSE,nrow(z))) {
        if (!grids) z$grid <- NULL
        i <- c(which(keep),which(!keep))
        i <- sort(utils::head(i,max(16L,sum(keep))))
        print(z[i,,drop=FALSE],row.names=FALSE,...)
        left <- nrow(z)-length(i)
        if (left>0L) mdc_say(left," of the ",nrow(z)," rows ",if (left==1L) "is" else "are"," not printed",
            if (any(names(z)=="change")) paste0("; none of them shows a change"),".")
    }
    cat("\nPercentage of isolates above each concentration\n")
    show_rows(data.frame(from=t$reference,to=t$comparison,grid=t$grid,above_mg_L=t$threshold,
        from_pct=paste0(mdc_span(100*t$reference_lower,100*t$reference_upper),"%"),
        to_pct=paste0(mdc_span(100*t$comparison_lower,100*t$comparison_upper),"%"),
        change_pp=mdc_span(100*t$delta_lower,100*t$delta_upper,TRUE),
        limits_pp=ifelse(is.na(t$ci_lower),"-",mdc_ends(100*t$ci_lower,100*t$ci_upper)),change=mdc_result(t$direction)),
        # the largest measured change is named above, so its row is printed too
        t$direction %in% c("increase","decrease") | seq_len(nrow(t))==which.max(abs(t$delta_lower+t$delta_upper)))
    mdc_say("change_pp: to minus from, in percentage points; limits_pp: its limits.",
        if (any(t$delta_lower!=t$delta_upper)) " A range stands where the plates do not decide on which side of the concentration an isolate lies.")
    cat("\nHow far apart the whole distributions are\n")
    span <- function(lo,hi) ifelse(is.na(lo) | is.na(hi),"none",ifelse(sprintf("%.2f",lo)==sprintf("%.2f",hi),
        sprintf("%.2f",lo),sprintf("%.2f to %.2f",lo,hi)))
    show_rows(data.frame(from=d$reference,to=d$comparison,grid=d$grid,concentrations=d$J,
        mean_steps=span(d$lower,d$upper),limits=span(d$ci_lower,d$ci_upper),
        largest_change_pp=ifelse(is.na(d$D),"-",mdc_value(100*d$D))),!is.na(d$ci_lower) & d$ci_lower>0)
    mdc_say("mean_steps: by how many steps between the compared concentrations the isolates would have to move, on average, ",
        "to turn one distribution into the other. It has no direction and is compared only between rows with the same concentrations.")
    cat("\nThe groups\n")
    g <- x$design
    out <- data.frame(group=g$period,isolates=g$n)
    # the units are the isolates unless the user named a column
    if (!is.null(u$cluster) || any(g$units!=g$n)) out[[if (is.null(u$cluster)) "independent_units" else u$cluster]] <- g$units
    out$plate <- g$panel
    if (anyNA(g$excluded) || any(g$excluded>0)) out$left_out <- ifelse(is.na(g$excluded),"-",as.character(g$excluded))
    show_rows(out)
    note <- mdc_weight_note(u$strata,x$weighting,if (any(grepl("overlap weights",x$warnings,fixed=TRUE))) "overlap" else "strata",u$cluster)
    # with three periods or more the weights can be those of the pair or of the whole series
    if (!is.null(note)) mdc_say(note,if (identical(u$method,"Simultaneous Hoeffding bounds") && nrow(g)>2L) {
        if (identical(x$standard,"pair")) " For each pair of periods the weights come from the isolates of those two periods."
        else " The weights come from the isolates of all periods, so that the changes add up along the series."
    })
    mdc_say(if (!is.null(u$one_unit)) one_unit_words(u$one_unit) else
        if (is.null(u$cluster) && all(g$units==g$n)) "Every isolate counts as independent." else
        paste0("The independent units are the values of the column ",if (is.null(u$cluster)) "cluster" else u$cluster,", not the isolates."))
    for (note in setdiff(x$warnings,grep("overlap weights",x$warnings,fixed=TRUE,value=TRUE))) mdc_say(note)
    invisible(x)
}

# Draw in a single figure region. This preserves the caller's device layout.
geo_canvas <- function(main,subtitle,foot,...) {
    ink <- "#102D45"
    grey <- "#455F71"
    line <- "#D2DFE3"
    sea <- "#006D65"
    rust <- "#A54113"
    graphics::plot.new()
    graphics::plot.window(c(0,100),c(0,100),xaxs="i",yaxs="i",...)
    size <- min(graphics::par("pin"))/7
    txt <- function(x,y,s,w=94,cex=.86,col=ink,bold=FALSE,adj=0) {
        font <- if (bold) 2L else 1L
        span <- max(.01,graphics::strwidth(s,cex=1,font=font))
        graphics::text(x,y,s,adj=c(adj,.5),font=font,cex=min(cex*size,w/span),col=col)
    }
    txt(3,96,main,cex=1.28,bold=TRUE)
    txt(3,91,subtitle,cex=.89,col=grey)
    graphics::segments(3,87,97,87,col=line)
    graphics::rect(1,1,99,10,col="#EAF5F2",border=NA)
    txt(3,5.5,foot,col=ink,cex=.83)
    list(txt=txt,size=size,ink=ink,grey=grey,line=line,sea=sea,rust=rust)
}

geo_draw_thresholds <- function(p,z,d,level) {
    txt <- p$txt
    n <- nrow(z)
    y <- 72-(seq_len(n)-.5)*50/n
    limits <- max(abs(c(z$ci_lower,z$ci_upper,z$delta_lower,z$delta_upper)),na.rm=TRUE)
    lim <- max(.05,ceiling(20*limits)/20)
    at <- function(u) 50+21*u/lim
    txt(3,82,"mg/L",12,bold=TRUE)
    txt(21,82,"Isolates above",15,bold=TRUE,adj=.5)
    txt(50,82,"Change in isolates with a higher MIC (pp)",43,bold=TRUE,adj=.5)
    txt(81,82,"Change",16,bold=TRUE,adj=.5)
    txt(95,82,"% W1",9,bold=TRUE,adj=.5)
    pos <- at(c(-lim,0,lim))
    txt(pos,76,round(c(-lim,0,lim)*100),9,.8,p$grey,adj=.5)
    graphics::segments(pos,22,pos,72,col=c(p$line,p$grey,p$line),lty=c(3,1,3))
    col <- ifelse(z$direction=="increase",p$sea,
                  ifelse(z$direction=="decrease",p$rust,p$grey))
    txt(3,y,z$threshold,10,.89)
    txt(21,y,c(increase="Higher",decrease="Lower",unresolved="Unclear",
               unavailable="No limits")[z$direction],13,.78,col,adj=.5)
    thin <- function(x) graphics::segments(x,y-.55,x,y+.55,col=col)
    graphics::segments(at(z$ci_lower),y,at(z$ci_upper),y,col=col,lwd=1.5)
    thin(at(z$ci_lower))
    thin(at(z$ci_upper))
    point <- z$delta_lower==z$delta_upper
    graphics::segments(at(z$delta_lower),y,at(z$delta_upper),y,col=col,lwd=5)
    if (any(point)) graphics::points(at(z$delta_lower[point]),y[point],pch=21,
        cex=.88*p$size,col=col[point],bg=ifelse(z$direction[point] %in%
            c("increase","decrease"),col[point],"white"),lwd=1.5)
    txt(81,y,geo_range(100*z$delta_lower,100*z$delta_upper,1),16,.85,col,adj=.5)
    txt(95,y,geo_number(100*z$contribution,1),8,.8,adj=.5)
    txt(3,18,paste0("pp: percentage points. Thick bars: changes that the plates allow. ",
        "Thin lines: ",100*level,"% limits for all rows together."),cex=.77,col=p$grey)
    txt(3,13.8,paste0("W1, mean distance at ",review_count(d$J,"concentration")," = ",geo_range(d$lower,d$upper),
        " steps",if (any(c(d$lower_status,d$upper_status)=="outer")) " (outer range)" else "",
        ". Limits ",geo_range(d$ci_lower,d$ci_upper),". A dash: not available."),
        cex=.8,bold=TRUE)
}

geo_draw_series <- function(p,t,design,cuts) {
    txt <- p$txt
    n <- nrow(design)
    x <- seq(21,90,length.out=n)
    gap <- if (n>1L) 69/(n-1L) else 18
    step <- min(18,gap-1)
    txt(3,83,"Period",12,.81,p$grey)
    txt(x,83,design$period,step,.92,bold=TRUE,adj=.5)
    txt(3,79,"Plate",12,.8,p$grey)
    plates <- lengths(strsplit(as.character(design$panel)," + ",fixed=TRUE))
    txt(x,79,ifelse(plates>2L,paste(plates,"plates"),as.character(design$panel)),step,.78,p$grey,adj=.5)
    txt(3,75,"Isolates",12,.8,p$grey)
    txt(x,75,design$n,step,.8,p$grey,adj=.5)
    bands <- seq(71,21,length.out=length(cuts)+1L)
    height <- 50/length(cuts)
    for (j in seq_along(cuts)) {
        z <- t[t$threshold==cuts[j],]
        i <- match(design$period,c(z$reference,z$comparison))
        lo <- c(z$reference_lower,z$comparison_lower)[i]
        hi <- c(z$reference_upper,z$comparison_upper)[i]
        y <- function(a) bands[j+1L]+height*(if (length(cuts)==1) .13+.71*a else .09+.43*a)
        graphics::rect(15,bands[j+1L],97,bands[j],col=if (j%%2L) "#F1F6F7" else "white",border=NA)
        ticks <- if (length(cuts)==1) c(0,.25,.5,.75,1) else c(0,1)
        graphics::segments(15,y(ticks),97,y(ticks),col=p$line)
        if (length(cuts)==1) {
            txt(13,y(ticks),paste0(100*ticks,"%"),10,.8,p$grey,adj=1)
        } else {
            txt(3,y(.5),paste(">",cuts[j]),11,.87,bold=TRUE)
        }
        # A break prevents an apparent trend across a change in measurement.
        same <- lo==hi
        keep <- which(utils::head(same,-1)&utils::tail(same,-1)&
            utils::head(design$panel,-1)==utils::tail(design$panel,-1))
        if (length(keep)) graphics::segments(x[keep],y(lo[keep]),x[keep+1L],y(lo[keep+1L]),
                                             col=p$sea,lwd=2)
        graphics::segments(x,y(lo),x,y(hi),col=p$rust,lwd=3)
        if (any(same)) graphics::points(x[same],y(lo[same]),pch=21,bg=p$sea,col="white",
                                         cex=p$size*min(1.3,5/length(cuts)))
        yy <- if (length(cuts)==1) y(hi)+3 else rep(bands[j]-height*.165,n)
        txt(x,yy,geo_range(100*lo,100*hi,1),step,.81,p$ink,TRUE,.5)
    }
    txt(3,17.4,"Percentage of isolates with a higher MIC. Each row spans 0 to 100%. Vertical bars: what the plates allow.",
        cex=.8,col=p$grey)
    txt(3,13.4,"Lines join periods tested on the same plate. view = \"thresholds\" shows the limits.",
        cex=.8,bold=TRUE)
}

geo_draw_resolution <- function(p,d,level) {
    txt <- p$txt
    y <- 72-(seq_len(nrow(d))-.5)*53/nrow(d)
    step <- min(12,15/nrow(d))
    upper <- max(c(d$outer_upper,d$ci_upper),na.rm=TRUE)
    ticks <- pretty(c(0,max(.01,upper)),n=4)
    at <- function(u) 36+41*u/max(ticks)
    txt(3,82,"Comparison",16,bold=TRUE)
    txt(21,82,"Range",15,bold=TRUE)
    txt(56.5,82,"W1 in steps between concentrations",40,bold=TRUE,adj=.5)
    txt(89,82,"From, to",19,bold=TRUE,adj=.5)
    txt(at(ticks),76,ticks,7,.8,p$grey,adj=.5)
    graphics::segments(at(ticks),19,at(ticks),72,col=p$line,lty=3)
    txt(3,y,paste(d$reference,"to",d$comparison),16,.89,bold=TRUE)
    mark <- function(lo,hi,Y,label,col,lty=1) {
        txt(21,Y,label,14,.79,col)
        graphics::segments(at(lo),Y,at(hi),Y,col=col,lwd=2.2,lty=lty)
        graphics::points(at(lo),Y,col=col,pch=16,cex=.65*p$size)
        graphics::points(at(hi),Y,col=col,pch=16,cex=.65*p$size)
        txt(89,Y,geo_range(lo,hi),19,.8,col,adj=.5)
    }
    mark(d$outer_lower,d$outer_upper,y+step,"Separate",p$grey,2)
    outer <- d$lower_status=="outer"|d$upper_status=="outer"
    mark(d$lower,d$upper,y,ifelse(outer,"Outer","Joint"),p$sea)
    mark(d$ci_lower,d$ci_upper,y-step,"Limits",p$rust,3)
    txt(3,16.9,"Separate: each concentration alone. Joint: all together. Both use the same concentrations.",
        cex=.8,col=p$grey)
    txt(3,13,paste0("Limits: ",100*level,
        "%, for all concentrations together. A dash: not available. Compare only on these concentrations."),
        cex=.8,bold=TRUE)
}

plot.mic_geometry <- function(x,...,view=NULL,threshold=NULL,grid=NULL,pair=NULL,main=NULL) {
    if (is.null(view)) view <- if (inherits(x,"mic_trajectory")) "trajectory" else "thresholds"
    view <- match.arg(view,c("trajectory","thresholds","resolution"))
    choices <- unique(x$distances$grid)
    if (is.null(grid)) grid <- if ("union" %in% choices) "union" else choices[1L]
    if (!is.character(grid) || length(grid)!=1L || !grid %in% choices)
        stop("Select a stored grid from: ",paste(choices,collapse=", "),call.=FALSE)
    if (view=="trajectory" && !is.null(pair)) stop("Choose a pair only for thresholds or resolution.")
    if (view=="resolution" && !is.null(threshold)) stop("A resolution plot uses the full grid of thresholds.")
    d <- x$distances[x$distances$grid==grid,,drop=FALSE]
    t <- geo_subset(x$thresholds[x$thresholds$grid==grid,,drop=FALSE],threshold)
    if (view=="thresholds" && is.null(pair)) pair <- 1L
    if (!is.null(pair)) {
        if (!is_numeric_vector(pair) || length(pair)!=1L || !pair %in% seq_len(nrow(d)))
            stop("Select one pair by its row number within this grid.",call.=FALSE)
        d <- d[pair,,drop=FALSE]
        t <- t[t$reference==d$reference & t$comparison==d$comparison,,drop=FALSE]
    }
    if (is.null(main)) main <- paste(x$organism," / ",x$antibiotic,sep="")
    note <- if (length(x$warnings)) x$warnings[1L] else
        "These are differences between recorded MICs. No category is assigned."
    pages <- function(n,k) split(seq_len(n),ceiling(seq_len(n)/k))
    old <- graphics::par(mar=rep(.45,4))
    on.exit(graphics::par(old),add=TRUE)
    title <- paste0(c(shared="concentrations on every plate",union="all concentrations")[grid],"   |   ",review_count(d$J[1L],"concentration"),"   |   ",x$weighting," weights")
    if (view=="trajectory") {
        cuts <- sort(unique(t$threshold))
        # Repeat the last period at each page break to keep every transition visible.
        starts <- seq(1L,nrow(x$design)-1L,by=7L)
        for (k in starts) for (j in pages(length(cuts),8L)) {
            i <- k:min(k+7L,nrow(x$design))
            label <- if (length(j)==1L) paste0("MIC > ",cuts[j]," mg/L") else "MIC above each concentration (mg/L)"
            p <- geo_canvas(main,paste(label,title,sep="   |   "),note,...)
            geo_draw_series(p,t,x$design[i,,drop=FALSE],cuts[j])
        }
    } else if (view=="thresholds") {
        a <- x$design$n[match(c(d$reference,d$comparison),x$design$period)]
        label <- sprintf("%s (n=%s) minus %s (n=%s)",d$comparison,a[2L],d$reference,a[1L])
        for (i in pages(nrow(t),13L)) {
            p <- geo_canvas(main,paste(label,title,sep="   |   "),note,...)
            geo_draw_thresholds(p,t[i,,drop=FALSE],d,x$conf.level)
        }
    } else {
        for (i in pages(nrow(d),4L)) {
            p <- geo_canvas(main,paste("What the plates can tell apart",title,sep="   |   "),note,...)
            geo_draw_resolution(p,d[i,,drop=FALSE],x$conf.level)
        }
    }
    invisible(x)
}
