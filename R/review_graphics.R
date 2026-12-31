# Extra endpoints do not split the original common panel.
review_is_adjacent <- function(z,edges) {
    (match(z$right,edges)-match(z$left,edges)) %in% 1L
}

nrow_or_zero <- function(d) if (is.null(d)) 0L else nrow(d)

# Show disjoint neighbouring intervals first. All simultaneous comparisons,
# including overlapping ones, remain in the returned table.
review_adjacent <- function(z,edges) {
    if (!nrow_or_zero(z)) return(z)
    adj <- review_is_adjacent(z,edges)
    if (any(adj)) z[adj,,drop=FALSE] else z
}

# Which concentrations a score uses, in words
review_show_scores <- function(z) {
    if ("target" %in% names(z)) z$target <- c(native="each plate's own",shared="on every plate")[z$target]
    names(z)[names(z)=="target"] <- "concentrations"
    z
}

print_extended_review <- function(x,...) {
    z <- review_adjacent(x$intervals,x$resolution$shared)
    if (nrow(z)) {
        g <- x$report$distribution
        cat("\nPercentage of isolates in each interval of MICs\n")
        print(review_display(z,g$reference,g$comparison),row.names=FALSE,...)
        if (nrow(z)<nrow(x$intervals)) mdc_say(nrow(x$intervals)-nrow(z),
            if (nrow(x$intervals)-nrow(z)==1L) " interval that overlaps these is not printed. The limits allow for all " else " intervals that overlap these are not printed. The limits allow for all ",nrow(x$intervals),".")
    }
    p <- x$prediction
    if (!is.null(p)) {
        if (nrow(p$summary)) {
            cat("Prediction of MICs that were left out of the fit (Brier score; smaller is better)\n")
            print(review_show_scores(p$summary),row.names=FALSE,...)
            if (any(p$summary$model %in% c("PO","PO-G"))) mdc_say("PO: proportional odds model; PO-G: the same with cutpoints of its own for each group; empirical: the observed percentages without a model.")
        }
        if (nrow(p$failures)) mdc_say(nrow(p$failures)," fits of this check failed.")
        if (any(p$fits$boundary,na.rm=TRUE)) mdc_say("Some models of this check reached a limit of the calculation; use only what they predict.")
        mdc_say("The score is about the recorded MICs that were left out; it does not check the MIC50 of the model.")
    }
    if (!is.null(x$diagnostics)) {
        cat("Checks of the parts of each model\n")
        a <- x$diagnostics$advice
        for (s in unique(a$interpretation)) mdc_say(mdc_list(a$family[a$interpretation==s]),": ",review_diagnosis(s))
    }
}

plot_extended_review <- function(x,view,...) {
    teal <- "#006D65"; navy <- "#163849"; rust <- "#A54113"; gray <- "#587483"
    if (view=="intervals") {
        z <- review_adjacent(x$intervals,x$resolution$shared)
        if (!nrow_or_zero(z)) stop("Interval differences unavailable.")
        y <- rev(seq_len(nrow(z)))
        labels <- paste0("(",z$left,", ",z$right,"]")
        mar <- graphics::par("mar")
        on.exit(graphics::par(mar=mar),add=TRUE)
        graphics::par(mar=replace(mar,2,max(mar[2],.5*max(nchar(labels))+1)))
        lim <- range(0,100*z$ci_lower,100*z$ci_upper)
        graphics::plot(NA_real_,NA_real_,xlim=lim,ylim=c(.4,max(y)+.6),yaxt="n",ylab="",
                       xlab="Change in the percentage of isolates (percentage points)",main="MIC between two tested concentrations (mg/L)",...)
        graphics::axis(2,at=y,labels=labels,las=1,cex.axis=.75)
        graphics::abline(v=0,col=gray,lty=2)
        graphics::segments(100*z$ci_lower,y,100*z$ci_upper,y,col=gray,lwd=1.5)
        graphics::segments(100*z$delta_lower,y,100*z$delta_upper,y,lwd=5,col=rust)
        i <- z$identified
        graphics::points(100*z$delta_lower[i],y[i],pch=19,col=teal,cex=1.3)
        graphics::mtext("Point or thick bar: difference between the isolates. Thin line: limits that allow for every comparison.",3,cex=.72)
    } else if (view=="prediction") {
        z <- x$prediction$contrasts
        if (!nrow_or_zero(z)) stop("No model predictions at concentrations that all plates share.")
        cuts <- sort(unique(z$cut))
        models <- intersect(c("loglogistic","PO","PO-G"),z$model)
        cols <- c(rust,teal,navy)[seq_along(models)]
        graphics::plot(NA_real_,NA_real_,xlim=range(log2(cuts)),xaxt="n",
            ylim=range(c(0,z$observed,z$predicted)*100,na.rm=TRUE),
            xlab="Concentration (mg/L)",ylab="Difference in isolates with a higher MIC (percentage points)",
            main="Difference calculated by each model and difference found",...)
        graphics::axis(1,log2(cuts),cuts)
        graphics::abline(h=0,col="grey80")
        for (i in seq_along(models)) {
            a <- z[z$model==models[i],]
            graphics::lines(log2(a$cut),100*a$predicted,lty=i,lwd=2,col=cols[i])
        }
        graphics::points(log2(z$cut),100*z$observed,pch=19)
        words <- c(PO="proportional odds","PO-G"="proportional odds by group")
        lbl <- ifelse(models %in% names(words),words[models],models)
        b <- x$prediction$summary
        if (nrow(b)) {
            b <- b[b$target=="native",]
            scores <- b$brier[match(models,b$model)]
            lbl <- ifelse(is.na(scores),lbl,sprintf("%s (%.4f)",lbl,scores))
            graphics::mtext("In parentheses: Brier score for MICs left out of the fit; smaller is better.",3,cex=.72)
        }
        graphics::legend("topright",c("found",lbl),lty=c(NA,seq_along(models)),
            pch=c(19,rep(NA,length(models))),col=c("black",cols),cex=.75,bty="n")
    } else {
        z <- x$diagnostics$summary
        if (!nrow_or_zero(z)) stop("Model decomposition unavailable.")
        fam <- unique(z$family)
        y <- 8-match(z$variant,paste0("M",0:6))
        xx <- match(z$family,fam)
        graphics::plot(NA_real_,NA_real_,xlim=c(.4,length(fam)+.6),ylim=c(.5,7.6),
                       xaxt="n",yaxt="n",xlab="",ylab="",main="Which models the recorded MICs allow",...)
        graphics::axis(1,seq_along(fam),fam)
        graphics::text(xx,y,c(excluded="Excluded",not_excluded="Possible",unresolved="?")[z$status],
                col=ifelse(z$status=="excluded",rust,teal),cex=.85)
        graphics::axis(2,7:1,c("Base","Scale","Pairs","Cell","Both","Free","Link"),las=1,cex.axis=.78)
        graphics::mtext("Possible means the limits cannot exclude this model.",3,cex=.75)
    }
    invisible(x)
}

# One page per comparison. Use a single device region so this works within
# a multi-panel device without resetting the caller's layout.
plot_review_decision <- function(x,main=NULL,...) {
    s <- summary(x)
    navy <- "#16344B"; gray <- "#435E70"; teal <- "#006D65"
    rust <- "#A54113"; line <- "#CBDBE0"
    old <- graphics::par(mar=rep(.5,4))
    on.exit(graphics::par(old),add=TRUE)
    graphics::plot.new()
    graphics::plot.window(c(0,100),c(0,100),xaxs="i",yaxs="i",...)
    size <- min(graphics::par("pin"))/7
    txt <- function(x,y,label,width=94,cex=1,col=navy,bold=FALSE,adj=0) {
        font <- if (bold) 2L else 1L
        w <- max(graphics::strwidth(label,font=font,cex=1),.01)
        graphics::text(x,y,label,adj=c(adj,.5),cex=min(cex*size,width/w),
                       col=col,font=font)
    }
    if (is.null(main)) main <- paste(s$organism," / ",s$antibiotic,sep="")
    txt(3,96,main,cex=1.28,bold=TRUE)
    txt(3,91,sprintf("%s (n=%s) vs %s (n=%s)   |   %s weights   |   %s",
        s$comparison,s$n_comparison,s$reference,s$n_reference,s$weighting,review_count(length(s$shared),"shared concentration")),
        cex=.9,col=gray)
    b <- s$intervals
    if (nrow_or_zero(b) && any(b$adjacent)) b <- b[b$adjacent,,drop=FALSE]
    # Keep a fixed display order regardless of precision and significance.
    cols <- c("reference_lower","reference_upper","comparison_lower","comparison_upper",
              "delta_lower","delta_upper","ci_lower","ci_upper","direction")
    extract <- function(tab) {
        if (nrow_or_zero(tab)) data.frame(label=review_labels(tab),tab[cols])
    }
    all <- rbind(extract(s$thresholds),extract(b))
    z <- utils::head(all,16L)
    txt(3,84,"MIC (mg/L)",17,.84,bold=TRUE)
    txt(22,84,"Isolates (%)",33,.84,bold=TRUE)
    txt(60,84,"Change (percentage points)",37,.84,bold=TRUE)
    txt(22,79,paste("o",s$reference),15,.8,teal,TRUE)
    txt(39,79,paste("+",s$comparison),16,.8,rust,TRUE)
    txt(60,79,paste0(100*s$conf.level,"% limits for all rows together"),37,.8,gray)
    axis <- function(pos,values,labels) {
        graphics::segments(pos,32,pos,73,col=ifelse(values==0,gray,line),lty=3)
        txt(pos,75,labels,9,.72,gray,adj=.5)
    }
    axis(c(22,38.5,55),c(0,50,100),c(0,50,100))
    limit <- max(abs(z$ci_lower),abs(z$ci_upper),abs(z$delta_lower),abs(z$delta_upper))
    lim <- max(.05,ceiling(20*limit)/20)
    axis(c(60,78.5,97),c(-1,0,1),c(-100*lim,0,100*lim))
    y <- 72-(seq_len(nrow(z))-.5)*40/nrow(z)
    txt(3,y,z$label,17,min(.84,12/nrow(z)))
    sep <- nrow(s$thresholds)
    if (sep<nrow(z)) graphics::segments(3,mean(y[c(sep,sep+1)]),97,
                                       mean(y[c(sep,sep+1)]),col=line)
    marks <- function(y,lo,hi,col,pch) {
        point <- lo==hi
        graphics::segments(lo,y,hi,y,col=col,lwd=3)
        if (any(point)) graphics::points(lo[point],y[point],pch=pch,cex=size*.75,col=col,lwd=1.4)
    }
    dy <- min(.75,8/nrow(z))
    marks(y+dy,22+33*z$reference_lower,22+33*z$reference_upper,teal,1)
    marks(y-dy,22+33*z$comparison_lower,22+33*z$comparison_upper,rust,3)
    at <- function(x) 78.5+18.5*x/lim
    graphics::segments(at(z$ci_lower),y,at(z$ci_upper),y,col=gray,lwd=1.3)
    marks(y,at(z$delta_lower),at(z$delta_upper),navy,19)
    txt(3,29,"Symbols or thick bars: the isolates of this comparison. Thin bars: limits that allow for every row.",
        cex=.76,col=gray)
    if (nrow(z)<nrow(all)) txt(3,26,"The first 16 rows are shown. summary() gives all of them.",
                              cex=.72,col=rust)
    m <- s$model
    model <- paste("Ratio of MIC50 from the model  | ",m$status)
    if (m$status!="unavailable") {
        ratio <- if (is.null(m$scales)) sprintf("%.3f",m$table$ratio[1]) else
            paste("common / separate spread",paste(sprintf("%.3f",m$scales$ratio[m$scales$prob==.5]),
                                                      collapse=" / "))
        model <- paste(model," | ",ratio)
    }
    txt(3,22,model,cex=.91,bold=TRUE)
    note <- if (m$reportable) "It holds for the chosen model and the profiles named." else
        "Do not draw a conclusion from a single fitted ratio."
    txt(3,18,note,cex=.83,col=gray)
    graphics::rect(1,1,99,15,col="#EDF5F4",border=NA)
    d <- c(s$thresholds$direction,s$intervals$direction)
    direct <- if (all(d=="unresolved")) "No row shows a change. This does not prove that the groups are equal." else
        sprintf("A change is shown in %d of %d rows, overlapping intervals included.",
                sum(d!="unresolved"),length(d))
    txt(3,11,direct,cex=.88,col=teal,bold=TRUE)
    caveat <- if (!isTRUE(s$estimable)) "A difference between the groups cannot be told from one between plates or laboratories." else
        if (!is.null(s$cluster) && s$n_shared_clusters<2) "The groups share fewer than two laboratories or other units." else
        if (m$status=="sensitive") "The direction of the MIC50 depends on the spread assumed for the model." else
        "These are differences between recorded MICs. No category is assigned."
    txt(3,6,caveat,cex=.85)
    invisible(x)
}
