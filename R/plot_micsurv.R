profile_labels <- function(newdata, indices) {
    if (is.null(newdata) || !ncol(newdata)) return(paste("Profile", indices))
    text <- do.call(paste, c(lapply(newdata, as.character), sep = ", "))
    text[indices]
}

# Opens the figure with a left margin that holds the row labels. The labels are made
# smaller where they would take more than 55 percent of the width or lie on each other.
# Returns their size and the margins to restore.
label_margin <- function(labels, cex = .8, rows = length(labels)) {
    old <- graphics::par("mai")
    graphics::plot.new()
    # mtext() takes an absolute size; in a layout of several plots the axes are smaller
    cex <- cex * graphics::par("cex")
    fin <- graphics::par("fin")
    line <- graphics::par("csi")
    wide <- function(size) max(graphics::strwidth(labels, units = "inches", cex = size / graphics::par("cex")))
    tall <- function(size) max(graphics::strheight(labels, units = "inches", cex = size / graphics::par("cex")))
    room <- .55 * fin[1L] - line
    cex <- cex * min(1, room / max(wide(cex), .01))
    cex <- cex * min(1, .85 * max(fin[2L] - old[1L] - old[3L], .1) / max(rows, 1L) / max(tall(cex), .01))
    graphics::par(mai = c(old[1L], max(old[2L], wide(cex) + line), old[3:4]), new = TRUE)
    list(cex = cex, mai = old)
}

# Text above the plot that starts at the left edge of the figure and fits its width
text_above <- function(text, line, cex, font = 1L) {
    cex <- cex * graphics::par("cex")
    room <- .95 * graphics::par("fin")[1L]
    # letters do not shrink in proportion on a screen or in a PNG file: measure again
    for (i in 1:8) {
        width <- graphics::strwidth(text, units = "inches", cex = cex / graphics::par("cex"), font = font)
        if (!is.finite(width) || width <= room) break
        cex <- .98 * cex * room / width
    }
    graphics::mtext(text, side = 3, line = line, adj = 0, font = font, at = graphics::grconvertX(.02, "nfc", "user"), cex = cex)
}

interval_plot <- function(labels, estimate, low, high, flagged, xlab, main, method, status, reference = NULL,
                          unit = NULL, open = "outside the tested range") {
    finite <- is.finite(estimate) & estimate > 0
    if (!any(finite)) stop("At least one finite, positive estimate is needed for plotting.")
    limits <- c(estimate, low, high, reference)
    limits <- range(limits[is.finite(limits) & limits > 0])
    y <- rev(seq_along(estimate))
    margin <- label_margin(labels)
    on.exit(graphics::par(mai = margin$mai))
    graphics::plot(NA_real_, NA_real_, xlim = limits, ylim = c(.4, length(y) + .6), log = "x",
                   yaxt = "n", xlab = xlab, ylab = "")
    # axis() leaves out labels that come close to each other; every row needs its name
    graphics::axis(2, at = y, labels = FALSE)
    graphics::mtext(labels, side = 2, at = y, line = .7, las = 1, cex = margin$cex)
    text_above(main, 1.7, 1.2, 2L)
    if (!is.null(reference)) graphics::abline(v = reference, lty = 3, col = "grey55")
    ci <- finite & is.finite(low) & low > 0 & is.finite(high)
    graphics::segments(low[ci], y[ci], high[ci], y[ci], col = "#24627B", lwd = 2)
    symbol <- ifelse(!ci, ifelse(flagged,13L,4L), ifelse(flagged,1L,16L))
    graphics::points(estimate[finite],y[finite],pch=symbol[finite],col="#12455B")
    if (is.null(unit)) unit <- unnamed_unit
    counted <- function(m) ifelse(m %in% c("wald","delta","model"),"every isolate as independent",paste("each",unit,"as one unit"))
    notes <- if (any(ci)) paste("Intervals count",paste(unique(counted(method[ci])),collapse=" or "))
    if (any(!ci)) {
        why <- c(unreplicated=paste("no replicate",unit),
                 degenerate_draws=paste("the same result for every",unit),too_few_refits="too few refits",
                 cluster_dependent_location=paste("rests on one",unit),
                 location_unresolved="the MICs do not fix the ratio",
                 scale_unresolved="the MICs do not fix the spread")
        reasons <- unname(why[status[!ci]])
        reasons[is.na(reasons)] <- "limits not finite"
        notes <- c(notes,paste0("Cross = no interval: ",paste(unique(reasons),collapse=", ")))
    }
    if (any(status=="partial_refits")) notes <- c(notes,"* successful refits only")
    if (any(flagged & finite)) notes <- c(notes,paste0("Open circle: ",open))
    text_above(paste(notes,collapse="  |  "),.25,.75)
}

plot_micsurv <- function(model, type = c("curves", "forest", "turnbull_check", "quantiles"),
                         newdata = NULL, by = NULL, probs = c(.5, .9), conf.level = .95,
                         main = NULL, uncertainty = "auto") {
    if (inherits(model,"mic_scale_sensitivity"))
        return(plot.mic_scale_sensitivity(model,main=main))
    if (inherits(model,"micsurv_comparison")) return(plot.micsurv_comparison(model, main=main))
    check_mic_model(model)
    type <- match.arg(type)
    unit <- if (!is.null(model$bootstrap)) unit_name(model$call$cluster)
    if (type == "forest") {
        result <- tidy_micsurv(model, conf.level, uncertainty)
        if (!nrow(result)) stop("A forest plot needs at least one non-intercept coefficient.")
        named <- !is.na(result$comparison_label)
        labels <- ifelse(named,paste(result$comparison_label,"vs",bare_level(result)),result$term)
        # a formula without an intercept gives the MIC of each group, not a ratio
        place <- result$compares=="location"
        if (any(place) && !all(place)) labels[place] <- paste(labels[place],"(MIC, mg/L)")
        long <- named & nchar(labels)>45L & nrow(result)<=12L
        labels[long] <- sub(" vs ","\nvs ",labels[long],fixed=TRUE)
        if (length(unique(result$method))>1L) labels <- paste(labels,result$method)
        labels[result$status=="partial_refits"] <- paste0(labels[result$status=="partial_refits"],"*")
        interval_plot(labels, result$fold_change, result$conf.low, result$conf.high,
                      !is.na(result$fixed_by_plate) & !result$fixed_by_plate,
                      if (all(place)) "MIC (mg/L, log scale)" else if (any(place)) "Ratio of MICs, or MIC in mg/L (log scale)" else
                          "Ratio of MICs (1 = no difference, log scale)",
                      if (!is.null(main)) main else if (all(place)) "MICs calculated by the model" else
                          "Ratios of MICs calculated by the model",
                      result$method,result$status,reference=if (!all(place)) 1,unit=unit,
                      open="the plates do not fix this ratio")
        return(invisible(result))
    }
    if (type == "quantiles") {
        result <- predict_mic_quantiles(model, newdata, probs, conf.level, default_uncertainty(model, uncertainty))
        if (is.null(newdata)) {
            design <- prediction_design(model, NULL)
            unique_rows <- which(!duplicated(profile_keys(design$x, design$offset)))
            result <- result[result$profile %in% unique_rows, , drop = FALSE]
        }
        labels <- paste(profile_labels(newdata, result$profile), paste0("MIC", signif(100*result$prob, 5)))
        if (length(unique(result$method))>1L) labels <- paste(labels,result$method)
        labels[result$status=="partial_refits"] <- paste0(labels[result$status=="partial_refits"],"*")
        interval_plot(labels, result$estimate, result$conf.low, result$conf.high,
                      result$extrapolated, "MIC (mg/L, log scale)",
                      if (is.null(main)) "MICs calculated by the model" else main,result$method,result$status,
                      unit=unit)
        return(invisible(result))
    }
    if (type == "turnbull_check") {
        result <- turnbull_diagnostic(model, by)
        curve <- result$curve
        groups <- unique(curve$group)
        cols <- grDevices::hcl.colors(length(groups), "Dark 3")
        graphics::plot(range(curve$concentration), c(0, 100), type = "n", log = "x",
                       xlab = "Concentration (mg/L, log scale)", ylab = "Isolates with MIC above it (%)",
                       main = if (is.null(main)) "Does the model follow the MICs?" else main)
        for (i in seq_along(groups)) {
            group <- curve[curve$group == groups[i], , drop = FALSE]
            graphics::lines(group$concentration, 100 * group$aft_survival, col = cols[i], lwd = 2, type = "o", pch = 20, cex = .4)
            graphics::points(group$concentration, 100 * group$turnbull_survival, col = cols[i], pch = 1, cex = 1.15)
        }
        graphics::legend("topright", legend = c(groups, "calculated by the model", "from the MICs"), bty = "n", cex = .8,
                         col = c(cols, "grey25", "grey25"), lty = c(rep(1, length(groups)), 1, NA),
                         pch = c(rep(NA_integer_, length(groups) + 1L), 1))
        return(invisible(result))
    }
    design <- prediction_design(model, newdata)
    b <- mic_intervals(model$y)
    bounds <- unlist(b, use.names = FALSE)
    limits <- range(bounds[is.finite(bounds) & bounds > 0])
    grid <- exp(seq(log(limits[1L]), log(limits[2L]), length.out = 120))
    if (is.null(newdata)) {
        curves <- matrix(vapply(grid, function(t) {
            stats::weighted.mean(mic_survival(t, design$eta, model$scale, model$dist), model_frequency(model))
        }, numeric(1)), ncol = 1)
        labels <- "All isolates analysed"
    } else {
        curves <- vapply(design$eta, function(eta) mic_survival(grid, eta, model$scale, model$dist),
                         numeric(length(grid)))
        labels <- profile_labels(newdata, seq_along(design$eta))
    }
    cols <- grDevices::hcl.colors(ncol(curves), "Dark 3")
    graphics::matplot(grid, 100 * curves, log = "x", type = "l", lwd = 2, lty = 1, col = cols,
                      ylim = c(0, 100), xlab = "Concentration (mg/L, log scale)", ylab = "Isolates with MIC above it (%)",
                      main = if (is.null(main)) "MICs calculated by the model" else main)
    graphics::legend("topright", labels, lty = 1, col = cols, bty = "n", cex = .8)
    invisible(data.frame(profile = rep(seq_len(ncol(curves)), each = length(grid)),
                         concentration = grid, survival = as.vector(curves)))
}

plot.micsurv_comparison <- function(x, ...) {
    tab <- x$table[!duplicated(x$table$family), , drop = FALSE]
    available <- is.finite(tab$ratio) & tab$ratio > 0
    limits <- c(1, tab$ratio, tab$ratio_low, tab$ratio_high)
    limits <- range(limits[is.finite(limits) & limits > 0])
    if (diff(limits) == 0) limits <- limits * c(.8, 1.25)
    y <- rev(seq_len(nrow(tab)))
    margin <- label_margin(tab$family, 1)
    on.exit(graphics::par(mai = margin$mai))
    graphics::plot(limits, range(y) + c(-.5, .5), type="n", log="x", yaxt="n",
                   xlab="Ratio of MICs calculated by the model (log scale)", ylab="", ...)
    graphics::axis(2, at=y, labels=FALSE)
    graphics::mtext(tab$family, side=2, at=y, line=.7, las=1, cex=margin$cex)
    graphics::abline(v=1, lty=3, col="grey60")
    ci <- available & is.finite(tab$ratio_low) & tab$ratio_low > 0 & is.finite(tab$ratio_high)
    graphics::segments(tab$ratio_low[ci], y[ci], tab$ratio_high[ci], y[ci])
    graphics::points(tab$ratio[available], y[available], pch=ifelse(ci[available],16,4))
    if (any(!is.na(tab$fixed_by_plate) & !tab$fixed_by_plate)) text_above("The plates do not fix this ratio", .25, .8)
    if (any(!available)) graphics::text(exp(mean(log(limits))), y[!available],
        labels=gsub("_", " ", tab$ratio_status[!available],fixed=TRUE), cex=.8)
    invisible(tab)
}

# Position, shape and fill encode distinct information even in grayscale.
plot.mic_scale_sensitivity <- function(x, interval=c("wald","profile"), main=NULL, ...) {
    if (x$status!="ok") stop(x$reason,call.=FALSE)
    interval <- match.arg(interval)
    t <- x$table
    low <- if (interval=="profile") t$profile.low else t$conf.low
    high <- if (interval=="profile") t$profile.high else t$conf.high
    if (interval=="profile" && !any(!is.na(low) | !is.na(high)))
        stop("No resolved likelihood profile is available.")
    if (!all(is.finite(t$ratio) & t$ratio>0)) stop("Nonfinite quantile ratio.")
    limits <- c(1,t$ratio,low,high)
    span <- range(log(limits[is.finite(limits) & limits>0]))
    limits <- exp(span+c(-1,1)*max(.15,.1*diff(span)))
    y <- rev(seq_along(x$probs))
    labels <- paste0("MIC",signif(100*x$probs,5))
    common <- t$model=="common"
    t$y <- y[match(t$prob,x$probs)]+ifelse(common,.14,-.14)
    t$symbol <- ifelse(common,21L,24L)
    t$label <- labels[match(t$prob,x$probs)]
    t$low <- low
    t$high <- high
    graphics::plot(limits,range(y)+c(-.48,.48),type="n",log="x",xaxt="n",yaxt="n",ylab="",
        xlab="Ratio of MICs, comparison / reference (log scale)",main=if (is.null(main))
            "Does the ratio depend on spread?" else main,...)
    ticks <- graphics::axTicks(1)
    ticks <- sort(c(1,ticks[abs(log(ticks))>.08*diff(log(limits))]))
    graphics::axis(1,at=ticks)
    graphics::axis(2,at=y,labels=labels,las=1,cex.axis=.82)
    graphics::abline(v=1,lty=2,col="grey40")
    if (length(y)>1L) graphics::abline(h=y[-1L]+.5,col="grey90")
    ink <- ifelse(common,"#164D65","#923D17")
    for (i in seq_len(nrow(t))) {
        if (is.na(low[i]) || is.na(high[i])) next
        lo <- max(low[i],limits[1L])
        hi <- min(high[i],limits[2L])
        graphics::segments(lo,t$y[i],hi,t$y[i],lwd=1.6,col=ink[i])
        if (low[i]==0) graphics::arrows(t$ratio[i],t$y[i],lo,t$y[i],
            col=ink[i],length=.075,lwd=1.6)
        if (!is.finite(high[i])) graphics::arrows(t$ratio[i],t$y[i],hi,t$y[i],
            col=ink[i],length=.075,lwd=1.6)
    }
    graphics::points(t$ratio,t$y,pch=t$symbol,cex=1.15,lwd=1.4,col=ink,
        bg=ifelse(t$extrapolated,"white",ink))
    text <- if (x$clustered) "no intervals: the isolates share units" else
        paste0(100*x$conf.level,"% intervals",if (interval=="wald") "" else " from the likelihood")
    if (any(!is.na(t$fixed_by_plate) & !t$fixed_by_plate)) text <- paste(text,"   |   the plates do not fix this ratio")
    note <- paste("Circle = same spread    Triangle = own spread    Hollow = outside tested range   |",text)
    text_above(note,.25,.8)
    invisible(t)
}

# plot() on a fitted model; without this method plot() drew the list of its parts
plot.micsurv <- function(x, ...) plot_micsurv(x, ...)
