# Expected category information under a planned log-logistic distribution.
# Location is in log2(mg/L). Differentiate with respect to location and
# *natural* log scale. Use survival probabilities above the median to
# avoid subtracting two CDFs that have both rounded to one.
panel_information_arm <- function(grid, location, scale) {
    z <- (log2(grid)-location)/scale
    if (any(!is.finite(z)) || any(diff(z)<=0) || any(!is.finite(diff(z))))
        stop("The standardized panel is numerically unresolved.")
    p <- stats::plogis(z)
    q <- stats::plogis(-z)
    prob <- ifelse(c(FALSE,z>0),-diff(c(1,q,0)),diff(c(0,p,1)))
    # An interior probability is F(hi) * S(lo) * (1-exp(-width)).
    d <- diff(z)
    u <- (c(0,p)-c(q,0))/scale
    v <- c(0,z*p)-c(z*q,0)-c(0,d/expm1(d),0)
    ia <- sum(prob*u^2)
    if (!is.finite(ia) || ia<=0) stop("Insufficient location information.")
    j <- sum(prob*(v-u*sum(prob*u*v)/ia)^2)
    if (!is.finite(j) || j<1e-12)
        stop("Insufficient information about spread. Recheck the panel and planning assumptions.")
    list(prob=prob,summary=data.frame(wells=length(grid),location_log2=location,
        scale_log2=scale,first_fraction=p[1L],overflow_fraction=q[length(q)],
        information=j))
}

panel_planning <- function(panels,location,scale) {
    if (!is.list(panels) || length(panels)!=2L)
        stop("Supply a list with two panels in group order.")
    grids <- validate_panels(panels,2L)
    if (any(lengths(grids)<2L)) stop("Each group needs at least two wells.")
    if (!is_numeric_vector(location) || length(location)!=2L || any(!is.finite(location)))
        stop("Supply two finite locations on the log2 scale.")
    if (!is_numeric_vector(scale) || length(scale)!=2L || any(!is.finite(scale) | scale<=0))
        stop("Supply two positive logistic scales for log2 MIC.")
    arms <- lapply(1:2,function(g)
        panel_information_arm(grids[[g]],unname(location[g]),unname(scale[g])))
    info <- do.call(rbind,lapply(arms,"[[","summary"))
    info$group <- c("reference","comparison")
    # the plate as the user named it, and the plan in mg/L
    given <- if (is.null(names(panels))) c("","") else names(panels)
    info$plate <- ifelse(is.na(given) | !nzchar(given),info$group,given)
    info$lowest_mg_L <- vapply(grids,min,numeric(1),USE.NAMES=FALSE)
    info$highest_mg_L <- vapply(grids,max,numeric(1),USE.NAMES=FALSE)
    info$MIC50_mg_L <- 2^info$location_log2
    list(info=info[c("group","wells","location_log2","scale_log2",
           "first_fraction","overflow_fraction","information",
           "plate","lowest_mg_L","highest_mg_L","MIC50_mg_L")],grids=grids,prob=lapply(arms,"[[","prob"))
}

mic_panel_information <- function(panels,location,scale) {
    info <- panel_planning(panels,location,scale)$info
    class(info) <- c("mic_panel_information",class(info))
    info
}

panel_names <- function(info) ifelse(info$plate==info$group,paste(info$group,"group"),
    if (anyDuplicated(info$plate)) paste0(info$plate," (",info$group,")") else info$plate)

# One planned group in words: the plate, the MIC50 and how far the MICs lie apart
panel_plan_words <- function(info) {
    num <- function(v) format(signif(v,3),scientific=FALSE,trim=TRUE,drop0trailing=TRUE)
    half <- log(3)*info$scale_log2
    vapply(seq_len(nrow(info)),function(i) sprintf(
        "%s, %d concentrations from %s to %s mg/L: planned MIC50 %s mg/L, the middle half of the MICs from %s to %s mg/L.",
        panel_names(info)[i],info$wells[i],num(info$lowest_mg_L[i]),num(info$highest_mg_L[i]),num(info$MIC50_mg_L[i]),
        num(2^(info$location_log2[i]-half[i])),num(2^(info$location_log2[i]+half[i]))),character(1))
}

print.mic_panel_information <- function(x,...) {
    need <- c("group","wells","location_log2","scale_log2","first_fraction","overflow_fraction","information",
              "plate","lowest_mg_L","highest_mg_L","MIC50_mg_L")
    # a part of the table prints as a table
    if (!all(need %in% names(x)) || !nrow(x)) {
        print.data.frame(x,...)
        return(invisible(x))
    }
    if (nrow(x)==2L) {
        i <- which.max(x$information)
        ratio <- x$information[i]/x$information[3L-i]
        name <- ifelse(x$plate==x$group,paste("the plate of the",x$group,"group"),paste("plate",panel_names(x)))
        mdc_say(if (ratio<1.005) "One isolate tells the same about the spread of the MICs on both plates." else
            paste0("One isolate on ",name[i]," tells ",format(round(ratio,2))," times as much about the spread of the MICs as one on ",name[3L-i],
                ": 100 isolates on ",name[i]," tell as much as ",round(100*ratio)," on ",name[3L-i],"."))
    }
    num <- function(v) format(signif(v,6),scientific=FALSE,trim=TRUE,drop0trailing=TRUE)
    said <- panel_plan_words(x)
    for (i in seq_len(nrow(x))) mdc_say(said[i]," ",mdc_value(100*x$first_fraction[i]),"% of the isolates are at the bottom of the range (<=",
        num(x$lowest_mg_L[i])," mg/L) and ",mdc_value(100*x$overflow_fraction[i]),"% above it (>",num(x$highest_mg_L[i])," mg/L).")
    mdc_say("Information about the spread for each isolate: ",paste(panel_names(x),signif(x$information,3),collapse=", "),
        ". It does not say how well a plate shows a shift of the MICs.")
    invisible(x)
}

# Wald approximation for a two-sided test of equal scales. The second
# sample size is only a candidate for joint simulation, not joint power.
spread_design <- function(info,n,target,alpha,allocation=1,fraction=2/3) {
    effect <- abs(diff(log(info$scale_log2)))
    unit <- 1/info$information
    normal_power <- function(delta,level) {
        z <- stats::qnorm(level/2,lower.tail=FALSE)
        stats::pnorm(delta-z)+stats::pnorm(-z-delta)
    }
    sizes <- function(level,ratio=1) vapply(target,function(goal) {
        if (effect==0) return(Inf)
        delta <- stats::uniroot(function(x) normal_power(x,level)-goal,
            c(0,stats::qnorm(level/2,lower.tail=FALSE)+10),tol=1e-10)$root
        max(2,ceiling((unit[1]+unit[2]/ratio)*(delta/effect)^2))
    },numeric(1))
    ref <- 5*ceiling(sizes(alpha*fraction,allocation)/5)
    cmp <- pmax(2,ceiling(allocation*ref))
    if (effect>0 && any(!is.finite(c(ref,cmp)) | c(ref,cmp)>.Machine$integer.max))
        stop("Candidate size exceeds the simulation range.")
    list(allocated=data.frame(target=target,n_reference=ref,n_comparison=cmp),
         approx=normal_power(effect/sqrt(sum(unit/n)),alpha),
         sizes=data.frame(target=target,spread_n=sizes(alpha),
                          joint_candidate_n=5*ceiling(sizes(alpha*fraction)/5)))
}

# Minimize 1/(n1 J1) + 1/(n2 J2) under an integer total. Convexity
# leaves only the two neighbours of the constrained continuous optimum.
panel_allocation <- function(info,n) {
    total <- sum(as.double(n))
    low <- max(2,total-.Machine$integer.max)
    high <- min(.Machine$integer.max,total-2)
    root <- 1/sqrt(info$information)
    ref <- max(low,min(high,total*root[1L]/sum(root)))
    variance <- function(x) root[1L]^2/x+root[2L]^2/(total-x)
    candidates <- c(floor(ref),ceiling(ref))
    optimal <- candidates[which.min(variance(candidates))]
    x <- c(n[1L],floor(total/2),optimal)
    data.frame(plan=c("supplied","balanced","information"),
        n_reference=x,n_comparison=total-x,log_scale_variance=variance(x))
}

# Each complete meta-study is one binomial trial. For unresolved trials
# envelope the limits under failure-as-no-alarm and failure-as-alarm.
panel_rates <- function(values,alpha) {
    studies <- ncol(values)
    k <- rowSums(values<=alpha,na.rm=TRUE)
    miss <- rowSums(!is.finite(values))
    ci <- vapply(seq_along(k),function(i) {
        v <- stats::binom.test(k[i],studies)$conf.int
        if (miss[i]) v[2L] <- stats::binom.test(k[i]+miss[i],studies)$conf.int[2L]
        v
    },numeric(2))
    data.frame(method=names(k),flagged=k,rate=ifelse(miss,NA_real_,k/studies),
        low=ci[1L,],high=ci[2L,],failed=miss,row.names=NULL)
}

panel_assessment <- function(alt,control,target,limit) {
    power <- alt$low>target
    upper <- if (is.null(control)) NA_real_ else control$high
    confirmed <- rep(NA,length(target))
    status <- rep("control_not_checked",length(target))
    if (!is.null(control)) {
        failed <- alt$failed>0L || control$failed>0L
        confirmed <- !failed & power & upper<limit
        status <- if (failed) rep("fit_failure",length(target)) else
            ifelse(confirmed,"confirmed",
                ifelse(alt$high<target | control$low>limit,"outside_limits","inconclusive"))
    }
    data.frame(target=target,lower=alt$low,power_met=power,control_upper=upper,
               confirmed=confirmed,status=status)
}

panel_scenarios <- function(scenarios,panels,n,target,alpha,studies,B,seed,
                            allocation,rule,check_null,false_alarm_limit) {
    cols <- c("location_ref","location_cmp","scale_ref","scale_cmp")
    if (!is.data.frame(scenarios) || !nrow(scenarios) ||
        !all(cols %in% names(scenarios)) ||
        !all(vapply(scenarios[cols],is_numeric_vector,logical(1))) ||
        any(!is.finite(as.matrix(scenarios[cols]))) ||
        any(scenarios$scale_ref<=0 | scenarios$scale_cmp<=0))
        stop("Supply finite numeric location_ref, location_cmp, scale_ref and scale_cmp with positive scales.")
    if (check_null && any(scenarios$scale_ref==scenarios$scale_cmp))
        stop("Supply distinct alternative scales for each paired planning check.")
    lapply(seq_len(nrow(scenarios)),function(i) {
        z <- scenarios[i,cols,drop=FALSE]
        s <- if (!is.null(seed)) (as.double(seed)-2*i)%%.Machine$integer.max
        fit <- tryCatch(mic_panel_power(panels,c(z$location_ref,z$location_cmp),
            c(z$scale_ref,z$scale_cmp),n,target,alpha,studies,B,s,allocation,
            rule,check_null,false_alarm_limit),error=identity)
        if (inherits(fit,"error"))
            return(list(parameters=z,status="unresolved",reason=conditionMessage(fit)))
        list(parameters=z,status="available",result=fit)
    })
}

mic_panel_power <- function(panels,location,scale,n,target=c(.8,.9),alpha=.05,
                            studies=0L,B=999L,seed=NULL,allocation=1,
                            rule=c("joint","recommended"),check_null=FALSE,
                            false_alarm_limit=alpha,scenarios=NULL) {
    rule <- match.arg(rule)
    candidate <- rule=="recommended" && panel_recommendation()=="likelihood"
    if (!is_numeric_vector(allocation) || length(allocation)!=1L ||
        !is.finite(allocation) || allocation<=0)
        stop("The comparison to reference allocation must be positive.")
    if (!is.logical(check_null) || length(check_null)!=1L || is.na(check_null) ||
        !is_numeric_vector(false_alarm_limit) || length(false_alarm_limit)!=1L ||
        !is.finite(false_alarm_limit) || false_alarm_limit<=0 || false_alarm_limit>=1)
        stop("Specify a logical check_null and a false alarm limit between zero and one.")
    q <- panel_planning(panels,location,scale)
    if (!is_numeric_vector(n) || !length(n) || length(n)>2L ||
        !all(vapply(n,is_count,logical(1))) || any(n<2))
        stop("n must specify one or two integer sample sizes of at least two.")
    n <- rep_len(n,2L)
    if (!is_numeric_vector(alpha) || length(alpha)!=1L || !is.finite(alpha) ||
        alpha<1e-12 || alpha>=1) stop("Choose alpha in [1e-12, 1).")
    if (!is_numeric_vector(target) || !length(target) ||
        any(!is.finite(target) | target<=alpha | target>=1))
        stop("Each target must lie between alpha and one.")
    if (!is_count(studies) || !is_count(B) || B<99L)
        stop("Choose a nonnegative integer for studies and an integer B of at least 99.")
    if (!is.null(seed) && !is_count(seed)) stop("seed must be a nonnegative integer.")
    plan <- spread_design(q$info,n,target,alpha,allocation,if(candidate) 3/4 else 2/3)
    if (check_null && (studies==0 || scale[1L]==scale[2L]))
        stop("A paired planning check requires simulations and distinct alternative scales.")
    budget <- panel_budget(B,alpha)
    result <- list(information=q$info,n=n,alpha=alpha,approx_spread=plan$approx,
        fixed_total=panel_allocation(q$info,n),resolution=budget$resolution,
        reachable=budget$reachable,
        balanced=plan$sizes,allocated=plan$allocated,allocation=allocation,
        rule=if(candidate) "likelihood" else "score",studies=studies,B=B,seed=seed,simulation=NULL,
        null=scale[1L]==scale[2L])
    if (studies>0L) {
        if (!budget$reachable) stop("Increase B to resolve the requested alpha.")
        if (!is.null(seed)) {
            had <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
            if (had) previous <- get(".Random.seed",envir=.GlobalEnv)
            on.exit(if (had) assign(".Random.seed",previous,envir=.GlobalEnv)
                    else rm(".Random.seed",envir=.GlobalEnv))
            set.seed(seed)
        }
        counts <- lapply(1:2,function(g) stats::rmultinom(studies,n[g],q$prob[[g]]))
        errors <- character(studies)
        values <- vapply(seq_len(studies),function(i) {
            y <- lapply(counts,function(z) z[,i])
            b <- tryCatch(panel_resample(y,q$grids,B,compare=candidate),error=identity)
            if (inherits(b,"error")) {
                errors[i] <<- conditionMessage(b)
                return(c(spread=NA_real_,bonferroni=NA_real_,joint=NA_real_))
            }
            c(spread=b$p.spread,bonferroni=b$p.combined,joint=if(candidate) b$p.candidate else b$p.joint)
        },numeric(3))
        result$errors <- errors
        result$simulation <- panel_rates(values,alpha)
        result$trials <- t(values)
        alt <- result$simulation[3L,]
        if (check_null) {
            control <- mic_panel_power(panels,location,rep(scale[1L],2),n,target,alpha,
                studies,B,if(!is.null(seed)) (as.double(seed)-1)%%.Machine$integer.max,
                allocation,rule)
            result$control <- control$simulation
            result$control_trials <- control$trials
            result$control_errors <- control$errors
            result$control_seed <- control$seed
            result$false_alarm_limit <- false_alarm_limit
        }
        if (!result$null)
            result$assessment <- panel_assessment(alt,
                if (check_null) result$control[3L,],target,false_alarm_limit)
    }
    if (!is.null(scenarios))
        result$sensitivity <- panel_scenarios(scenarios,panels,n,target,alpha,studies,
            B,seed,allocation,rule,check_null,false_alarm_limit)
    structure(result,class="mic_panel_power")
}

# Rates of simulated studies as percentages
panel_show_rates <- function(z,...) {
    pct <- function(v) ifelse(is.na(v),"-",paste0(mdc_value(100*v),"%"))
    print(data.frame(test=c(spread="spread alone",bonferroni="spread and shape, each at half the level",joint="spread and shape together")[z$method],studies=z$flagged,percentage=pct(z$rate),low=pct(z$low),high=pct(z$high),failed=z$failed),
        row.names=FALSE,...)
}

panel_show_assessment <- function(z,...) {
    pct <- function(v) ifelse(is.na(v),"-",paste0(mdc_value(100*v),"%"))
    print(data.frame(chance_wanted=pct(z$target),lower_limit=pct(z$lower),reached=z$power_met,false_alarms_up_to=pct(z$control_upper),
        confirmed=z$confirmed,status=gsub("_"," ",z$status)),row.names=FALSE,...)
}

panel_show_total <- function(z,...) {
    mdc_say("The same total number of isolates divided in three ways (a smaller variance is better)")
    print(data.frame(plan=c(supplied="as given",balanced="equal groups",information="best for the spread")[z$plan],
        n_reference=z$n_reference,n_comparison=z$n_comparison,variance_of_log_spread=signif(z$log_scale_variance,3)),row.names=FALSE,...)
}

print.mic_panel_power <- function(x,...) {
    mdc_say("Plan for a test of the spread of the MICs: do the MICs of one group lie further apart than those of the other? ",
        "It does not plan a study of whether one group has higher MICs.")
    if (x$null) mdc_say("Both groups are planned with the same spread, so there is no difference in spread to find and no number of isolates to give.")
    else mdc_say("With ",x$n[1]," isolates in the reference group and ",x$n[2]," in the comparison group the chance to show the planned difference in spread is about ",
        mdc_value(100*x$approx_spread),"% (two-sided ",format(100*x$alpha),"% level).")
    mdc_say("For a shift of the MICs, mic_information_ladder() gives the number of isolates from MICs of the two groups that are already at hand.")
    for (s in panel_plan_words(x$information)) mdc_say(s)
    if (!x$null) {
        cat("Isolates per group for a given chance, equal groups\n")
        print(data.frame(chance=paste0(format(100*x$balanced$target),"%"),test_of_spread=x$balanced$spread_n,
            joint_candidate=x$balanced$joint_candidate_n),row.names=FALSE,...)
        mdc_say("The joint candidates are for the test of spread and shape together. They are a first guess; check them by simulation (studies above 0).")
        if (!is.null(x$allocation) && x$allocation!=1) {
            mdc_say("Joint candidates with ",x$allocation," isolates of the comparison group for each one of the reference group")
            print(data.frame(chance=paste0(format(100*x$allocated$target),"%"),x$allocated[c("n_reference","n_comparison")]),row.names=FALSE,...)
        }
    }
    if (!is.null(x$fixed_total)) panel_show_total(x$fixed_total,...)
    if (!is.null(x$simulation)) {
        mdc_say(x$studies," simulated studies with ",x$n[1]," and ",x$n[2]," isolates: ",
            if (x$null) "false alarms" else "studies that show the difference",", with 95% limits")
        panel_show_rates(x$simulation,...)
        if (!is.null(x$control)) {
            cat("The same with equal spread: false alarms (accepted up to ",format(100*x$false_alarm_limit),"%)\n",sep="")
            panel_show_rates(x$control,...)
        }
        if (!is.null(x$assessment)) panel_show_assessment(x$assessment,...)
    }
    if (!is.null(x$sensitivity)) {
        for (i in seq_along(x$sensitivity)) {
            a <- x$sensitivity[[i]]
            p <- a$parameters
            mdc_say("Other plan ",i,": MIC50 ",signif(2^p$location_ref,3)," and ",signif(2^p$location_cmp,3)," mg/L, spread (scale of log2 MIC) ",
                p$scale_ref," and ",p$scale_cmp,".",if (a$status=="unresolved") paste0(" Not available: ",a$reason) else
                if (!isTRUE(a$result$null)) paste0(" Chance to show the difference in spread: about ",mdc_value(100*a$result$approx_spread),"%."))
            if (a$status!="unresolved") {
                panel_show_total(a$result$fixed_total,...)
                if (!is.null(a$result$assessment)) panel_show_assessment(a$result$assessment,...)
            }
        }
    }
    invisible(x)
}
