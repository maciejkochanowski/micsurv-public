# A change in log location must be zero for finite intervals, nonnegative
# for right tails and nonpositive for left tails. Along any such direction
# with at least one strict inequality the likelihood increases at every
# finite coefficient vector for each of the three supported distributions.
location_witness <- function(problem, target = NULL) {
    a <- problem$constraints
    directions <- problem$directions
    rhs <- c(rep(0, nrow(a) - 1L), 1)
    if (!is.null(target)) {
        a <- rbind(a, as.numeric(target) / problem$size)
        directions <- c(directions, ">=")
        rhs <- c(rhs, 1)
    }
    solution <- lpSolve::lp("min", rep(0, 2L*ncol(a)), cbind(a, -a), directions, rhs)
    if (solution$status == 2L) return(NULL)
    if (solution$status == 0L) {
        i <- seq_len(ncol(a))
        d <- solution$solution[i] - solution$solution[ncol(a) + i]
        value <- drop(a %*% d)
        tol <- 128 * .Machine$double.eps * (1 + drop(abs(a) %*% abs(d)))
        valid <- ifelse(directions == "=", abs(value - rhs) <= tol, value >= rhs - tol)
        if (all(valid) && all(tol[rhs > 0] < 0.01))
            return(d / problem$size)
    }
    stop(errorCondition("Numerically unresolved one-sided MIC location direction.",
                        class = "micsurv_location_unresolved"))
}

check_location_boundary <- function(x, y) {
    status <- y[, "status"]
    if (all(status == 3L)) return(invisible(NULL))
    size <- apply(abs(x), 2L, max)
    size[size == 0] <- 1
    design <- sweep(x, 2L, size, "/")
    fixed <- unique(design[status %in% c(1L, 3L), , drop = FALSE])
    if (nrow(fixed) >= ncol(x) && qr(fixed)$rank == ncol(x)) return(invisible(NULL))
    signed <- unique(rbind(design[status == 0L, , drop = FALSE],
                          -design[status == 2L, , drop = FALSE]))
    if (!nrow(signed)) return(invisible(NULL))
    problem <- list(constraints = rbind(fixed, signed, colSums(signed)),
                    directions = c(rep("=", nrow(fixed)), rep(">=", nrow(signed)+1L)),
                    size = size)
    witness <- location_witness(problem)
    if (!is.null(witness)) {
        movement <- drop(x %*% witness)
        cols <- colnames(x)[abs(witness*size) > 1e-8 * max(abs(witness*size))]
        stop(errorCondition(paste0("No finite joint AFT location estimate: one-sided MIC ",
            "readings permit an improving direction involving ", paste(cols, collapse=", "),
            ". The MICs that decide on it are all only limits (<= or >), so the ratio has no finite value. ",
            "mic_cutoff_scan() and mic_quantile_bounds() still compare the groups."),
            class = "micsurv_location_unbounded", problem = problem, witness = witness,
            moving_rows = which(abs(movement) > 1e-8 * max(abs(movement)))))
    }
}

location_ratio_status <- function(condition, dx) {
    if (!inherits(condition, "micsurv_location_unbounded")) {
        if (inherits(condition, "micsurv_location_unresolved")) return("location_unresolved")
        return("fit_failed")
    }
    tryCatch({
        if (!is.null(location_witness(condition$problem, dx)) ||
            !is.null(location_witness(condition$problem, -dx))) "unbounded_contrast"
        else "no_finite_joint_fit"
    }, micsurv_location_unresolved = function(e) "location_unresolved")
}
