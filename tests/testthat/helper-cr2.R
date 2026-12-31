# A clustered dilution data set for the cluster-robust tests. The default is the
# design these corrections exist for: unequal cluster sizes with the comparison
# group concentrated in some of them. With balanced = TRUE every cluster has the
# same size and an even split, where CR1 and CR2 should nearly agree.
cr2_test_data <- function(balanced = FALSE, seed = 20261216L) {
    sizes <- if (balanced) rep(60L, 8L) else c(140L, 90L, 70L, 55L, 45L, 35L, 30L, 25L, 20L)
    share <- if (balanced) rep(0.5, 8L) else c(0.10, 0.14, 0.06, 0.12, 0.08, 0.18, 0, 0, 0)
    grid <- 2^(-5:3)
    cluster <- rep(seq_along(sizes), sizes)
    set.seed(seed)
    x <- stats::rbinom(sum(sizes), 1L, share[cluster])
    intercept <- stats::rnorm(length(sizes), 0, 0.35)[cluster]
    mic <- exp(-2 + intercept + log(8) * x + 0.6 * stats::rlogis(sum(sizes)))
    below <- findInterval(mic, grid, left.open = TRUE)
    reading <- ifelse(below == 0L, paste0("<=", grid[1]),
               ifelse(below == length(grid), paste0(">", grid[length(grid)]),
                      format(grid[below + 1L], trim = TRUE, drop0trailing = TRUE)))
    out <- data.frame(x = x, cl = cluster)
    out$bounds <- mic_to_interval(reading, panel = grid)
    out
}
