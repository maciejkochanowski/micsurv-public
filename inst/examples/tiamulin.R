# After library(micsurv), source this file and call analyse_tiamulin().
read_tiamulin <- function(path = system.file("extdata", "joerling", package = "micsurv",
                                               mustWork = TRUE)) {
    records <- read.csv(file.path(path, "frequencies.csv"), stringsAsFactors = FALSE,
                        colClasses = c(farm = "character"))
    grid <- read.csv(file.path(path, "panel.csv"))$mg_L
    records$period <- factor(records$period, levels = c("1990-2004", "2005-2016"))
    records$bounds <- mic_to_interval(records$mic, panel = grid)
    records
}

analyse_tiamulin <- function(dest = NULL, n_boot = 999L, seed = 190928L,
                             families = c("lognormal", "loglogistic", "weibull"),
                             uncertainty = c("model", "cluster_bootstrap", "cluster_jackknife_t")) {
    data <- read_tiamulin()
    periods <- data.frame(period = factor(levels(data$period), levels = levels(data$period)))
    farm_counts <- xtabs(n ~ farm + period, data)
    farms <- data.frame(farm = rownames(farm_counts), early = as.integer(farm_counts[, 1L]),
                        late = as.integer(farm_counts[, 2L]), stringsAsFactors = FALSE)
    analyses <- lapply(families, function(family) {
        fit <- fit_micsurv(bounds ~ period, data, dist = family, cluster = farm,
                           count = n, n_boot = n_boot, seed = seed)
        result <- cluster_contrast(fit, profiles = periods, contrast = c(1L, 2L),
                                   group = "period", uncertainty = uncertainty)
        list(contrasts = data.frame(dist = family, result$table),
             deletions = data.frame(dist = family, result$deletions))
    })
    bind <- function(name) {
        table <- do.call(rbind, lapply(analyses, "[[", name))
        rownames(table) <- NULL
        table
    }
    out <- list(contrasts = bind("contrasts"), deletions = bind("deletions"), farms = farms)
    if (!is.null(dest)) {
        dir.create(dest, recursive = TRUE, showWarnings = FALSE)
        files <- c("real-contrast.csv", "real-deletions.csv", "farm-period-counts.csv")
        for (i in seq_along(files))
            write.csv(out[[i]], file.path(dest, files[i]), row.names = FALSE)
    }
    out
}
