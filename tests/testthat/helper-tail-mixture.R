# Turn latent MIC values into the readings a panel would record.
tail_reading <- function(value, grid) {
    below <- findInterval(value, grid, left.open = TRUE)
    ifelse(below == 0L, paste0("<=", grid[1L]),
    ifelse(below == length(grid), paste0(">", grid[length(grid)]),
           format(grid[below + 1L], trim = TRUE, drop0trailing = TRUE)))
}
