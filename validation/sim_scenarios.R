# The conditions of sim_operating.R. Usage: Rscript sim_scenarios.R OUT_CSV
# block size: no difference between the groups (delta = 0); block power: delta of half and one dilution.
out <- commandArgs(TRUE)[1]
base <- list(mu = 0, sd = 1.2, error = "logistic", plate_low = -2, plate_high = 4, breakpoint = 4, tau_lab = .5,
             tau_int = 0, int_groups = 2, unequal = FALSE, delta = 0, tail = FALSE)
row <- function(...) { r <- utils::modifyList(base, list(...)); as.data.frame(r, stringsAsFactors = FALSE) }
s <- list()
# one laboratory, isolates as units: sizes and censoring on the plate (centre, heavy left, heavy right)
for (n in c(20, 50, 150, 500)) for (mu in c(0, -2.5, 3.5)) s[[length(s) + 1]] <- row(block = "size_isolates", labs = 1, n_lab = n, mu = mu, tau_lab = 0)
# few laboratories (the variant of 0.7.2 for 2 to 5), laboratory levels only, and with laboratory-by-group shifts
for (L in 2:6) for (ti in c(0, .35)) s[[length(s) + 1]] <- row(block = "size_few_labs", labs = L, n_lab = 60, tau_int = ti)
# many laboratories: no mean difference (shifts of laboratory by year in both years) and Table S6 (comparison group only)
for (L in c(8, 10, 12, 20, 38)) for (ti in c(0, .35, .70)) for (ig in if (ti == 0) 2 else 1:2)
    s[[length(s) + 1]] <- row(block = "size_many_labs", labs = L, n_lab = 40, tau_int = ti, int_groups = ig)
# unequal laboratories
for (L in c(5, 12, 38)) s[[length(s) + 1]] <- row(block = "size_unequal", labs = L, n_lab = 40, unequal = TRUE)
# power: shift of the whole distribution or of its lower 30% only
for (L in c(1, 5, 12, 38)) for (dl in c(.5, 1)) for (tl in c(FALSE, TRUE))
    s[[length(s) + 1]] <- row(block = "power", labs = L, n_lab = if (L == 1) 150 else if (L == 5) 60 else 40, delta = dl, tail = tl,
                              tau_lab = if (L == 1) 0 else .5)
s <- do.call(rbind, s)
s$row <- seq_len(nrow(s))
utils::write.csv(s, out, row.names = FALSE)
cat(nrow(s), "conditions\n")
