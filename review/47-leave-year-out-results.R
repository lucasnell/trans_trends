# Results of the leave-one-year-out cross-validation (S7; fits in review/46).
# elpd: summed log probability of the held-out counts; higher is better. SEs of
# differences use the 12 years as units. Run from project root:
#   Rscript review/47-leave-year-out-results.R > review/47-leave-year-out-results-output.txt 2>&1

source("scripts/00-preamble.R")
options(width = 140)
d <- read_rds(data_rds)
fl <- list.files("rds_files/review/loyo", "^(main|L1|L2|Lead)-[0-9]{4}\\.rds$", full.names = TRUE)
r <- map(fl, read_rds)
stopifnot(length(r) == 48)
cat("== Sampler health, worst over the 12 fits of each model; MC = largest difference in\n",
    "   a year's elpd between two halves of the draws ==\n", sep = "")
map_dfr(r, \(x) tibble(model = x$model, !!!x$health, MC = abs(diff(x$halves)))) |> group_by(model) |>
    summarize(fits = n(), divergent = sum(divergent), treedepth = sum(treedepth),
              max_rhat = round(max(max_rhat), 3), min_neff = round(min(min_neff)), MC = round(max(MC), 1)) |>
    as.data.frame() |> print()

p <- map_dfr(r, \(x) tibble(model = x$model, row = x$row, elpd = x$elpd)) |>
    pivot_wider(names_from = model, values_from = elpd) |> arrange(row)
stopifnot(identical(p$row, seq_len(nrow(d))), !anyNA(p))
p <- bind_cols(p, select(d, year, taxon))
se <- \(x) sqrt(length(x)) * sd(x)
mods <- c("main", "L1", "L2", "Lead")
cat("\n== Total elpd, and the same as an information criterion: LOYOIC = -2 * elpd (lower is\n",
    "   better). Differences are from main; SEs use years as units ==\n", sep = "")
print(map_dfr(mods, \(m) { z <- tapply(p[[m]] - p$main, p$year, sum)
    tibble(model = m, elpd = sum(p[[m]]), LOYOIC = -2 * elpd, diff_LOYOIC = -2 * sum(z), se_diff = 2 * se(z),
           years_better = sum(z > 0)) }) |> mutate(across(where(is.double), \(x) round(x, 1))) |> as.data.frame())
cat("\n== Differences (positive = first model better), SE with years as units ==\n")
cmp <- list("L1 - main" = p$L1 - p$main, "L2 - main" = p$L2 - p$main, "Lead - main" = p$Lead - p$main, "L1 - Lead" = p$L1 - p$Lead)
by_y <- sapply(cmp, \(z) tapply(z, p$year, sum))
print(data.frame(diff = round(colSums(by_y), 1), se_year = round(apply(by_y, 2, se), 1),
                 years_better = colSums(by_y > 0)))
cat("\n== By held-out year ==\n"); print(round(by_y, 1))
cat("\n== Without 2011-2013 (midge crash and recovery) ==\n")
print(round(colSums(by_y[!rownames(by_y) %in% 2011:2013, ]), 1))
cat("\n== By taxon ==\n"); print(round(sapply(cmp, \(z) tapply(z, p$taxon, sum)), 1))
cat("\n== Differences in LOYOIC from the best (lowest) model ==\n")
tot <- -2 * colSums(p[mods]); best <- names(which.min(tot))
print(map_dfr(names(sort(tot)), \(m) { z <- tapply(p[[m]] - p[[best]], p$year, sum)
    tibble(model = m, LOYOIC = tot[[m]], delta = -2 * sum(z), se = 2 * se(z),
           years_better_than_best = sum(z > 0)) }) |>
    mutate(across(where(is.double), \(x) round(x, 1))) |> as.data.frame())
