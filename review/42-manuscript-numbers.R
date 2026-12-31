# Recomputes the numbers in the manuscript draft (main-trans_trends_ms.pdf,
# 2026/09/30) from the new data and the main refit. Each definition is first
# checked on the old data and fit against the value printed in the draft.
# Run from project root:
#   Rscript review/42-manuscript-numbers.R > review/42-manuscript-numbers-output.txt 2>&1

source("scripts/00-preamble.R")
options(width = 150)
dat <- list(old = read_rds("rds_files/review/data-fit-old.rds"), new = read_rds(data_rds))
fit <- list(old = read_rds("rds_files/review/model-fit-old.rds"), new = read_rds(model_rds))

# ---- Fold changes in mean catch rates (Results lines 182-192) ----
# Ratio of the highest to the lowest group mean, three ways of averaging:
fold <- function(rate, g) {
    f <- \(m) max(m) / min(m)
    c(arith = f(tapply(rate, g, mean)),
      geom = if (all(rate > 0)) f(exp(tapply(log(rate), g, mean))) else NA,
      log1p = f(expm1(tapply(log1p(rate), g, mean))))
}
cat("== Fold changes; the draft gives midges 44 (year) and 30 (distance), ground\n",
    "   spiders 18 and wolf spiders 21 (year), rove beetles 38 (distance) ==\n", sep = "")
map_dfr(names(dat), \(v) {
    d <- dat[[v]]
    m <- distinct(d, trans, distance, year, midges, midge_days) |> mutate(r = midges / midge_days)
    a <- d |> mutate(r = count / season_days)
    bind_rows(
        tibble(what = "midges", by = c("year", "distance"),
               as_tibble(rbind(fold(m$r, m$year), fold(m$r, m$distance)))),
        map_dfr(taxa_lvls, \(tx) { x <- filter(a, taxon == tx)
            tibble(what = tx, by = c("year", "distance"),
                   as_tibble(rbind(fold(x$r, x$year), fold(x$r, x$distance)))) })) |>
        mutate(data = v)
}) |>
    pivot_wider(names_from = data, values_from = c(arith, geom, log1p)) |>
    mutate(across(where(is.numeric), \(x) round(x, 1))) |> as.data.frame() |> print()
for (v in names(dat)) {
    m <- distinct(dat[[v]], trans, distance, year, midges, midge_days)
    r <- tapply(log(m$midges / m$midge_days), m$year, mean)
    cat(v, "data: lowest midge year", names(r)[which.min(r)], ", highest", names(r)[which.max(r)], "\n")
}

cat("\n== Total catch by taxon (Discussion line 284: the two most abundant taxa) ==\n")
print(sapply(dat, \(d) tapply(d$count, d$taxon, sum)))

# ---- Coefficients (medians, 68% and 95% intervals) ----
q5 <- \(x, null = 0) sprintf("%.2f [%.2f, %.2f] [%.2f, %.2f] P=%.2f", median(x), quantile(x, .16),
                   quantile(x, .84), quantile(x, .025), quantile(x, .975), mean(x > null))
est <- lapply(names(fit), \(v) {
    s <- fit[[v]]$stan; sd_ <- fit[[v]]$stan_data
    a <- rstan::extract(s, "alpha")[[1]]; b <- rstan::extract(s, "sig_beta")[[1]]
    B <- rstan::extract(s, "beta")[[1]]; phi <- rstan::extract(s, "phi")[[1]]
    f1 <- match(seq_along(taxa_lvls), sd_$p_groups)
    stopifnot(identical(gsub("^taxon", "", fit[[v]]$ar_names), taxa_lvls),
              identical(colnames(sd_$x), c("(Intercept)", "midges_z", "time_z", "dist_z")))
    d <- dat[[v]]; tz <- max(d$time_z); m10 <- log(10) / sd(log(d$midges / d$midge_days))
    pc <- \(x) 100 * (exp(x) - 1)
    out <- c(set_names(map_chr(2:4, \(k) q5(a[, k])), paste("mean", c("midges", "time", "distance"))),
             set_names(map_chr(1:6, \(k) q5(b[, k])),
                       paste("SD", c("taxa int.", "plot int.", "site int.", "midges", "time", "distance"))),
             sig_proc = q5(rstan::extract(s, "sig_proc")[[1]]),
             sig_obs = q5(rstan::extract(s, "sig_obs")[[1]]))
    for (k in 2:4) out <- c(out, set_names(map_chr(1:6, \(i) q5(B[, f1[i], k])),
                                           paste(c(NA, "midges", "time", "distance")[k], taxa_lvls)))
    out <- c(out, set_names(map_chr(1:6, \(i) q5(phi[, i])), paste("phi", taxa_lvls)))
    pick <- match(c("sheet", "lyco", "gnap", "cara", "stap", "opil"), taxa_lvls)
    for (i in pick) out <- c(out, set_names(
        c(q5(pc(B[, f1[i], 3] * tz)), q5(pc(B[, f1[i], 3] * tz / (1 - phi[, i]))),
          q5(exp(B[, f1[i], 2] * m10), 1), q5(exp(B[, f1[i], 2] * m10 / (1 - phi[, i])), 1)),
        paste(c("time % beta alone", "time % long-run", "midges 10x one year", "midges 10x sustained"),
              taxa_lvls[i])))
    out
})
cat("\n== Median [68%] [95%] posterior probability above 0 (above 1 for multipliers) ==\n",
    "   (draft: ground-spider midge slope 0.33, 1.59-fold; sheet weavers -58.5% and\n",
    "   wolf spiders -74.2% over the study) ==\n", sep = "")
print(data.frame(quantity = names(est[[1]]), old = est[[1]], new = est[[2]], row.names = NULL), right = FALSE)
cat("\nR", as.character(getRversion()), " rstan", as.character(packageVersion("rstan")), "\n")
