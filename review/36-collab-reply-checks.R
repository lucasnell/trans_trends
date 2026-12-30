# Numbers on the corrected data for the reply to the collaborator's comments
# on S1-S4 (review/collab-reply-stats.html), replacing ones that came from
# the old data in review/02, 03, and 04. Run from project root:
#   Rscript review/36-collab-reply-checks.R > review/36-collab-reply-checks-output.txt 2>&1

source("review/32-ext-helpers.R")
suppressPackageStartupMessages(library(lubridate))
options(width = 120, pillar.width = 120)

# ---- 1. Sampling-window sensitivity (as in review/02, corrected samples) ----
# Run scripts/00-clean-data-round1.R without writing data/myv_arth.csv, then
# take its sample-level pitfall data (`pit`) through the same filters as
# `pit_clean`, before summing to plot-years.
ex <- parse("scripts/00-clean-data-round1.R")
is_write <- vapply(ex, \(e) grepl("write_csv", paste(deparse(e), collapse = "")), logical(1))
stopifnot(sum(is_write) == 1)
env00 <- new.env(parent = globalenv())
invisible(capture.output(suppressMessages(for (e in ex[!is_write]) eval(e, env00))))
taxa <- c("cara", "stap", "opil", "gnap", "sheet", "lyco")
long <- env00$pit |>
    filter(lakeid == "myv", dist != 200, trans != "kal2", !is.na(setdate)) |>
    mutate(year = year(coldate), sheet = aran_other + liny,
           daysout = as.numeric(coldate - setdate),
           set_doy = yday(setdate), col_doy = yday(coldate)) |>
    rename(lyco = lyco_total) |>
    select(trans, dist, year, set_doy, col_doy, daysout, all_of(taxa)) |>
    pivot_longer(all_of(taxa), names_to = "taxon", values_to = "count") |>
    filter(!is.na(count))
# Check: plot-year sums equal data/myv_arth.csv
chk <- long |> group_by(trans, dist, year, taxon) |>
    summarize(count = sum(round(count)), days = sum(daysout), .groups = "drop") |>
    # untruncated file (data/myv_arth.csv is truncated since 2026/12/23):
    inner_join(read_csv(pipe("git show 29034cd:data/myv_arth.csv"), show_col_types = FALSE),
               by = c("trans", "dist", "year", "taxon"))
cat("Plot-year rows matched to data/myv_arth.csv:", nrow(chk),
    "; mismatched counts:", sum(chk$count.x != chk$count.y),
    "; mismatched days:", sum(chk$days != chk$season_days), "\n")
stopifnot(nrow(chk) == 1152, all(chk$count.x == chk$count.y), all(chk$days == chk$season_days))

lo <- 160; hi <- 205
slope_fun <- function(dd) {
    dd |> group_by(taxon) |> group_modify(\(x, ...) {
        f <- lm(lr ~ year + factor(paste(trans, dist)), data = x)
        tibble(slope = coef(f)[["year"]], se = sqrt(vcov(f)["year", "year"]))
    }) |> ungroup()
}
rate_tbl <- \(ll) ll |> group_by(trans, dist, year, taxon) |>
    summarize(lr = log(sum(round(count) + 0.5) / sum(daysout)), .groups = "drop")
win <- filter(long, set_doy >= lo, col_doy <= hi)
cat(sprintf("\n== Within-plot OLS slope of log(rate) on year; window DOY %d-%d ==\n", lo, hi))
cat("SEs ignore autocorrelation; not the paper's model.\n")
left_join(slope_fun(rate_tbl(long)), slope_fun(rate_tbl(win)), by = "taxon",
          suffix = c("_all", "_window")) |>
    mutate(taxon = factor(taxon, levels = taxa_lvls),
           pct_change = round(100 * (slope_window / slope_all - 1)),
           across(where(is.double) & !pct_change, \(x) round(x, 4))) |>
    arrange(taxon) |> print()
cat("Plot-years in window subset:", nrow(distinct(win, trans, dist, year)), "of",
    nrow(distinct(long, trans, dist, year)), "\n")

# ---- 2. Share of midges_z variance among years (as in review/04) ----
d <- new_fit_data()
cat("\n== midges_z variance among years (R^2 of midges_z ~ year) ==\n")
cat(round(summary(lm(midges_z ~ factor(year), data = d))$r.squared, 3), "\n")

# ---- 3. Total % change from beta alone vs. long-run, current model ----
f <- read_rds(fit_rds("A_pkg"))
B <- rstan::extract(f$stan, "beta")[[1]]
phi <- rstan::extract(f$stan, "phi")[[1]]
ts_first <- match(seq_len(ncol(phi)), f$stan_data$p_groups)
tz <- max(d$time_z)
q <- \(x) sprintf("%.0f [%.0f, %.0f]", median(x), quantile(x, 0.025), quantile(x, 0.975))
cat("\n== Current model (fit A_pkg, corrected data): total % change 2008-2019 ==\n")
tibble(taxon = taxa_lvls,
       beta_alone = map_chr(seq_along(taxa_lvls), \(i) q(100 * (exp(B[, ts_first[i], 3] * tz) - 1))),
       long_run = map_chr(seq_along(taxa_lvls), \(i)
           q(100 * (exp(B[, ts_first[i], 3] * tz / (1 - phi[, i])) - 1)))) |>
    as.data.frame() |> print()
