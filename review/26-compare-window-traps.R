# Do annual midge totals from our infall traps track the Mývatn window-trap
# series (Einarsson et al. 2026, Aquatic Ecology 60:58,
# doi:10.1007/s10452-026-10294-2)? Window traps run all summer, so they give
# season-wide annual counts. Focus: is our 2014 value (mid-June samples
# missing) out of line? Run from project root:
#   Rscript review/26-compare-window-traps.R > review/26-compare-window-traps-output.txt 2>&1
# The output contains values derived from the window-trap data and is not
# tracked in git either.

suppressPackageStartupMessages({
    library(tidyverse)
    library(readxl)
})
# Not tracked in git; download from https://doi.org/10.6084/m9.figshare.30471884
# and save as this file:
wt_file <- "data/external/Einarsson_Myvatn_midge_time_series.xlsx"
invisible(capture.output(suppressMessages(suppressWarnings(
    source("scripts/00-clean-data-round1.R")))))

# ---- Window traps: count.weighted = equal-weighted mean of two traps ----
wt <- read_excel(wt_file) |>
    mutate(count.weighted = as.numeric(count.weighted))
cat("Window-trap datasets, species, and trap pairs for Tagr and Chis:\n")
wt |> filter(sp %in% c("Tagr", "Chis")) |> distinct(dataset, sp, trap1, trap2) |> print()
wt_y <- wt |>
    filter(year >= 2008, year <= 2019) |>
    group_by(dataset, year) |>
    summarize(Tagr = sum(count.weighted[sp == "Tagr"]),
              Chis = sum(count.weighted[sp == "Chis"]),
              all_sp = sum(count.weighted), .groups = "drop")

# ---- Our infall traps: annual mean over the 15 analysed plots ----
ours <- inf_clean |>
    filter(trans %in% c("btl", "hag", "kal", "non", "vin"), dist %in% c(5, 50, 150)) |>
    group_by(year) |>
    summarize(plots = n(),
              small_per_day = mean(small_midges / midge_days),
              big_per_day = mean(big_midges / midge_days),
              all_per_day = mean(midges / midge_days),
              small_total = mean(small_midges),
              days = mean(midge_days), .groups = "drop")

j <- inner_join(ours, wt_y, by = "year", relationship = "many-to-many")
cat("\nYear-by-year values (our means over plots; window-trap weighted counts):\n")
j |> select(dataset, year, days, small_per_day, big_per_day, Tagr, Chis, all_sp) |>
    mutate(across(c(small_per_day, big_per_day, Tagr, Chis, all_sp), \(x) signif(x, 3))) |>
    arrange(dataset, year) |> print(n = Inf)

cat("\nPearson correlation of log values across years 2008-2019:\n")
for (ds in unique(j$dataset)) {
    d <- filter(j, dataset == ds)
    cat(sprintf("dataset %d: small/day vs Tagr %.2f | big/day vs Chis %.2f | all/day vs all species %.2f | small total vs Tagr %.2f\n",
                ds, cor(log(d$small_per_day), log(d$Tagr)),
                cor(log(d$big_per_day), log(d$Chis)),
                cor(log(d$all_per_day), log(d$all_sp)),
                cor(log(d$small_total), log(d$Tagr))))
}

# Is 2014 out of line? Fit log(our small/day) ~ log(Tagr) without 2014 and see
# where 2014 falls relative to the leave-out prediction.
cat("\n2014 check: log(small midges/day) ~ log(Tagr), fitted without 2014\n")
for (ds in unique(j$dataset)) {
    d <- filter(j, dataset == ds)
    m <- lm(log(small_per_day) ~ log(Tagr), data = filter(d, year != 2014))
    res <- residuals(m)
    p <- predict(m, newdata = filter(d, year == 2014), se.fit = FALSE)
    obs <- log(d$small_per_day[d$year == 2014])
    cat(sprintf("dataset %d: 2014 residual %.2f (obs/pred = %.2f); other years' residual SD %.2f, range %.2f to %.2f\n",
                ds, obs - p, exp(obs - p), sd(res), min(res), max(res)))
    cat("  residuals by year:",
        paste0(d$year[d$year != 2014], " ", sprintf("%.2f", res), collapse = ", "), "\n")
}
