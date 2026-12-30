# S4: truncates every year's sampling season at the same calendar day and
# builds the model data from the truncated samples. The end of sampling moved
# later over the study (median last collection day-of-year 204 in 2009, 230
# in 2017; 01), while the start shows no trend, so only the end is truncated.
#
# Cutoff: 07/23, the earliest of the 12 yearly median last-collection dates
# (2009). The rule is fixed by the sampling schedule, not by model results.
# Samples collected after the cutoff are cut at the cutoff: a sample set
# before 07/23 and collected after it keeps the fraction of its days that
# fall before the cutoff, and the same fraction of its count (this assumes a
# constant catch rate within that one sample). Samples set on or after the
# cutoff are dropped. Pitfalls (response) and infalls (midges) are truncated
# the same way, so both are measured over the same part of the season.
#
# Writes rds_files/review/data-fit-trunc.rds (untracked). The truncation was
# later moved into scripts/00-clean-data-round1.R (2026/12/23); this script
# checks that data/myv_arth.csv now equals the truncated table here, and that
# with no cutoff the code reproduces the untruncated file (commit 29034cd). Run from project root:
#   Rscript review/37-window-truncation.R > review/37-window-truncation-output.txt 2>&1

source("review/32-ext-helpers.R")
suppressPackageStartupMessages(library(lubridate))
options(width = 120, pillar.width = 120)

# ---- Sample-level data from scripts/00-clean-data-round1.R (no file written) ----
ex <- parse("scripts/00-clean-data-round1.R")
is_write <- vapply(ex, \(e) grepl("write_csv", paste(deparse(e), collapse = "")), logical(1))
stopifnot(sum(is_write) == 1)
env00 <- new.env(parent = globalenv())
invisible(capture.output(suppressMessages(for (e in ex[!is_write]) eval(e, env00))))

taxa <- c("lyco", "sheet", "gnap", "opil", "acar", "stap", "cara")
# Same filters as `pit_clean`:
pit_s <- env00$pit |>
    filter(lakeid == "myv", dist != 200, trans != "kal2", !is.na(setdate)) |>
    mutate(year = year(coldate), sheet = aran_other + liny) |>
    rename(acar = acar_total, lyco = lyco_total) |>
    select(trans, dist, year, setdate, coldate, all_of(taxa)) |>
    pivot_longer(all_of(taxa), names_to = "taxon", values_to = "count") |>
    filter(!is.na(count))
# Same filters as `inf_clean`:
inf_s <- env00$inf |>
    filter(lakeid == "myv", !is.na(setdate)) |>
    mutate(year = year(coldate), bgch = bgch / fract_bgch, smch = smch / fract_smch,
           midges = bgch + smch) |>
    filter(!is.na(midges)) |>
    select(trans, dist, year, setdate, coldate, midges, smch, bgch)

# Fraction of each sample's days before the cutoff (cutoff = NULL: no truncation)
cut_frac <- function(dd, cutoff) {
    if (is.null(cutoff)) return(mutate(dd, frac = 1, days = as.numeric(coldate - setdate)))
    cdate <- make_date(dd$year, month(cutoff), mday(cutoff))
    dd |> mutate(days = pmax(0, as.numeric(pmin(coldate, cdate) - setdate)),
                 frac = days / as.numeric(coldate - setdate)) |>
        filter(days > 0)
}
# Plot-year table in the layout of data/myv_arth.csv (counts rounded per
# sample, as in `pit_clean`; prorated sums are rounded again at the end)
build_myv <- function(cutoff) {
    pc <- cut_frac(pit_s, cutoff) |>
        group_by(trans, dist, year, taxon) |>
        summarize(count = round(sum(round(count) * frac)),
                  first_day = min(setdate), last_day = max(pmin(coldate, setdate + days)),
                  season_days = sum(days), .groups = "drop")
    ic <- cut_frac(inf_s, cutoff) |>
        group_by(trans, dist, year) |>
        summarize(midges = sum(midges * frac), small_midges = sum(smch * frac),
                  big_midges = sum(bgch * frac), midge_days = sum(days), .groups = "drop")
    left_join(pc, ic, by = join_by(trans, dist, year))
}

# Check: with no truncation this reproduces the untruncated data/myv_arth.csv
myv <- read_csv(pipe("git show 29034cd:data/myv_arth.csv"), col_types = cols())
full <- build_myv(NULL)
chk <- inner_join(full, myv, by = c("trans", "dist", "year", "taxon"))
stopifnot(nrow(full) == nrow(myv), nrow(chk) == nrow(myv),
          all(chk$count.x == chk$count.y), all(chk$season_days.x == chk$season_days.y),
          isTRUE(all.equal(chk$midges.x, chk$midges.y)),
          all(chk$midge_days.x == chk$midge_days.y))
cat("No-truncation rebuild matches data/myv_arth.csv at commit 29034cd on all", nrow(myv), "rows.\n")

# ---- Cutoff from the sampling schedule ----
ends <- pit_s |> distinct(trans, dist, year, coldate) |>
    group_by(trans, dist, year) |> summarize(last = max(coldate), .groups = "drop") |>
    group_by(year) |> summarize(median_last = median(last), .groups = "drop") |>
    mutate(doy = yday(median_last))
cat("\n== Median last pitfall collection date by year ==\n")
print(as.data.frame(ends))
cat("\n== First pitfall set day-of-year per plot-year, by year ==\n")
pit_s |> group_by(trans, dist, year) |> summarize(first = yday(min(setdate)), .groups = "drop") |>
    group_by(year) |> summarize(min = min(first), median = median(first), max = max(first)) |>
    as.data.frame() |> print()
cutoff <- ends$median_last[which.min(format(ends$median_last, "%m%d"))]
cat("Cutoff (earliest month/day):", format(cutoff, "%m/%d"), "\n")

trunc <- build_myv(cutoff)

# Check: the truncation in scripts/00-clean-data-round1.R gives the same table
myv_now <- read_csv("data/myv_arth.csv", col_types = cols())
chk2 <- inner_join(trunc, myv_now, by = c("trans", "dist", "year", "taxon"))
stopifnot(nrow(myv_now) == nrow(trunc), nrow(chk2) == nrow(trunc),
          all(chk2$count.x == chk2$count.y),
          all(chk2$season_days.x == chk2$season_days.y),
          all(chk2$first_day.x == chk2$first_day.y),
          all(chk2$last_day.x == chk2$last_day.y),
          isTRUE(all.equal(chk2$midges.x, chk2$midges.y)),
          isTRUE(all.equal(chk2$small_midges.x, chk2$small_midges.y)),
          isTRUE(all.equal(chk2$big_midges.x, chk2$big_midges.y)),
          all(chk2$midge_days.x == chk2$midge_days.y))
cat("Truncated table matches the current data/myv_arth.csv on all", nrow(trunc), "rows.\n")

# ---- What truncation removes ----
cmp <- inner_join(myv, trunc, by = c("trans", "dist", "year", "taxon"),
                  suffix = c("_all", "_trunc"))
stopifnot(nrow(cmp) == nrow(myv))
cat("\n== Share kept after truncation, by year (pitfall trap-days, infall trap-days, count of each taxon) ==\n")
cmp |> filter(taxon != "acar") |>
    group_by(year) |>
    summarize(pit_days = sum(season_days_trunc) / sum(season_days_all),
              inf_days = sum(midge_days_trunc[taxon == "cara"]) / sum(midge_days_all[taxon == "cara"]),
              midges = sum(midges_trunc[taxon == "cara"]) / sum(midges_all[taxon == "cara"])) |>
    left_join(cmp |> filter(taxon != "acar") |> group_by(year, taxon) |>
                  summarize(k = sum(count_trunc) / sum(count_all), .groups = "drop") |>
                  pivot_wider(names_from = taxon, values_from = k), by = "year") |>
    mutate(across(-year, \(x) round(x, 2))) |>
    as.data.frame() |> print()

cat("\n== Last day sampled (day-of-year), plot-years: before vs after truncation ==\n")
# Latest day over taxa (a taxon's last sample can be missing its count):
lastd <- cmp |> group_by(trans, dist, year) |>
    summarize(across(c(last_day_all, last_day_trunc), \(x) yday(max(x))), .groups = "drop")
print(lastd |> group_by(year) |>
          summarize(all_med = median(last_day_all), trunc_min = min(last_day_trunc),
                    trunc_med = median(last_day_trunc), trunc_max = max(last_day_trunc)) |>
          as.data.frame())
cat("Correlation of last day-of-year with year: all", round(cor(lastd$last_day_all, lastd$year), 2),
    "; truncated", round(cor(lastd$last_day_trunc, lastd$year), 2), "\n")
cat("Plot-year-taxon rows with zero counts: all", sum(cmp$count_all == 0 & cmp$taxon != "acar"),
    "; truncated", sum(cmp$count_trunc == 0 & cmp$taxon != "acar"), "\n")

# ---- Model data, as in scripts/02-clean-data.R but from the truncated table ----
ex02 <- parse("scripts/02-clean-data.R")
is_rw <- vapply(ex02, \(e) grepl("write_rds|read_csv", paste(deparse(e), collapse = "")),
                logical(1))
stopifnot(sum(is_rw) == 2)
env02 <- new.env(parent = globalenv())
env02$myv_arth <- trunc
for (e in ex02[!is_rw]) eval(e, env02)
d_trunc <- env02$data_fit
d_full <- new_fit_data()
stopifnot(nrow(d_trunc) == nrow(d_full),
          identical(select(d_trunc, trans, distance, taxon, year),
                    select(d_full, trans, distance, taxon, year)))
cat("\nmidges_z correlation, truncated vs all samples:",
    round(cor(d_trunc$midges_z, d_full$midges_z), 3), "\n")
cat("log catch rate correlation by taxon, truncated vs all samples:\n")
print(tibble(taxon = d_full$taxon, a = d_full$y_noz, b = d_trunc$y_noz) |>
          group_by(taxon) |> summarize(r = round(cor(a, b), 3)) |> as.data.frame())
write_rds(d_trunc, trunc_data_rds)
cat("Wrote", trunc_data_rds, "\n")

# ---- OLS check, as in review/36: all samples vs this truncation ----
# (36's window, DOY 160-205 with whole samples only, also cut the early
# season; this truncation cuts only the end and prorates straddling samples.)
slope_fun <- function(dd) {
    dd |> group_by(taxon) |> group_modify(\(x, ...) {
        f <- lm(lr ~ year + factor(paste(trans, dist)), data = x)
        tibble(slope = coef(f)[["year"]])
    }) |> ungroup()
}
ols_tbl <- \(m) m |> filter(taxon != "acar") |>
    mutate(lr = log((count + 0.5) / season_days)) |> slope_fun()
cat("\n== Within-plot OLS slope of log(rate) on year (SEs not shown; not the paper's model) ==\n")
left_join(ols_tbl(myv), ols_tbl(trunc), by = "taxon", suffix = c("_all", "_trunc")) |>
    mutate(taxon = factor(taxon, levels = taxa_lvls)) |> arrange(taxon) |>
    mutate(across(where(is.double), \(x) round(x, 4))) |> as.data.frame() |> print()
