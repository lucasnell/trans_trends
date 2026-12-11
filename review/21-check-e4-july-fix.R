# Check the E4 corrections in scripts/00-clean-data-round1.R (2012 pitfalls):
# 06/05-06/22 or 06/23 -> 05/22 or 05/23 to 06/05; btl 5 m NA-06/05 -> 05/22 to
# 06/05; 05/19-06/05 -> 06/05-06/19; all samples collected 08/09 start 07/31.
# 06/19-07/03 averages are split into their two counts (06/19-07/03 and
# 07/03-07/17) from data/raw/curated-2012/pitRaw2012.csv. Also checks the E5
# hag 5 m infall merge. Run from project root:
#   Rscript review/21-check-e4-july-fix.R > review/21-check-e4-july-fix-output.txt 2>&1

suppressPackageStartupMessages(library(tidyverse))
invisible(capture.output(source("scripts/00-clean-data-round1.R")))

cat("Rows matched by each date correction (before the 07/03 split):",
    "e4_may", sum(e4_may), "| e4_btl5", sum(e4_btl5), "| e4_jun", sum(e4_jun),
    "| e4_aug", sum(e4_aug), "\n")

cat("\nRemaining 2012 pitfall overlap groups within a plot:\n")
pit |>
    filter(lakeid == "myv", dist != 200, trans != "kal2", !is.na(setdate),
           year(coldate) == 2012) |>
    distinct(trans, dist, setdate, coldate) |>
    arrange(trans, dist, setdate, coldate) |>
    group_by(trans, dist) |>
    mutate(prev_max = lag(cummax(as.numeric(coldate))),
           grp = cumsum(is.na(prev_max) | as.numeric(setdate) >= prev_max)) |>
    group_by(trans, dist, grp) |>
    filter(n() > 1) |>
    summarize(samples = paste0(format(setdate, "%m/%d"), "-", format(coldate, "%m/%d"),
                               collapse = "; "), .groups = "drop") |>
    select(-grp) |>
    print(n = Inf, width = Inf)

cat("\n2012 pitfall season_days per plot (same for every taxon):\n")
pit_clean |>
    filter(year == 2012) |>
    distinct(trans, dist, season_days, first_day, last_day) |>
    print(n = Inf)

cat("\nSplit 07/03 counts (e4_jul):\n")
e4_jul |> select(jrow, trans, dist, setdate, coldate, all_of(e4_cols)) |>
    arrange(trans, dist, setdate) |> print(n = Inf, width = Inf)

cat("\n2012 pitfall samples at analysed plots, by date range:\n")
pit |>
    filter(lakeid == "myv", year(coldate) == 2012, dist != 200) |>
    count(setdate, coldate) |>
    print(n = Inf)

cat("\nE5: 2012 infall rows at hag 5 m and btl 50 m (i1, after corrections):\n")
i1 |>
    filter(year(coldate) == 2012, (trans == "hag" & dist == 5) | (trans == "btl" & dist == 50)) |>
    arrange(trans, setdate) |>
    select(trans, dist, setdate, coldate, fract_bgch, bgch, fract_smch, smch) |>
    print(n = Inf)
cat("\n2012 infall midge totals and days, hag 5 m and btl 50 m (inf_clean):\n")
inf_clean |>
    filter(year == 2012, (trans == "hag" & dist == 5) | (trans == "btl" & dist == 50)) |>
    select(trans, dist, midges, midge_days) |>
    print()
