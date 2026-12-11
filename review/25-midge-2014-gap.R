# 2014 infall samples without midge counts: which samples, and how much would
# the missing mid-June window shift the annual midge rate? Uses the cleaned
# infall samples from scripts/00-clean-data-round1.R. Run from project root:
#   Rscript review/25-midge-2014-gap.R > review/25-midge-2014-gap-output.txt 2>&1

suppressPackageStartupMessages(library(tidyverse))
invisible(capture.output(suppressMessages(suppressWarnings(
    source("scripts/00-clean-data-round1.R")))))

s <- inf |>
    filter(lakeid == "myv", !is.na(setdate),
           trans %in% c("btl", "hag", "kal", "non", "vin"), dist %in% c(5, 50, 150)) |>
    mutate(year = year(coldate), days = as.numeric(coldate - setdate),
           midges = bgch / fract_bgch + smch / fract_smch,
           mid = yday(setdate + days / 2))

cat("2014 samples at analysed plots (15 plots):\n")
s |> filter(year == 2014) |>
    group_by(setdate, coldate) |>
    summarize(plots = n(), no_count = sum(is.na(midges)), .groups = "drop") |>
    print()

# Other years: rate (midges/day) of samples whose midpoint falls in the 2014
# gap (2014-06-08 to 07-05 = day of year 159-186), relative to the rate of all
# other samples in that plot-year.
gap <- c(yday(as.Date("2014-06-08")), yday(as.Date("2014-07-05")))
r <- s |>
    filter(year != 2014, !is.na(midges)) |>
    mutate(in_gap = between(mid, gap[1], gap[2])) |>
    group_by(year, trans, dist) |>
    filter(any(in_gap), any(!in_gap)) |>
    summarize(rate_all = sum(midges) / sum(days),
              rate_out = sum(midges[!in_gap]) / sum(days[!in_gap]),
              .groups = "drop") |>
    mutate(ratio = rate_out / rate_all)
cat("\nOther years: annual rate without the gap window / annual rate with it\n")
cat("(per plot-year; >1 means dropping mid-June raises the rate)\n")
r |> group_by(year) |>
    summarize(plots = n(), median_ratio = round(median(ratio), 2),
              min = round(min(ratio), 2), max = round(max(ratio), 2)) |>
    print(n = Inf)
cat("\nAll plot-years: median", round(median(r$ratio), 2), "| IQR",
    paste(round(quantile(r$ratio, c(.25, .75)), 2), collapse = "-"), "\n")
