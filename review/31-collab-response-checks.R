# Checks prompted by the collaborator's answers (2026/12/21) to the five data
# questions. Reads the per-trap window-trap data he sent, from Box:
#   _trans_trends/jamie-data-email-2026-12-21/Midge_RAMYdata_1999to2019_for_Tony_22Jun2020.xlsx
# These files are not in the repo, and the output (which contains values from
# them) is not tracked. Run from project root:
#   Rscript review/31-collab-response-checks.R > review/31-collab-response-checks-output.txt 2>&1

suppressPackageStartupMessages({
    library(tidyverse)
    library(readxl)
})
box <- "/Users/lucasnell/Library/CloudStorage/Box-Box/_trans_trends/jamie-data-email-2026-12-21"
invisible(capture.output(suppressMessages(suppressWarnings(
    source("scripts/00-clean-data-round1.R")))))

# ---- Which myv_arth.csv did his comparison use? ----
his <- read_csv(file.path(box, "myv_arth.csv"), show_col_types = FALSE)
old <- read_csv(I(system("git show cb62216~1:data/myv_arth.csv", intern = TRUE)),
                show_col_types = FALSE)
cat("His myv_arth.csv identical to the version before any corrections",
    "(commit cb62216~1):", isTRUE(all.equal(his, old, check.attributes = FALSE)), "\n")

# ---- Q2: the 2008 infall subsampling comment ----
cat("\n==== 2008 infall subsampling comment (infalls-08-17.csv, `comments.2`) ====\n")
i1raw <- read_csv("data/raw/infalls-08-17.csv", show_col_types = FALSE, guess_max = 1e5) |>
    mutate(line = row_number() + 1)
c08 <- i1raw |> filter(year(coldate) == 2008, str_detect(comments.2, "subsample"))
cat("Rows with the comment:", nrow(c08), "| lines", min(c08$line), "to", max(c08$line), "\n")
cat("Text (first part, shared by all):\n  ",
    str_extract(c08$comments.2[1], "There was no subsample value given.*"), "\n")
cat("2008 rows with non-integer bgch or smch:",
    sum((c08$bgch %% 1 != 0) | (c08$smch %% 1 != 0), na.rm = TRUE), "of", nrow(c08), "\n")
cat("2008 smch values that are multiples of 10:",
    mean(c08$smch %% 10 == 0, na.rm = TRUE) |> round(2),
    "| other years:", mean(i1raw$smch[year(i1raw$coldate) %in% 2009:2012] %% 10 == 0,
                            na.rm = TRUE) |> round(2), "\n")

# ---- Window traps matched to our sites ----
# KS = Kálfaströnd (garden), VB = Vindbelgur, HA = Haganes (lake shore).
# a / b = early / late season. Tany = Tanytarsus (our small midges).
wt <- read_excel(file.path(box, "Midge_RAMYdata_1999to2019_for_Tony_22Jun2020.xlsx"),
                 sheet = "data") |>
    filter(TRAP %in% c("KS", "VB", "HA"), YEAR %in% 2008:2019) |>
    transmute(trans = c(KS = "kal", VB = "vin", HA = "hag")[TRAP], TRAP,
              year = YEAR, tany_a = as.numeric(`Tany a`), tany_b = as.numeric(`Tany b`),
              tany = tany_a + tany_b, early_share = tany_a / tany)
cat("\n==== Window traps: share of the season's Tanytarsus caught early (a) ====\n")
wt |> select(TRAP, year, early_share) |>
    mutate(early_share = round(early_share, 2)) |>
    pivot_wider(names_from = TRAP, values_from = early_share) |> print(n = Inf)

# Our small midges per day, mean over 5, 50, 150 m at each site:
ours <- inf_clean |>
    filter(trans %in% c("kal", "vin", "hag"), dist %in% c(5, 50, 150)) |>
    group_by(trans, year) |>
    summarize(small_per_day = mean(small_midges / midge_days), .groups = "drop")
j <- inner_join(ours, wt, by = c("trans", "year")) |>
    filter(tany > 0, small_per_day > 0) |>
    mutate(resid = log(small_per_day) - log(tany))
# Site-centred log ratio: 0 = the site's usual ratio of our rate to its window trap
j <- j |> group_by(trans) |> mutate(dev = resid - mean(resid)) |> ungroup()
cat("\n==== Our small midges/day vs the site's window-trap Tanytarsus ====\n")
cat("Correlation of logs within site (site-centred):",
    round(cor(j$dev + log(j$tany) - ave(log(j$tany), j$trans), log(j$tany) -
                  ave(log(j$tany), j$trans)), 2), "\n")
cat("Per site, correlation of log values across years:\n")
j |> group_by(TRAP) |>
    summarize(n_years = n(), r = round(cor(log(small_per_day), log(tany)), 2)) |> print()
cat("\nDeviation from each site's usual ratio, log units (SD across all site-years:",
    round(sd(j$dev), 2), "):\n")
j |> select(TRAP, year, dev) |> mutate(dev = round(dev, 2)) |>
    pivot_wider(names_from = TRAP, values_from = dev) |> print(n = Inf)
cat("\nMean deviation by year (3 sites):\n")
j |> group_by(year) |> summarize(mean_dev = round(mean(dev), 2), n = n()) |> print(n = Inf)

# ---- 2014: what our remaining samples cover ----
cat("\n==== 2014 infall samples with counts, analysed plots (small midges/day) ====\n")
inf |>
    filter(lakeid == "myv", year(coldate) == 2014,
           trans %in% c("btl", "hag", "kal", "non", "vin"), dist %in% c(5, 50, 150)) |>
    mutate(rate = (smch / fract_smch) / as.numeric(coldate - setdate)) |>
    group_by(setdate, coldate) |>
    summarize(plots_counted = sum(!is.na(rate)), median_rate = round(median(rate, na.rm = TRUE)),
              .groups = "drop") |> print()

cat("\n==== 2008 non-integer counts: examples and fractional parts ====\n")
ni <- c08 |> filter((bgch %% 1 != 0) | (smch %% 1 != 0))
ni |> select(line, trans, dist, setdate, coldate, bgch, smch) |> head(10) |> print()
cat("Fractional parts of non-integer smch (rounded to 2 dp), most common:\n")
print(head(sort(table(round(ni$smch %% 1, 2)), decreasing = TRUE), 8))
cat("Analysed-plot 2008 rows with non-integer counts:",
    sum(ni$trans %in% c("btl", "hag", "kal", "non", "vin") & ni$dist %in% c(5, 50, 150)),
    "\n")
