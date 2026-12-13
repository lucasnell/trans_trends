# Check M1 (time construction in 02-clean-data.R) and M2 (05-model-summaries.R
# writes effect sizes to tables/effect-sizes.csv). Run from project root:
#   Rscript review/30-check-m1-m2.R > review/30-check-m1-m2-output.txt 2>&1
# Uses the existing rds_files/ (fit to the old data), so it checks code, not
# results.

suppressPackageStartupMessages(library(tidyverse))

cat("==== M1 ====\n")
d <- read_csv("data/myv_arth.csv", show_col_types = FALSE)
old_time <- factor(d$year, levels = c(1:max(d$year))) |> as.numeric()
old_time <- old_time - min(old_time)
cat("Old and new `time` identical:", identical(old_time, d$year - min(d$year)), "\n")

cat("\n==== M2 ====\n")
invisible(capture.output(suppressMessages(source("scripts/05-model-summaries.R"))))
es <- read_csv("tables/effect-sizes.csv", show_col_types = FALSE)
print(es, n = Inf)
# Medians previously pasted as comments in 05-model-summaries.R:
pasted <- tribble(
    ~effect, ~taxon, ~old,
    "midges_10x_multiplier", "ground beetles", 1.071, "midges_10x_multiplier", "rove beetles", 1.044,
    "midges_10x_multiplier", "harvestmen", 1.058, "midges_10x_multiplier", "ground spiders", 1.590,
    "midges_10x_multiplier", "sheet weavers", 0.850, "midges_10x_multiplier", "wolf spiders", 0.985,
    "time_total_pct_change", "ground beetles", 58.529, "time_total_pct_change", "rove beetles", 27.688,
    "time_total_pct_change", "harvestmen", -12.403, "time_total_pct_change", "ground spiders", -23.274,
    "time_total_pct_change", "sheet weavers", -58.855, "time_total_pct_change", "wolf spiders", -74.187,
    "time_one_year_pct_change", "ground beetles", 4.278, "time_one_year_pct_change", "rove beetles", 2.247,
    "time_one_year_pct_change", "harvestmen", -1.197, "time_one_year_pct_change", "ground spiders", -2.380,
    "time_one_year_pct_change", "sheet weavers", -7.756, "time_one_year_pct_change", "wolf spiders", -11.584)
cmp <- inner_join(es, pasted, by = c("effect", "taxon"))
cat("\nRows compared:", nrow(cmp), "| max |median - previously pasted value|:",
    signif(max(abs(cmp$median - cmp$old)), 3), "\n")
