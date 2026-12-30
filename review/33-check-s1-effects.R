# S1, S5: checks the effect-size code in scripts/05-model-summaries.R (which
# now uses effect_size_draws() from scripts/00-preamble.R) on the existing
# fit (old data; now rds_files/review/model-fit-old.rds). Runs 05 without writing
# tables/effect-sizes.csv, then compares with review/03-check-model-output.txt.
# Run from project root:
#   Rscript review/33-check-s1-effects.R > review/33-check-s1-effects-output.txt 2>&1

ex <- parse("scripts/05-model-summaries.R")
skip <- vapply(ex, \(e) grepl("write_csv|dir.create", paste(deparse(e), collapse = "")),
               logical(1))
stopifnot(sum(skip) == 2)
for (e in ex[!skip]) {
    eval(e, globalenv())
    if (grepl("00-preamble.R", paste(deparse(e), collapse = ""))) {
        # Old data and fit, archived at the 2026/12/30 refit:
        data_rds <- "rds_files/review/data-fit-old.rds"
        model_rds <- "rds_files/review/model-fit-old.rds"
    }
}
options(width = 120)

cat("Fit uses change =", fit_change, "\n\n")
cat("== Effect sizes from scripts/05 (old fit) ==\n")
effect_sizes |>
    mutate(across(c(median, lo95, hi95), \(x) round(x, 3))) |>
    as.data.frame() |>
    print()

# Values in review/03-check-model-output.txt (posterior medians):
ref <- tribble(
    ~taxon,            ~effect,                            ~ref_median,
    "ground beetles",  "time_total_pct_change_longrun",    103.5,
    "wolf spiders",    "time_total_pct_change_longrun",    -92.7,
    "ground spiders",  "time_total_pct_change_longrun",    -24.2,
    "ground beetles",  "midges_10x_multiplier_pulse",      1.071,
    "ground spiders",  "midges_10x_multiplier_pulse",      1.590,
    "ground beetles",  "midges_10x_multiplier_sustained",  1.111,
    "sheet weavers",   "midges_10x_multiplier_sustained",  0.821)
cat("\n== Against review/03-check-model-output.txt ==\n")
ref |>
    left_join(effect_sizes |> mutate(taxon = paste(taxon)), by = c("taxon", "effect")) |>
    transmute(taxon, effect, ref_median, median = round(median, 3),
              diff = round(median - ref_median, 3)) |>
    as.data.frame() |>
    print()
