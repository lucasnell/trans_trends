# Are the `comments` in pitfalls-08-17.csv attached to the same samples as in
# pitfalls-11-19.csv? For samples in both files (2011-2017), compare the
# comment text on each sample key; for comments that disagree, find where the
# same text sits in the other file. Run from project root:
#   Rscript review/28-pitfall-comment-alignment.R > review/28-pitfall-comment-alignment-output.txt 2>&1

suppressPackageStartupMessages(library(tidyverse))
rd <- \(x) suppressMessages(read_csv(x, show_col_types = FALSE, guess_max = 1e5,
                                     col_types = cols(.default = "c"))) |>
    mutate(row = row_number() + 1)
key <- c("lakeid", "dist", "trans", "setdate", "coldate")
a <- rd("data/raw/pitfalls-08-17.csv")
b <- rd("data/raw/pitfalls-11-19.csv")
ab <- inner_join(a |> select(all_of(key), row, comments, lyco_a = lyco_total, liny_a = liny),
                 b |> select(all_of(key), row, comments, liny_b = liny),
                 by = key, suffix = c("_a", "_b"), na_matches = "never") |>
    mutate(year = substr(coldate, 1, 4))
cat("Samples in both files:", nrow(ab), "\n")
ab |>
    mutate(status = case_when(is.na(comments_a) & is.na(comments_b) ~ "both empty",
                              comments_a == comments_b ~ "same text",
                              is.na(comments_a) | is.na(comments_b) ~ "only one has a comment",
                              .default = "different text")) |>
    count(year, status) |>
    pivot_wider(names_from = status, values_from = n, values_fill = 0) |>
    print()

cat("\nFor comments in pitfalls-08-17.csv that differ from pitfalls-11-19.csv on the",
    "same sample: where is the same text in pitfalls-11-19.csv?\n")
mis <- ab |> filter(!is.na(comments_a), is.na(comments_b) | comments_a != comments_b)
loc <- mis |>
    left_join(b |> select(comments, b_row = row, b_trans = trans, b_dist = dist,
                          b_set = setdate, b_col = coldate),
              by = c("comments_a" = "comments"), relationship = "many-to-many") |>
    mutate(row_offset = b_row - row_b)
cat("Mismatched 08-17 comments:", nrow(mis), "| found elsewhere in 11-19:",
    n_distinct(loc$row_a[!is.na(loc$b_row)]), "\n")
loc |> filter(!is.na(b_row)) |>
    group_by(row_a) |> slice_min(abs(row_offset), n = 1, with_ties = FALSE) |> ungroup() |>
    count(year, row_offset) |> print(n = Inf)
cat("\nExamples (08-17 sample  ->  sample carrying the same comment in 11-19):\n")
loc |> filter(!is.na(b_row)) |>
    group_by(row_a) |> slice_min(abs(row_offset), n = 1, with_ties = FALSE) |> ungroup() |>
    transmute(sample_0817 = paste(trans, dist, setdate, coldate),
              sample_1119 = paste(b_trans, b_dist, b_set, b_col),
              comment = str_trunc(comments_a, 50)) |>
    head(15) |> print(width = Inf)

# Which file's comments sit on the right samples? Comments that say there was
# no sample should sit on rows with no counts.
cat("\nComments saying the sample was lost or missing, 2013-2017, and whether that",
    "row has counts:\n")
lost <- "lost|Missing|destroyed|no sample"
chk <- \(d, label) d |>
    filter(substr(coldate, 1, 4) %in% as.character(2013:2017), lakeid == "myv",
           str_detect(comments, lost)) |>
    transmute(file = label, trans, dist, setdate, coldate,
              has_counts = !is.na(liny) | !is.na(gnap) | !is.na(cara),
              comment = str_trunc(comments, 45))
bind_rows(chk(a, "08-17"), chk(b, "11-19")) |> arrange(comment, file) |>
    print(n = Inf, width = Inf)
