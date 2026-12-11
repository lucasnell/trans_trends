# Scan the raw pitfall and infall files for remaining data flags in rows the
# analysis uses: curation comments, non-integer pitfall counts, missing
# samples, and blank samples. Run from project root:
#   Rscript review/27-data-flags.R > review/27-data-flags-output.txt 2>&1

suppressPackageStartupMessages(library(tidyverse))
invisible(capture.output(suppressMessages(suppressWarnings(
    source("scripts/00-clean-data-round1.R")))))
rd <- \(x) suppressMessages(read_csv(x, show_col_types = FALSE, guess_max = 1e5,
                                     col_types = cols(.default = "c"))) |>
    mutate(dist = as.numeric(dist), setdate = as.Date(setdate),
           coldate = as.Date(coldate))
an <- \(d) filter(d, lakeid == "myv", trans %in% c("btl", "hag", "kal", "non", "vin"),
                  dist %in% c(5, 50, 150))

cat("==== Pitfall comments (analysed plots), by comment and years ====\n")
# The `comments` column of pitfalls-08-17.csv is misaligned for 2013-2017
# (review/28-pitfall-comment-alignment-output.txt), so comments come from
# pitfalls-08-17.csv only for years before 2011 and from pitfalls-11-19.csv
# from 2011 on.
pc <- bind_rows(rd("data/raw/pitfalls-08-17.csv") |> mutate(file = "08-17"),
                rd("data/raw/pitfalls-11-19.csv") |> mutate(file = "11-19")) |>
    an() |>
    mutate(year = year(coldate)) |>
    filter((file == "08-17" & year < 2011) | (file == "11-19" & year >= 2011) |
               (file == "08-17" & year == 2012)) |>
    pivot_longer(c(comments, `comments 2`), names_to = "field", values_to = "text") |>
    filter(!is.na(text))
pc |> group_by(field, text = str_trunc(text, 110)) |>
    summarize(n = n_distinct(trans, dist, setdate, coldate),
              years = paste(sort(unique(year)), collapse = " "), .groups = "drop") |>
    arrange(desc(n)) |>
    with(cat(sprintf("[%s] n=%d (%s): %s\n", field, n, years, text), sep = ""))

cat("\n==== Infall comments (analysed plots) ====\n")
ic <- bind_rows(rd("data/raw/infalls-08-17.csv") |>
                    rename(comments2 = comments.2) |> mutate(file = "08-17"),
                rd("data/raw/infalls-13-19.csv") |> mutate(file = "13-19")) |>
    an() |>
    mutate(year = year(coldate)) |>
    pivot_longer(any_of(c("comments", "comments2")), names_to = "field", values_to = "text") |>
    filter(!is.na(text))
ic |> group_by(field, text = str_trunc(text, 110)) |>
    summarize(n = n_distinct(trans, dist, setdate, coldate),
              years = paste(sort(unique(year)), collapse = " "), .groups = "drop") |>
    arrange(desc(n)) |>
    with(cat(sprintf("[%s] n=%d (%s): %s\n", field, n, years, text), sep = ""))

cat("\n==== Non-integer pitfall counts in analysed taxa (after cleaning fixes) ====\n")
pit |> an() |>
    mutate(year = year(coldate), sheet = aran_other + liny) |>
    pivot_longer(c(lyco_total, sheet, gnap, opil, stap, cara), names_to = "taxon",
                 values_to = "n") |>
    filter(!is.na(n), n != round(n)) |>
    count(year, name = "values") |> print()

cat("\n==== Pitfall samples with NA in an analysed taxon (dropped by E3 filter) ====\n")
pit |> an() |>
    mutate(year = year(coldate), sheet = aran_other + liny) |>
    pivot_longer(c(lyco_total, sheet, gnap, opil, stap, cara), names_to = "taxon",
                 values_to = "n") |>
    filter(is.na(n)) |>
    group_by(year, trans, dist, setdate, coldate) |>
    summarize(taxa = paste(taxon, collapse = ","), .groups = "drop") |>
    print(n = Inf, width = Inf)

cat("\n==== Infall samples with no midge count (dropped), by year ====\n")
inf |> an() |>
    mutate(year = year(coldate), no_count = is.na(bgch / fract_bgch + smch / fract_smch)) |>
    filter(!is.na(setdate)) |>
    group_by(year) |>
    summarize(samples = n(), no_count = sum(no_count)) |> print(n = Inf)

cat("\n==== Plot-years: number of pitfall vs infall samples and days ====\n")
pd <- pit |> an() |> filter(!is.na(setdate)) |> mutate(year = year(coldate)) |>
    group_by(year, trans, dist) |> summarize(pit_n = n(), .groups = "drop")
idd <- inf |> an() |> filter(!is.na(setdate)) |> mutate(year = year(coldate)) |>
    group_by(year, trans, dist) |> summarize(inf_n = n(), .groups = "drop")
full_join(pd, idd, by = c("year", "trans", "dist")) |>
    group_by(year) |>
    summarize(plots_pit = sum(!is.na(pit_n)), plots_inf = sum(!is.na(inf_n)),
              pit_samples = sum(pit_n, na.rm = TRUE), inf_samples = sum(inf_n, na.rm = TRUE)) |>
    print(n = Inf)

cat("\n==== Samples flagged as compromised but kept (counts present) ====\n")
bad <- "\\blid\\b|out of ground|pulled|dropped|spill|interference|tops off|\\bdry\\b|upside|fallen|tipped|top was open|half off"
pit |> an() |> filter(!is.na(setdate)) |>
    left_join(pc |> filter(str_detect(text, bad)) |>
                  distinct(trans, dist, setdate, coldate, text),
              by = c("trans", "dist", "setdate", "coldate")) |>
    filter(!is.na(text), !is.na(lyco_total)) |>
    transmute(type = "pitfall", year = year(coldate), trans, dist, setdate, coldate,
              text = str_trunc(text, 70)) |>
    bind_rows(
        inf |> an() |> filter(!is.na(setdate)) |>
            left_join(ic |> filter(str_detect(text, bad)) |>
                          distinct(trans, dist, setdate, coldate, text),
                      by = c("trans", "dist", "setdate", "coldate"),
                      relationship = "many-to-many") |>
            filter(!is.na(text), !is.na(bgch / fract_bgch + smch / fract_smch)) |>
            transmute(type = "infall", year = year(coldate), trans, dist, setdate,
                      coldate, text = str_trunc(text, 70))) |>
    arrange(type, year) |>
    print(n = Inf, width = Inf)

cat("\n==== Pitfall sampling per plot-year: samples and days (analysed plots) ====\n")
pit |> an() |> filter(!is.na(setdate)) |>
    mutate(year = year(coldate), d = as.numeric(coldate - setdate)) |>
    group_by(year, trans, dist) |>
    summarize(n = n(), days = sum(d), .groups = "drop") |>
    group_by(year) |>
    summarize(samples_per_plot = median(n), days_median = median(days),
              first = format(min(pit$setdate[year(pit$coldate) == first(year)], na.rm = TRUE), "%m/%d"),
              .groups = "drop") |>
    print(n = Inf)

cat("\n==== Pitfall samples with a wolf-spider count but every other analysed taxon NA ====\n")
cat("(the E3 filter keeps these for lyco only; comments from the aligned file)\n")
pc_one <- pc |> filter(field == "comments") |>
    group_by(trans, dist, setdate, coldate) |>
    summarize(comment = paste(unique(str_trunc(text, 60)), collapse = " | "), .groups = "drop")
pit |> an() |> filter(!is.na(setdate)) |>
    filter(!is.na(lyco_total), is.na(liny), is.na(gnap), is.na(opil), is.na(stap),
           is.na(cara)) |>
    left_join(pc_one, by = c("trans", "dist", "setdate", "coldate")) |>
    transmute(year = year(coldate), trans, dist, setdate, coldate, lyco_total,
              days = as.numeric(coldate - setdate), comment) |>
    print(n = Inf, width = Inf)
