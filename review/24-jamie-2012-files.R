# Check the 2012 pitfall and infall rows in our raw data against a
# collaborator's 2012 files (pitRaw2012.csv and "2012 Myvatn Transect
# Data.xlsx", both read-only from Box). Run from project root:
#   Rscript review/24-jamie-2012-files.R > review/24-jamie-2012-files-output.txt 2>&1

suppressPackageStartupMessages({
    library(tidyverse)
    library(readxl)
})
box <- "/Users/lucasnell/Library/CloudStorage/Box-Box/_trans_trends/jamie-data-raw"
xl <- file.path(box, "2012 Myvatn Transect Data.xlsx")
xdate <- \(x) as.Date(suppressWarnings(as.numeric(x)), origin = "1899-12-30")

# ---- Pitfalls ----
# pitRaw2012.csv uses CR line endings; header names have padding.
txt <- read_lines(file.path(box, "pitRaw2012.csv")) |> str_split("\r") |> unlist()
txt <- txt[txt != ""]
h <- str_trim(str_split_1(txt[1], ","))
jr <- read_csv(I(paste(txt[-1], collapse = "\n")), col_names = FALSE,
               col_types = cols(.default = "c"))
nm <- c(h, paste0("x", seq_len(max(0, ncol(jr) - length(h)))))[seq_len(ncol(jr))]
names(jr) <- make.unique(ifelse(nm == "", paste0("blank", seq_along(nm)), nm))
num <- \(x) replace_na(suppressWarnings(as.numeric(x)), 0)
jp <- jr |>
    transmute(jrow = row_number(), j_set = dmy(`Date set`, quiet = TRUE),
              j_col = dmy(str_replace_all(`Date collected`, " ", "-"), quiet = TRUE),
              j_trans = `Transect`,
              trans = case_when(str_detect(j_trans, "^BTL-?1") ~ "btl",
                                str_detect(j_trans, "^HAG-?1") ~ "hag",
                                str_detect(j_trans, "^KAL") ~ "kal",
                                j_trans == "NON" ~ "non", j_trans == "VIN" ~ "vin",
                                .default = NA_character_),
              dist = as.numeric(`Distance (m)`),
              lyco = num(Lycosidae), liny = num(Linyphiidae), gnap = num(Gnaphosidae),
              opil = num(Harvestmen), stap = num(Staphylinidae), cara = num(Carabidae)) |>
    mutate(blank = lyco + liny + gnap + opil + stap + cara == 0)
cat("Collaborator pitfall rows:", nrow(jp), "| blank in all six taxa:", sum(jp$blank), "\n")
cat("Transects:", paste(sort(unique(jp$j_trans)), collapse = ", "), "\n\n")

ours <- read_csv("data/raw/pitfalls-08-17.csv", show_col_types = FALSE, guess_max = 1e5) |>
    mutate(line = row_number() + 1) |>
    filter(lakeid == "myv", year(coldate) == 2012 | is.na(setdate) & year(coldate) == 2012) |>
    transmute(line, trans, dist, setdate, coldate, lyco = lyco_total, liny, gnap, opil,
              stap, cara) |>
    mutate(across(lyco:cara, \(x) replace_na(x, 0)))
taxa <- c("lyco", "liny", "gnap", "opil", "stap", "cara")
sig <- \(d) do.call(paste, c(d[taxa], sep = "/"))
ours$sig <- sig(ours); jp$sig <- sig(jp)

# Exact matches on all six taxa at the same plot
ex <- inner_join(ours, filter(jp, !blank) |> select(jrow, trans, dist, sig, j_set, j_col),
                 by = c("trans", "dist", "sig"), relationship = "many-to-many")
# Pairs of collaborator rows at the same plot whose average equals our row
jpp <- filter(jp, !blank, !is.na(trans))
pairs <- inner_join(jpp, jpp, by = c("trans", "dist"), suffix = c("1", "2"),
                    relationship = "many-to-many") |>
    filter(jrow1 < jrow2)
avg <- pairs |>
    mutate(across(all_of(paste0(taxa, "1")), \(x) x)) |>
    transmute(trans, dist, jrow1, jrow2, j_col1, j_col2, j_set1, j_set2,
              sig = paste((lyco1 + lyco2) / 2, (liny1 + liny2) / 2, (gnap1 + gnap2) / 2,
                          (opil1 + opil2) / 2, (stap1 + stap2) / 2, (cara1 + cara2) / 2,
                          sep = "/")) |>
    inner_join(ours |> select(line, trans, dist, setdate, coldate, sig),
               by = c("trans", "dist", "sig"))
f <- \(x) ifelse(is.na(x), "  NA ", format(x, "%m/%d"))
cat("Our 2012 pitfall rows, with collaborator rows whose counts match\n")
cat("(our set-col  <-  collaborator 'Date set'-'Date collected', row number)\n\n")
res <- ours |>
    arrange(trans, dist, coldate, setdate) |>
    left_join(ex |> group_by(line) |>
                  summarize(exact = paste0(f(j_set), "-", f(j_col), " [", jrow, "]",
                                           collapse = "; ")), by = "line") |>
    left_join(avg |> group_by(line) |>
                  summarize(average = paste0("avg of ", f(j_set1), "-", f(j_col1), " [", jrow1,
                                             "] & ", f(j_set2), "-", f(j_col2), " [", jrow2, "]",
                                             collapse = "; ")), by = "line")
for (i in seq_len(nrow(res))) {
    cat(sprintf("%s %3d m  %s-%s  <-  %s\n", res$trans[i], res$dist[i], f(res$setdate[i]),
                f(res$coldate[i]),
                coalesce(res$exact[i], res$average[i], "no match")))
}
cat("\nSummary of date patterns (our dates -> collaborator dates):\n")
res |>
    mutate(ours = paste0(f(setdate), "-", f(coldate)),
           theirs = coalesce(str_remove_all(exact, " \\[\\d+\\]"),
                             if_else(is.na(average), NA, "average of two rows"), "no match")) |>
    count(ours, theirs) |>
    print(n = Inf)

# ---- The 07/03 pitfall rows: two counts per plot ----
# Collaborator rows collected 07/03 fall in two blocks: rows 56-107 (one per
# plot) and rows 112-130 (a second full set). Our 06/19-07/03 values average
# one row from each. Compare each block's catch per plot with the samples
# before (06/05-06/19) and after (07/17-07/31), at the analysed plots.
an <- \(d) filter(d, trans %in% c("btl", "hag", "kal", "non", "vin"),
                  dist %in% c(5, 50, 150))
blk <- jp |>
    an() |>
    filter(!blank) |>
    mutate(period = case_when(
        j_col == as.Date("2012-06-05") & jrow <= 19 ~ "A: ?-06/05",
        j_col == as.Date("2012-06-19") ~ "B: 06/05-06/19",
        j_col == as.Date("2012-07-03") & jrow < 112 ~ "C1: 07/03, first block",
        j_col == as.Date("2012-07-03") & jrow >= 112 ~ "C2: 07/03, second block",
        j_col == as.Date("2012-07-31") ~ "D: ?-07/31",
        j_col == as.Date("2012-08-09") ~ "E: ?-08/09")) |>
    filter(!is.na(period))
cat("\nTotal catch of the six taxa across analysed plots, by period (plots with a\nnon-blank row in each):\n")
blk |>
    mutate(total = lyco + liny + gnap + opil + stap + cara) |>
    group_by(period) |>
    summarize(plots = n_distinct(trans, dist), total = sum(total),
              per_plot = round(total / plots, 1)) |>
    print()
# Within-plot similarity: Spearman correlation across plots x taxa between
# two periods (log1p counts)
wide <- blk |>
    select(trans, dist, period, all_of(taxa)) |>
    pivot_longer(all_of(taxa), names_to = "taxon", values_to = "n") |>
    group_by(trans, dist, period, taxon) |>
    summarize(n = sum(n), .groups = "drop") |>
    pivot_wider(names_from = period, values_from = n)
cr <- \(a, b) {
    ok <- !is.na(wide[[a]]) & !is.na(wide[[b]])
    sprintf("%-24s vs %-24s rho = %.2f (n = %d plot-taxa)", a, b,
            cor(wide[[a]][ok], wide[[b]][ok], method = "spearman"), sum(ok))
}
cat("\nSimilarity between periods within plot and taxon:\n")
per <- sort(unique(blk$period))
for (i in seq_along(per)) for (k in seq_along(per)) if (i < k) cat(cr(per[i], per[k]), "\n")

# ---- Infalls (E5) ----
cat("\n\n==== Infalls: E5 pairs in the collaborator's sheets ====\n")
raw_inf <- read_excel(xl, sheet = "(rawinfalls)", col_types = "text") |>
    mutate(xrow = row_number() + 1, set = xdate(`Date set`), col = xdate(`Date collected`))
show <- \(d) d |> select(xrow, set, col, Transect, Distance, Chironomus, Tanytarsus,
                         any_of("...16"), `Total in sample`, NOTES) |>
    print(width = Inf)
cat("\n(rawinfalls) sheet, HAG 5 m, 2012/06/05-06/19:\n")
raw_inf |> filter(col == as.Date("2012-06-19"), str_detect(Transect, "HAG"),
                  str_detect(Distance, "^5")) |> show()
cat("\n(rawinfalls) sheet, NON and KAL, 2012/07/17-07/31:\n")
raw_inf |> filter(col == as.Date("2012-07-31"), str_detect(Transect, "NON|KAL")) |> show()
cat("\n(rawinfalls) sheet, BTL, 2012/06/19-07/03 (raw transect labels):\n")
raw_inf |> filter(col == as.Date("2012-07-03"), str_detect(Transect, "BTL|BLT")) |> show()
cat("\nSheet4 (processing sheet for infalls set 06/05, counted 06/20), HAG rows:\n")
read_excel(xl, sheet = "Sheet4", col_names = FALSE, col_types = "text",
           .name_repair = "unique_quiet") |>
    filter(str_detect(`...2`, "HAG")) |>
    print(width = Inf)
cat("\n2012 infall set dates in the 'infalls 2012' sheet, by transect:\n")
read_excel(xl, sheet = "infalls 2012", skip = 3, col_names = FALSE,
           col_types = "text", .name_repair = "unique_quiet") |>
    transmute(transect = `...3`, set = xdate(`...7`)) |>
    filter(!is.na(set), set < as.Date("2012-06-01")) |>
    count(transect, set) |>
    print(n = Inf)
