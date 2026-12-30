
# This file does the first round of cleaning data to generate `data/myv_arth.csv`

suppressPackageStartupMessages({
    library(tidyverse)
    library(lubridate)
})


# Columns that identify one physical sample:
sample_key <- c("lakeid", "dist", "trans", "setdate", "coldate")

# Stop if any sample (by `key`) appears more than once in `d`, except for
# duplicates listed in `known` (a data frame of key columns).
check_unique_key <- function(d, known = NULL, key = sample_key,
                             label = deparse(substitute(d))) {
    dups <- d |> count(across(all_of(key))) |> filter(n > 1)
    if (!is.null(known)) dups <- anti_join(dups, known, by = key)
    if (nrow(dups) > 0) {
        print(semi_join(d, dups, by = key) |> arrange(across(all_of(key))),
              width = Inf)
        stop(label, ": ", nrow(dups), " sample(s) appear more than once ",
             "(shown above).", call. = FALSE)
    }
    cat(label, ": no unexpected duplicated samples\n", sep = "")
    invisible(TRUE)
}

# For samples present in both `a` and `b`, return every value that differs
# between them in the shared non-key columns. NA vs. a value counts as a
# difference; NA vs. NA does not. Samples with NA in a key column are not
# matched.
compare_overlap <- function(a, b, key = sample_key) {
    cols <- setdiff(intersect(names(a), names(b)), key)
    ab <- inner_join(a, b, by = key, suffix = c(".a", ".b"),
                     na_matches = "never")
    cat("Samples in both:", nrow(ab),
        "| only in first:", nrow(anti_join(a, b, by = key)),
        "| only in second:", nrow(anti_join(b, a, by = key)), "\n")
    map(cols, \(v) {
        x <- ab[[paste0(v, ".a")]]
        y <- ab[[paste0(v, ".b")]]
        bad <- xor(is.na(x), is.na(y)) | (!is.na(x) & !is.na(y) & x != y)
        ab[bad, key] |>
            mutate(column = v, first = as.character(x[bad]),
                   second = as.character(y[bad]))
    }) |>
        list_rbind()
}



#====Pitfall data=====
# load data
pit1 <- read_csv("data/raw/pitfalls-08-17.csv")
pit2 <- read_csv("data/raw/pitfalls-11-19.csv")
# Note: for 2013-2017, the `comments` column of pitfalls-08-17.csv is
# misaligned (each comment sits about 72 rows from the sample it describes);
# the comments in pitfalls-11-19.csv are on the right samples. Counts agree
# between the files, and comments aren't used here, so this isn't fixed
# (review/28-pitfall-comment-alignment-output.txt).

#find columns that don't match
colnames(pit2)[which(!colnames(pit2) %in% colnames(pit1))]
colnames(pit1)[which(!colnames(pit1) %in% colnames(pit2))]

# pull columns used for future analyses
p1 <- pit1 |>
    select(lakeid, dist, trans, setdate, coldate, daysout,
           aran_other, liny,
           acar_total, lyco_total,
           gnap, opil, stap, cara)

p2 <- pit2 |>
    mutate(acar_total = trom_adult + trom_juv + acar,
           # linyphiidae and other sheet weavers were combined in 2018:
           liny = ifelse(is.na(liny) & !is.na(aran), 0, liny)) |>
    select(lakeid, dist, trans, setdate, coldate, daysout,
           aran_other = aran, liny,
           acar_total, lyco_total = Lyco_NEW_total,
           gnap, opil, stap, cara)


# check that each sample appears once per file (among rows kept below)
pit_kept <- \(x) filter(x, lakeid == "myv", dist != 200, trans != "kal2",
                        !is.na(setdate))
check_unique_key(pit_kept(p1), label = "p1")
check_unique_key(pit_kept(p2), label = "p2")

# check that overlapping data match before combining
pit_mismatch <- compare_overlap(p1, p2)
count(pit_mismatch, column) |> print()
# `acar_total` is NA in pitfalls-11-19.csv for 2011-2017 because `trom_adult`
# and `trom_juv` are NA there. Mites aren't analysed, and p1's values are kept
# below, so that disagreement is expected. Stop on any other mismatch:
if (any(pit_mismatch$column != "acar_total")) {
    print(filter(pit_mismatch, column != "acar_total"), n = Inf)
    stop("Overlapping pitfall samples disagree (shown above).", call. = FALSE)
}

# join new and old data to get full extent
pit <- bind_rows(p1, anti_join(p2, p1, by = c("lakeid", "dist", "trans",
                                              "setdate", "coldate")))

# 2012 pitfall dates (E4). Checked against the original 2012 entry file
# (pitRaw2012.csv, from a collaborator; review/24-jamie-2012-files-output.txt)
# and confirmed with him:
#
# 1. Samples recorded 2012-06-05 to 06-22 (btl, hag, kal) or 06-23 (non, vin)
#    were entered with "set 06-22/06-23, collected 06-05". The set dates are
#    May dates entered as June: infall traps at these sites were set on
#    05-22 (btl, hag, kal) and 05-23 (non, vin). They become 05-22/05-23 to
#    06-05. Btl 5 m's sample from this batch (set date missing here; entered
#    as 06-05 to 06-05) becomes 05-22 to 06-05.
# 2. Samples recorded 2012-05-19 to 06-05 were entered as 06-05 to 06-19; the
#    05-19 set date was inferred during earlier curation. They become 06-05 to
#    06-19.
# 3. All 13 samples collected 2012-08-09 were entered as set 06-26; earlier
#    curation changed nine of them to 07-17. Pitfall and infall traps were
#    serviced on 07-31, and a July set date earlier than that would overlap
#    the 07-17 to 07-31 samples, so all 13 become 07-31 to 08-09.
e4_may <- with(pit, lakeid == "myv" & setdate == as.Date("2012-06-05") &
                   coldate %in% as.Date(c("2012-06-22", "2012-06-23"))) %in% TRUE
e4_btl5 <- with(pit, lakeid == "myv" & trans == "btl" & dist == 5 &
                    is.na(setdate) & coldate == as.Date("2012-06-05")) %in% TRUE
e4_jun <- with(pit, lakeid == "myv" & setdate == as.Date("2012-05-19") &
                   coldate == as.Date("2012-06-05")) %in% TRUE
e4_aug <- with(pit, lakeid == "myv" & coldate == as.Date("2012-08-09") &
                   setdate %in% as.Date(c("2012-06-26", "2012-07-17"))) %in% TRUE
stopifnot(sum(e4_may) == 15, sum(e4_btl5) == 1, sum(e4_jun) == 16,
          sum(e4_aug) == 13)
pit <- pit |>
    mutate(setdate = case_when(
        (e4_may | e4_btl5) & trans %in% c("btl", "hag", "kal") ~ as.Date("2012-05-22"),
        e4_may & trans %in% c("non", "vin") ~ as.Date("2012-05-23"),
        e4_jun ~ as.Date("2012-06-05"),
        e4_aug ~ as.Date("2012-07-31"),
        .default = setdate),
        coldate = case_when(
            e4_may ~ as.Date("2012-06-05"),
            e4_jun ~ as.Date("2012-06-19"),
            .default = coldate))

# 4. The 2012 06-19 to 07-03 values in pitfalls-08-17.csv are averages of two
#    counts collected "07-03": one in the main block of pitRaw2012.csv (rows
#    56-107) and one in a second full set at its end (rows 112-130). The
#    second set is taken to be the missing 07-03 to 07-17 samples with a
#    mis-entered collection date: its catch falls between the first 07-03
#    count and the 07-31 samples, and it resembles the 07-31 samples more than
#    the first 07-03 count (review/24-jamie-2012-files-output.txt). The
#    collaborator considers this plausible. Each average is replaced by its
#    two counts. Blank rows (no animals entered) are treated as missing.
read_pitraw2012 <- function(file) {
    # CR line endings, padded header names, and a duplicated "Thomisidae"
    # header whose second copy is added to Mites to give acar_total:
    txt <- read_lines(file) |> str_split("\r") |> unlist()
    txt <- txt[txt != ""]
    h <- str_trim(str_split_1(txt[1], ","))
    d <- read_csv(I(paste(txt[-1], collapse = "\n")), col_names = FALSE,
                  col_types = cols(.default = "c"))
    stopifnot(ncol(d) == length(h), h[c(7, 8, 10, 11, 13, 14, 15, 34, 35)] ==
                  c("baby Spiders", "Lycosidae", "Linyphiidae", "Gnaphosidae",
                    "Harvestmen", "Mites", "Thomisidae", "Staphylinidae",
                    "Carabidae"))
    n <- \(i) replace_na(suppressWarnings(as.numeric(d[[i]])), 0)
    tibble(jrow = seq_len(nrow(d)),
           coldate = dmy(d[[3]], quiet = TRUE),
           transect = d[[5]], dist = as.numeric(d[[6]]),
           aran_other = n(7), liny = n(10), acar_total = n(14) + n(15),
           lyco_total = n(8), gnap = n(11), opil = n(13), stap = n(34),
           cara = n(35)) |>
        mutate(blank = rowSums(pick(aran_other:cara)) == 0)
}
e4_jul <- read_pitraw2012("data/raw/curated-2012/pitRaw2012.csv") |>
    filter(coldate == as.Date("2012-07-03"), !blank) |>
    mutate(lakeid = "myv",
           trans = case_when(str_detect(transect, "^BTL-?1$") ~ "btl",
                             str_detect(transect, "^HAG-?1$") ~ "hag",
                             transect == "KAL-1" ~ "kal",
                             transect == "NON" ~ "non",
                             transect == "VIN" ~ "vin"),
           second = jrow >= 112,
           setdate = if_else(second, as.Date("2012-07-03"), as.Date("2012-06-19")),
           coldate = if_else(second, as.Date("2012-07-17"), as.Date("2012-07-03"))) |>
    filter(!is.na(trans), dist != 200)
e4_avg <- filter(pit, lakeid == "myv", dist != 200,
                 setdate == as.Date("2012-06-19"), coldate == as.Date("2012-07-03"))
# One count per plot and block, and each plot's two counts average to the
# value in pitfalls-08-17.csv (or equal it where there is one count):
e4_cols <- c("aran_other", "liny", "acar_total", "lyco_total", "gnap", "opil",
             "stap", "cara")
stopifnot(nrow(e4_avg) == 16, nrow(distinct(e4_jul, trans, dist, second)) == nrow(e4_jul),
          setequal(paste(e4_avg$trans, e4_avg$dist), paste(e4_jul$trans, e4_jul$dist)),
          isTRUE(all.equal(
              e4_jul |> group_by(trans, dist) |>
                  summarize(across(all_of(e4_cols), mean), .groups = "drop") |>
                  arrange(trans, dist) |> select(all_of(e4_cols)) |> as.data.frame(),
              e4_avg |> arrange(trans, dist) |> select(all_of(e4_cols)) |>
                  mutate(across(everything(), \(x) replace_na(x, 0))) |> as.data.frame(),
              check.attributes = FALSE)))
pit <- pit |>
    anti_join(e4_avg, by = c("lakeid", "dist", "trans", "setdate", "coldate")) |>
    bind_rows(select(e4_jul, lakeid, dist, trans, setdate, coldate, all_of(e4_cols)))

# Seven lost or missing pitfall samples (2013-2016; comments in
# pitfalls-11-19.csv say "Sample missing", "Pitfall lost", "pitfall out of
# ground", "cup pulled out of ground?", "cup dropped") have lyco_total = 0 while
# every other analysed taxon is NA. Their wolf-spider zeros are set to NA so
# the samples drop out for every taxon (review/27-data-flags-output.txt):
e8_lost <- with(pit, lakeid == "myv" & !is.na(setdate) & !is.na(lyco_total) &
                    is.na(liny) & is.na(gnap) & is.na(opil) & is.na(stap) &
                    is.na(cara)) %in% TRUE
stopifnot(sum(e8_lost) == 7, all(pit$lyco_total[e8_lost] == 0))
pit <- pit |> mutate(lyco_total = if_else(e8_lost, NA_real_, lyco_total))


# Common end of season (S4 in review/ISSUES.md; review/37). The last
# collection moved later over the study (yearly median from 07/23 in 2009 to
# 08/18 in 2017), so every year is cut at 07/23, the earliest yearly median
# last-collection date. The start is not cut (no trend with year). A sample
# set before the cutoff and collected after it keeps the share of its days
# before the cutoff (`daysout`) and the same share of its count (`trunc_frac`;
# assumes a constant catch rate within that sample). Samples set on or after
# the cutoff are dropped. Used for both pitfalls and infalls.
truncate_season <- function(x) {
    cutoff <- make_date(year(x$coldate), 7, 23)
    x |>
        mutate(sample_days = as.numeric(coldate - setdate),
               daysout = pmax(0, as.numeric(pmin(coldate, cutoff) - setdate)),
               trunc_frac = daysout / sample_days,
               coldate = pmin(coldate, cutoff)) |>
        filter(daysout > 0)
}



# clean piftall data
pit_clean <- pit |>
    # only include data from lakeid = "myv" (the other lake has gaps) and dist = 200 (which is an error)
    # remove trans "kal2" which is an error
    filter(lakeid == "myv", dist != 200, trans != "kal2") |>
    # create variable for year
    # create variables for aggregated abundances of certain groups
    mutate(year = year(coldate),
           sheet = aran_other + liny) |>
    # rename 'acar_total" as "acar" and "lyco_total" and "lyco
    rename(acar = acar_total,
           lyco = lyco_total) |>
    # eliminate sample with missing set date
    filter(!is.na(setdate)) |>
    # Gather days out (whole samples) for mean and sd calc below:
    (\(x) {
        daysout <<- as.numeric(x$coldate - x$setdate)
        daysout <<- daysout[!is.na(daysout)]
        return(x)
    })() |>
    # define span of sampling season by year and site, cut at the common end
    truncate_season() |>
    # select columns to keep
    select(trans, dist, year, setdate, coldate, daysout, trunc_frac, lyco, sheet,
           gnap, opil, acar, stap, cara) |>
    # convert to long form
    # keep specific taxa that make most sense for analysis
    pivot_longer(lyco:cara, names_to = "taxon", values_to = "count") |>
    # Make pivot_longer produce output identical to previous call to gather:
    arrange(match(taxon, unique(taxon))) |>
    # calculate total year abundance for each taxon and site
    # a few "counts" are averages, so round
    group_by(trans, dist, year, taxon) |>
    # remove rows with no counts:
    filter(!is.na(count)) |>
    summarize(count = round(sum(round(count) * trunc_frac, na.rm = TRUE)),
              first_day = min(setdate),
              last_day = max(coldate),
              season_days = sum(daysout),
              .groups = "drop") |>
    # sort by year within site and taxon
    arrange(trans, dist, taxon, year)


# mean and sd for how often pitfall traps were sampled:
daysout |> mean()
# [1] 14.54329
daysout |> sd()
# [1] 3.930394



#=====Infall data====
# load data
inf1 <- read_csv("data/raw/infalls-08-17.csv")
inf2 <- read_csv("data/raw/infalls-13-19.csv")

#find columns that don't match
colnames(inf2)[which(!colnames(inf2) %in% colnames(inf1))]
colnames(inf1)[which(!colnames(inf1) %in% colnames(inf2))]

# pull columns used for future analyses
i1 <- inf1 |>
    unique()  # one row is duplicated

# Two 2012 samples appear twice under one plot and date (E5).
# - Hag 5 m 2012-06-05 to 06-19 (lines 863-864 of infalls-08-17.csv): the
#   original entry and processing sheets label these "SUBSAMPLE 1" and
#   "SUBSAMPLE 2", both with "Total in sample" 770, which equals their summed
#   midges (review/24-jamie-2012-files-output.txt; confirmed by a
#   collaborator). They are summed into one sample.
# - Non 50 m 2012-07-17 to 07-31 (lines 942/944): curation notes say one copy
#   is probably the missing kal 5 m sample. Field sheets don't say which, so
#   line 944 is assigned to kal 5 m as predicted from other distances,
#   neighbouring samples, and season (review/E5-pair-assignment.md; about
#   92-95% accurate on known cases with similar evidence).
# Rows are identified by their values, not row position:
e5_hag5_a <- with(i1, lakeid == "myv" & trans == "hag" & dist == 5 &
                      setdate == as.Date("2012-06-05") &
                      coldate == as.Date("2012-06-19") &
                      bgch == 4 & smch == 291) %in% TRUE    # line 863
e5_hag5_b <- with(i1, lakeid == "myv" & trans == "hag" & dist == 5 &
                      setdate == as.Date("2012-06-05") &
                      coldate == as.Date("2012-06-19") &
                      bgch == 7 & smch == 468) %in% TRUE    # line 864
e5_to_kal5 <- with(i1, lakeid == "myv" & trans == "non" & dist == 50 &
                       setdate == as.Date("2012-07-17") &
                       coldate == as.Date("2012-07-31") &
                       bgch == 0 & smch == 601) %in% TRUE    # line 944
stopifnot(sum(e5_hag5_a) == 1, sum(e5_hag5_b) == 1, sum(e5_to_kal5) == 1,
          all(i1$fract_bgch[e5_hag5_a | e5_hag5_b] == 1),
          all(i1$fract_smch[e5_hag5_a | e5_hag5_b] == 1))
# At kal 5, 50, and 150 m, one infall sample starts before the previous one
# was collected, in 2008 (set 06-23, previous collected 06-26) and 2011 (set
# 07-19, previous collected 07-20). Pitfall traps at these plots were serviced
# on 2008-06-26 and 2011-07-20, so those are used as the set dates:
e7_2008 <- with(i1, lakeid == "myv" & trans == "kal" & dist %in% c(5, 50, 150) &
                    setdate == as.Date("2008-06-23") &
                    coldate == as.Date("2008-07-08")) %in% TRUE
e7_2011 <- with(i1, lakeid == "myv" & trans == "kal" & dist %in% c(5, 50, 150) &
                    setdate == as.Date("2011-07-19") &
                    coldate == as.Date("2011-08-02")) %in% TRUE
stopifnot(sum(e7_2008) == 3, sum(e7_2011) == 3)
i1 <- i1 |>
    mutate(setdate = case_when(e7_2008 ~ as.Date("2008-06-26"),
                               e7_2011 ~ as.Date("2011-07-20"),
                               .default = setdate)) |>
    mutate(bgch = if_else(e5_hag5_b, bgch + i1$bgch[e5_hag5_a], bgch),
           smch = if_else(e5_hag5_b, smch + i1$smch[e5_hag5_a], smch),
           trans = if_else(e5_to_kal5, "kal", trans),
           dist = if_else(e5_to_kal5, 5, dist)) |>
    filter(!e5_hag5_a) |>
    select(lakeid, dist, trans, setdate, coldate, daysout,
           contains("bgch"), contains("smch"))

i2 <- inf2 |>
    unique() |> # one row is duplicated
    # This row is a duplicated version of another with a slight (erroneous)
    # change:
    filter(!(trans == "btl" & dist == 5 & setdate == as.Date("2013-06-05") &
             coldate == as.Date("2013-08-14"))) |>
    select(lakeid, dist, trans, setdate, coldate, daysout,
           contains("bgch"), contains("smch"))

# check that each sample appears once per file (among rows kept below)
inf_kept <- \(x) filter(x, lakeid == "myv", !is.na(setdate))
# Two 2008 samples in infalls-08-17.csv appear twice, once with counts and once
# all NA (a "missing data" placeholder and a possibly fallen trap). They are
# allowed here; the NA copies are dropped by the NA-count filter below:
inf_known_dups <- tribble(
    ~lakeid, ~dist, ~trans,                ~setdate,                ~coldate,
    "myv",     150,  "non", as.Date("2008-06-04"), as.Date("2008-06-10"),
    "myv",       5,  "vin", as.Date("2008-05-30"), as.Date("2008-06-09"))
check_unique_key(inf_kept(i1), known = inf_known_dups, label = "i1")
check_unique_key(inf_kept(i2), label = "i2")

# check that overlapping data match before combining
inf_mismatch <- compare_overlap(i1, i2)
if (nrow(inf_mismatch) > 0) {
    print(inf_mismatch, n = Inf)
    stop("Overlapping infall samples disagree (shown above).", call. = FALSE)
}

# join new and old data to get full extent
inf <- full_join(i1, i2,
                 by = join_by(lakeid, dist, trans, setdate, coldate, daysout,
                              fract_bgch, bgch, fract_smch, smch))


# clean infall data
inf_clean <- inf |>
    # only include data from lakeid = "myv" (the other lake has gaps)
    filter(lakeid=="myv") |>
    # create variable for year
    # calculate trapping days
    # correct large (bgch) and small (smch) midges for subsampling; calculate total midge abundance
    mutate(year = year(coldate),
           bgch = bgch/fract_bgch,
           smch = smch/fract_smch,
           midges = bgch + smch) |>
    # eliminate sample with missing set date
    filter(!is.na(setdate)) |>
    # remove rows with no midge counts
    filter(!is.na(midges)) |>
    # cut at the common end of season (see `truncate_season()`)
    truncate_season() |>
    mutate(across(c(midges, smch, bgch), \(x) x * trunc_frac)) |>
    # calculate total year abundance for each taxon and site
    group_by(trans, dist, year) |>
    summarize(midges = sum(midges, na.rm = TRUE),
              small_midges = sum(smch, na.rm = TRUE),
              big_midges = sum(bgch, na.rm = TRUE),
              midge_first_day = min(setdate),
              midge_last_day = max(coldate),
              midge_days = sum(daysout),
              .groups = "drop")

# merge data frames and save
myv_arth <- left_join(pit_clean, inf_clean, by = join_by(trans, dist, year)) |>
    # as.data.frame() |>
    select(trans, dist, year, contains("midges"), taxon, everything())
write_csv(myv_arth, "data/myv_arth.csv")

