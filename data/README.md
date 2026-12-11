# `data`



Folder contents:

```
.
├── external                (not tracked; see below)
│   └── Einarsson_Myvatn_midge_time_series.xlsx
├── gadm41_ISL_0.geojson
├── myv_arth.csv
├── Myvatn_WSGUTM28.geojson
├── pitfall_locations.csv
├── raw
│   ├── curated-2012
│   │   ├── 2012 Myvatn Transect Data.xlsx
│   │   └── pitRaw2012.csv
│   ├── infalls-08-17.csv
│   ├── infalls-13-19.csv
│   ├── metadata-infall.csv
│   ├── metadata-pitfall.csv
│   ├── pitfalls-08-17.csv
│   └── pitfalls-11-19.csv
└── README.md
```




File descriptions:

- `external/Einarsson_Myvatn_midge_time_series.xlsx`: annual window-trap
  midge counts at Mývatn (Einarsson et al. 2026, *Aquatic Ecology* 60:58).
  Not tracked in git: download it from
  https://doi.org/10.6084/m9.figshare.30471884 and save it here under this
  name. Used only by `review/26-compare-window-traps.R`.
- `gadm41_ISL_0.geojson`: outline of Iceland
- `myv_arth.csv`: cleaned dataset; see below for column descriptions
- `Myvatn_WSGUTM28.geojson`: outline of Lake Myvatn, Iceland
- `pitfall_locations.csv`: UTM (zone 28, WGS84) locations of all pitfall traps 
  by site and distance from the lake
- `raw/curated-2012/`: original 2012 entry files from a collaborator, copied
  unchanged. `pitRaw2012.csv` is the 2012 pitfall entry sheet (CR line
  endings); `00-clean-data-round1.R` takes the two counts behind each
  averaged 2012 06-19 to 07-03 pitfall sample from it.
  `2012 Myvatn Transect Data.xlsx` holds the 2012 infall, sticky-card, and
  pitfall sheets, used to check 2012 dates and duplicate infall samples
  (`review/24-jamie-2012-files.R`).
- `raw/infalls-08-17.csv`: raw data for infall traps catching midge emergences
  (2008-06-03 to 2017-07-29);
  many rows are duplicated with `raw/infalls-13-19.csv`
- `raw/infalls-13-19.csv`: raw data for infall traps catching midge emergences
  (2013-06-18 to 2019-08-08);
  many rows are duplicated with `raw/infalls-08-17.csv`
- `raw/metadata-infall.csv`: column names and descriptions for
  `raw/infalls*.csv` files
- `raw/metadata-pitfall.csv`: column names and descriptions for
  `raw/pitfalls*.csv` files
- `raw/pitfalls-08-17.csv`: raw data for pitfall traps catching ground-dwelling 
  predatory arthropods (2008-06-25 to 2017-07-29);
  many rows are duplicated with `raw/pitfalls-11-19.csv`
- `raw/pitfalls-11-19.csv`: raw data for pitfall traps catching ground-dwelling 
  predatory arthropods (2011-07-17 to 2019-08-08);
  many rows are duplicated with `raw/pitfalls-08-17.csv`


Cleaned data column descriptions:

- `trans`: Transect location at Myvatn; unique values are
  `"btl"` (site Fellshóll), `"hag"` (Haganes), `"kal"` (Kálfaströnd),
  `"non"` (Nóntangi), and `"vin"` (Vindbelgur)
- `dist`: Distance from the lake; unique values are 5, 50, 150, 500
- `year`: Year sampled (2008--2019)
- `midges`: Number of total midges in sample on the sampled date
- `small_midges`: Number of small midges in sample on the sampled date
- `big_midges`: Number of large midges in sample on the sampled date
- `taxon`: Taxon that count refers to; unique values are
  `"acar"` (mites), `"cara"` (ground beetles), `"stap"` (rove beetles), 
  `"opil"` (harvestmen), `"gnap"` (ground spiders), `"sheet"` (sheet weavers), 
  and `"lyco"` (wolf spider).
  Mites were not included in our analyses because they are not particularly
  mobile, and many are not predators.
- `count`: Number of individual arthropods of the specified taxon caught 
  in the sample
- `first_day`: First day that (non-midge) arthropod sample was out
- `last_day`: Last day that (non-midge) arthropod sample was out
- `season_days`: Number of days that (non-midge) arthropod sample was out
- `midge_first_day`: First day that midge sample was out
- `midge_last_day`: Last day that midge sample was out
- `midge_days`: Number of days that midge sample was out
