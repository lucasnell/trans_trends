# Handoff: code and statistical review

*Note: dates are written year/month/day.*

State as of 2026/12/21. Full details are in `review/ISSUES.md`.

## Done

- **Data errors E1–E9:** all fixed in `scripts/00-clean-data-round1.R`
  (E9, misaligned comments in `pitfalls-08-17.csv`, is documented and
  deliberately not fixed). `data/myv_arth.csv` has been regenerated four
  times; `review/23-compare-myv-arth-output*.txt` records each change.
- **2012 data (E4, E5):** rebuilt from the collaborator's original entry
  files in `data/raw/curated-2012/`, with his confirmation. E5 pair 2
  (non 50 m vs kal 5 m, 2012/07/17–07/31) is assigned by prediction, and
  that is final.
- **Collaborator questions:** all five answered (2026/12/21). Damaged-trap
  samples are kept; 2008 infall counts are already scaled; 2012 pitfalls were
  not subsampled; low early-year pitfall effort is real.
- **Package P1–P3:** fixed in `TransTrendsPkg` 1.0.6 (package commit
  `4a4c114`), installed in renv and recorded in `renv.lock`. Posterior draws
  are identical to 1.0.5.
- **Minor M1–M2:** fixed; `05` now writes `tables/effect-sizes.csv`.
- **Collaborator summary of S1–S4 and S6:** a Claude Doc,
  https://claude.ai/artifact/W72wioJr468Q23kKQkZDLB (private until shared).

## Not done

1. **Refit.** `rds_files/` predates all data fixes, so every model number in
   `ISSUES.md` (S1–S6) is from the old data. Rerun `02`, `04`, and `05`.
2. **Sensitivity analyses at the refit:** the 2014 midge gap (S4), and
   dropping damaged-trap samples ("out of ground", "spilled", "tipped"; list
   in `review/27-data-flags-output.txt`).
3. **Statistical issues S1–S6** (all open; S5 partly):
   - S1: report long-run effects, β / (1 − φ), under `change = TRUE`.
   - S2: first year of each series isn't drawn from its long-run
     distribution (needs a Stan change or `change = FALSE`).
   - S3: no taxon × year random effect (needs a Stan change).
   - S4: sampling window drifts across years; 2014 midge gap.
   - S5: intervals are now written to the table; the paper must report them.
   - S6: prior sensitivity for the among-taxa SDs.
4. **Optional:** a within-plot date-overlap check in the cleaning script (E6),
   and a key-based infall join (E5 note).

## Interpretation points from the collaborator

- Pitfall catch is activity density; arthropods may move less when midges
  are abundant, which would bias the midge effect on pitfall catch downward.
- He expects 2014 per-day midge rates to be too high; our checks (scripts 26
  and 31) lean weakly the other way.
