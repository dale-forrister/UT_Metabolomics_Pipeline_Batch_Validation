# Per-run tables (reference)

Columns of the older per-standard tables the scorer still writes next to the truth-list scores.

One row per standard. The first columns are the run label, the swept parameter value(s) and
`run_n_features` (total features in the run). The run also writes `<run>_MH_area.csv` /
`_MH_area_boxplot.pdf/.png` (`[M+H]+` area per sample, own vs other cocktail).

**Recovery status (first columns after `compound`, `cocktail`).** Per standard, which ions were
recovered by annotation and which are possibly present but missed by annotation (from the
annotation-independent m/z+RT check described below). An ion counts as found in ≥ 5% of its own
samples (`--found_min_pct`).

* `standard_status`: `recovered by annotation` (main adduct or `[M+H]+` annotated) /
  `possibly present, missed by annotation` (neither annotated, but found by m/z+RT) / `not found`
* `main_status`, `mh_status`: `annotated` / `annotated + m/z+RT extra` (annotated, and m/z+RT
  finds it in ≥ 5% more samples on unannotated rows) / `missed by annotation` / `not found` /
  `(no such ion)`; `(also in other cocktail)` is appended when the m/z+RT hit is in ≥ 10% of the
  other cocktail (`--other_max_pct`), i.e. not specific (e.g. 7-methoxycoumarin, a real peak in S2)
* `main_pct_annotated`, `mh_pct_annotated`: % own samples, detected on an annotated row
  (= `*_pct_det_own`)
* `main_pct_mzrt`, `mh_pct_mzrt`: % own samples with a detected peak at the m/z and RT
  (= `mzrt_*_pct_own`)
* `main_pct_missed_by_annotation`, `mh_pct_missed_by_annotation`: % own samples found by m/z+RT
  but on no annotated row (= `mzrt_*_pct_unannotated`)

The standard-level status is coarse (one annotated ion is enough); the ion-level status shows
e.g. that the main adducts of p-coumaric, abscisic, citric and gibberellic acid are present in
62–98% of their samples but never annotated.

| Block | Columns | Meaning |
|---|---|---|
| main adduct | `main_*` | the adduct marked `main_adduct = TRUE` in the truth table |
| [M+H]+ | `mh_*` | the protonated ion (`mh_is_main` = it is also the main adduct) |
| totals | `annotated`, `n_features`, `n_adducts`, `best_score`, `pct_own_any`, `pct_other_any` | all annotated features of the standard |
| other adducts | `other_adducts`, `other_feature_ids` | annotated adducts that are neither main nor [M+H]+, e.g. `[2M+Na]+ (2)` |

Within `main_*` and `mh_*`:

* `found`: mzmine annotated that adduct
* `feature_detail`: `featureID@RT(n own-cocktail samples present)` for each annotated feature
* `pct_own`, `pct_C1` … `pct_C5`: % of the standard's own-cocktail samples (all, and per concentration) in which the ion is present
  (area > 0, so with gap filling this **includes gap-filled values**)
* `pct_det_own`, `pct_det_C1` … `pct_det_C5`: same, but only samples where mzmine **detected** the ion
  (`feature_state = DETECTED`); use these to compare settings when gap filling is on
* `rt_*`, `mz_*`: mean / min / max across those samples; `ppm_*` vs `theoretical_mz`
* `split_type`:
  * `single feature`
  * `within-sample split`: 2+ features present together in ≥ 20% of detected samples (peak split or co-eluting peaks)
  * `RT drift (run order)`: features replace each other across samples, in step with acquisition date
  * `between-sample split`: features replace each other, not linked to run order
  * `sporadic split`: minority feature(s) in ≤ 5% of detected samples
  * `not detected`
* `n_samples_multi` (samples with 2+ features), `n_samples_alt` (samples only on a minority feature)

`pct_other_any` is presence in the *other* cocktail; it should be ~0.

**Annotation-independent check (`mzrt_main_*`, `mzrt_mh_*`).** The columns above depend on
mzmine annotating the feature (spectral library match: needs an MS2 scan, a good match and a
row RT within 0.2 min of the library RT). As a backup, the scorer also asks per sample: is
there a **DETECTED** peak, on *any* feature row, within 10 ppm of the ion's theoretical m/z and
within ±0.5 min of the compound's expected cocktail RT (median `new_rt` in
`libraries/*_rt_patch.csv`, not the truth table's `library_rt`, which is the pure-standard RT)?
For standards of the same cocktail with an ion at the same m/z (p- / 3-coumaric acid) the window
is shrunk to half their RT distance (0.136 min).

* `mzrt_*_pct_own`, `mzrt_*_pct_C1` … `C5`: % own-cocktail samples with such a peak
* `mzrt_*_pct_other`: same in the other cocktail (specificity control; should be ~0)
* `mzrt_*_pct_unannotated`: % own samples found here but on no row annotated as this ion
* `mzrt_*_rt_window`, `mzrt_*_expected_rt`, `mzrt_*_n_rows`, `mzrt_*_rows`

Options: `--rt_ref`, `--mzrt_ppm` (10), `--mzrt_rt_win` (0.5).

Why ±0.5 min: on identity-confirmed peaks (detected on a row annotated as that standard, r1b
noise 25, n = 2,922) the RT deviation from the expected cocktail RT is median 0.045 min, 95% ≤
0.19, 99% ≤ 0.43, max 0.71 min; 95.4% are within 0.2 min, 99.2% within 0.5 min. With 0.2 min,
L-tryptophan (23% of its peaks outside), lariciresinol (19%), dihydroxycoumarin (11%) and
abscisic acid (10%) are missed. Widening 0.2 → 0.5 raises m/z+RT recovery (`[M+H]+` 58.4 →
62.3%, main 76.4 → 78.1%; L-tryptophan 66 → 94%) while the other-cocktail rate barely moves
(`[M+H]+` 3.5 → 4.4%, main 5.2 → 6.1%; the increase is 7-methoxycoumarin, a real S2 peak).
Going to 0.75 adds < 1 point. To check: gallic acid `[M+H]+` jumps 14 → 65% because a peak at
~1.46 min (0.27 min after gallic acid, S2 only) falls in the window; it may be another
compound.

The two are complementary, not one a superset of the other: the m/z+RT check misses peaks
that drift > 0.5 min from the expected RT, and it cannot tell a standard from another compound
at the same m/z and RT (check `mzrt_*_pct_other`).

**Sweep summary (`sweeps/<round>/results/summary.csv`).** One row per run: swept value(s),
`run_n_features`, `n_annotated`, then for `[M+H]+` (`mh`) and the main adduct (`main`) the mean
over standards of `annot_*_own` / `_C1`–`_C5` (annotated row, detected) next to `mzrt_*_own` /
`_C1`–`_C5` (m/z+RT, detected), `mzrt_*_other`, `mzrt_*_unannotated`, plus `pct_other_any` and
`mh_single_feature`, and counts: `n_std_recovered_by_annotation`, `n_std_missed_by_annotation`,
`n_std_not_found`, `n_ions_missed_by_annotation`, `n_ions_annot_plus_mzrt_extra`. Rewritten every
time the sweep is scored.
