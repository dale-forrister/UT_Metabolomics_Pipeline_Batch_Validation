# First pass (superseded)

Rounds r0–r5 of the first pass, kept for reference. They started from the batch with RT
correction on and were scored before the truth list existed; the second pass in the
[README](../README.md) replaces their decisions.

| Round | Step | Status |
|---|---|---|
| r1 | Mass detection (MS1 noise), no gap filling | done |
| r1b | MS1 noise 25 / 50 **with** gap filling | done, decision pending |
| r2a | Chromatogram builder: m/z tolerance (5 / 10 / 15 ppm) | done: baseline kept (15 ppm / 0.003 Da) |
| r2b | Chromatogram builder: min consecutive scans (2 / 4 / 6 / 8) | done: baseline kept (4) |
| r3a | Resolver: min ratio of peak top/edge (1.5 / 2 / 2.5 / 3) | done: keep 2.5 |
| r3b | Resolver: chromatographic threshold (0.5 / 0.7 / 0.8 / 0.9) | done: keep 0.9 |
| r3c | Resolver: minimum search range RT (0.05 / 0.1 / 0.2 / 0.3 min) | done: keep 0.2 (to revisit: 0.1 merges fewer peaks) |
| r4 | RT correction: off / on with S1 C1 references / on with S2 C1 references | done: off (default) |
| r5 | Alignment: Join aligner RT tolerance (0.2 / 0.3 / 0.5 / 0.75) + RANSAC aligner | done: keep Join 0.5 min (to revisit); RANSAC dropped (did not align, does not scale) |

## Round 0: pilot (in `../LCMS_Analysis_mzmine`), what was fixed before r1

* **Library RTs.** The in-house library spectra for standards from the I1/I2 pure-standard
  batches were acquired on the 15-min gradient; the cocktails ran on the 20-min gradient.
  These compounds elute 1–4 min earlier in the cocktails (abscisic acid 9.37 → 7.61,
  nerolidol 14.99 → 11.14, piperine 12.40 → 9.52, ...), so with a 0.5 min library RT
  tolerance 8 standards were never annotated. Patch: every library entry's RT was set to the
  mean RT of its feature across its cocktail's samples
  (`libraries/UT_Austin_in_house_V2_cocktailRT_20261031.json`; per-entry source in
  `*_rt_patch.csv`). A library rebuilt from the mixtures is being made separately.
* **Lariciresinol** had no library spectrum; one cocktail MS2 spectrum of its main ion
  (m/z 219.1014, in-source fragment `[M-C7H10O3+H]+`) was added to V2.
* **Library search RT tolerance 0.5 → 0.2 min**, so the isomers 3-coumaric acid (6.08)
  and p-coumaric acid (5.80) can no longer match each other's peak. Both are in S1; their
  assignment is by elution order (p- before 3-, as in the pure-standard runs) and should be
  confirmed by injecting one of them alone on the 20-min gradient.
* **Main adduct** in the truth table = most abundant adduct in the cocktails (median area,
  pilot run, MS1 noise factor 5). Changed vs the pure-standard ranking: abscisic acid and
  gibberellic acid → `[M+Na]+`, gallic acid → `[M-H2O+H]+`.
* Result with V2 library (MS1 noise factor 5, 0.5 min tolerance): 21/22 standards annotated
  (V1: 13/22). Not annotated: **sparteine** (no feature in S1 at all).
* Known library issues (for the new library): the most abundant ion of abscisic acid,
  gibberellic acid and citric acid (`[M+Na]+`) and of the coumaric acids (`[M-H2O+H]+`)
  is never annotated, although the features exist with MS2; these spectra do not pass
  the match (cosine ≥ 0.7, ≥ 4 matched signals).
* Splits seen in the pilot: RT drift late in the series for L-tryptophan (2.92 → 3.41) and
  phenylalanine (1.64 → 1.86), i.e. an alignment / RT-correction issue for r4/r5.

### Standard stability: degradation, or present but not annotated?

Several standards are found in fewer samples, and with smaller peaks, in later batches. Two
explanations: (1) the compounds **degrade** in the cocktail solutions, or (2) they are still
there but **not annotated**, e.g. because their RT shifted and the library match fails. To
tell them apart, detection was checked independently of annotation: a detected peak at the
ion's m/z (10 ppm) within ±0.5 min of its cocktail RT, on any feature row (`mzrt_*`, see
Results table).

**Evidence for degradation (salicylic, citric, gallic acid, emodin).** Run r1 noise 5 (no gap
filling), detected peaks, own-cocktail samples:

| Ion | Detected: Apr–Aug 25 → Sep 25–Jun 26 → Jul–Oct 26 | Peak height change per year (C1 / C2 / C3) |
|---|---|---|
| Salicylic acid `[M+H]+` | C3: 5/5 → 3/9 → 1/6 | −32 / −41 / −53% |
| Citric acid `[M+H]+` | C3: 4/5 → 2/9 → 0/6 | −29 / −38 / −63% |
| Emodin `[M+H]+` | C4: 5/5 → 4/10 → 3/5 | −79 / −67 / −62% |
| Gallic acid `[M-H2O+H]+` | C4: 5/5 → 2/10 → 0/5 | +19 / +17 / −31% |

* **The peaks are gone, not just unannotated.** For these ions, detection without annotation
  falls exactly as far as annotation (noise 25 run, % detected / % annotated: salicylic acid
  53 / 53 in 2025 H1 → 33 / 33 in 2026 H2; emodin 60 / 60 → 42 / 42 in 2026 Q2; gallic acid
  73 / 73 → 27 / 27 in 2026 Q2). There is no unannotated peak left at their m/z and RT.
* **The signal shrinks before it disappears:** peak heights fall 30–80% per year at C1–C3,
  where the compounds are still detected. An RT shift would move the peak, not make it smaller.
* **No RT drift that could hide them:** across all standards the median RT shift from the
  cocktail RT stays within ±0.06 min in every period (2025 H1 to 2026 H2), and the spread
  does not grow over time.
* **Compound-specific, not the instrument:** methionine, indole-3-acetic acid and caffeine are
  detected in 85–100% of samples in every period, without a consistent height trend.

**Evidence for missed annotation (other standards).** Here the peak is still detected but
sits on a second, unannotated feature row (noise 25 run, % detected / % annotated):
caffeine 96 / 37 in 2026 H2, L-tryptophan 85 / 56 in 2026 H2, dihydroxycoumarin 92 / 50 and
96 / 27 in 2026 Q1–Q2. These are not degradation; they are fixed in the annotation / alignment
steps, not in the samples.

**Todo: Once settings have been chosen, generate a graph for each standard TIC over time to detect these trends**

**Conclusion.** For salicylic acid, citric acid, emodin and gallic acid the data support
degradation: detection, not only annotation, is lost, and the peaks shrink first. For
caffeine, L-tryptophan and dihydroxycoumarin, the apparent losses are annotation. (Piperine
at C1 is a third case: missed in 4 of 5 samples in Jul–Oct 26 while its peaks are not
shrinking, so probably a peak-processing issue at high concentration.) Degradation caps what
any processing setting can recover, so settings are compared on the stable compounds and on
detection, not annotation.

## Round 1: MS1 noise (`sweeps/r1_ms1_noise`)

**Question.** Which MS1 noise factor (Mass detection, "Factor of lowest signal") keeps
the standards, including the low concentrations, without excess noise features?

**Grid.** `ms1_noise_factor` = 5, 10, 25, 50, 100, 200. All other parameters as in
`config/base_template.mzbatch` (base value 100). Note: "Import MS data" also has an
advanced MS1 detector (noise factor 5); the later Mass detection step recalculates the
mass lists, so the swept value is the one used downstream.

**What to compare.** `main_pct_C1`–`C5` and `mh_pct_*` (especially C4/C5), number of
standards found, `split_type`, `pct_other_any`, and the run's total feature count.

**Status.** Done (6 runs, 0.7–3.6 min each). Tables: `sweeps/r1_ms1_noise/results/`.

**Results.** From the results tables, averaged over the 22 standards. "Best ion %" = for each
standard the better of `main_pct_own` / `mh_pct_own`; C1–C5 the same per concentration;
"`[M+H]+` %" = `mh_pct_own`; "any ion %" = `pct_own_any` (any annotated adduct). Total
features = rows in the run's feature table.

| Noise factor | Total features | Annotated (≥ 1 sample) | `[M+H]+` found | Best ion % | C1 | C2 | C3 | C4 | C5 | `[M+H]+` % | Any ion % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 54,549 | 21 | 19 | 75 | 84 | 81 | 77 | 74 | 61 | 60 | 81 |
| 10 | 33,736 | 21 | 19 | 74 | 84 | 82 | 76 | 70 | 59 | 58 | 80 |
| 25 | 16,344 | 21 | 18 | 71 | 82 | 80 | 72 | 66 | 53 | 55 | 76 |
| 50 | 9,128 | 21 | 18 | 64 | 78 | 73 | 64 | 60 | 46 | 51 | 72 |
| 100 | 4,514 | 19 | 15 | 55 | 71 | 63 | 59 | 48 | 35 | 43 | 63 |
| 200 | 2,326 | 20 | 16 | 56 | 71 | 62 | 61 | 53 | 36 | 45 | 64 |

* Raising the noise factor removes the **weakest peaks first**: samples lost between noise 5 and
  10 had a median area of ~3×10⁴ (kept: ~3×10⁶). Total features fall ~23-fold from 5 to 200.
* Up to 10: no real loss of standards, 38% fewer features. 25: −5 points, almost all at C4/C5.
  ≥ 50: losses reach C1–C3 and some ions vanish (gibberellic acid `[M+H]+` 81% → 4% of samples,
  raffinose `[M+H]+` 25% → 0%).
* The standards lost first are the weak / degrading ones (salicylic, citric, gallic acid,
  emodin). Some standards *improve* at higher noise (formononetin, caffeine, piperine,
  dihydroxycoumarin), consistent with less peak splitting / mis-alignment.
* "Annotated" / "`[M+H]+` found" count a standard if it is in ≥ 1 sample, so they hide the
  sample-level losses; compare runs on the `pct` columns.

Detection-based (m/z+RT, detected peaks; `summary.csv`, mean over standards):

| Noise factor | Features | `[M+H]+` own % | C1 | C3 | C5 | main own % | main C5 | `[M+H]+` other cocktail % |
|---|---|---|---|---|---|---|---|---|
| 5 | 54,549 | 70.1 | 80.5 | 72.0 | 53.4 | 81.3 | 70.5 | 13.4 |
| 10 | 33,736 | 67.5 | 79.5 | 70.4 | 50.0 | 81.0 | 70.2 | 7.9 |
| 25 | 16,344 | 62.3 | 78.5 | 62.4 | 44.1 | 78.1 | 65.7 | 4.4 |
| 50 | 9,128 | 56.8 | 73.5 | 52.8 | 40.9 | 74.7 | 60.2 | 3.8 |
| 100 | 4,514 | 50.8 | 68.0 | 48.6 | 38.2 | 70.4 | 51.4 | 2.3 |
| 200 | 2,326 | 44.1 | 59.4 | 43.5 | 31.1 | 65.6 | 40.9 | 0.9 |

* Detection falls steadily with the noise factor (about 5 points of `[M+H]+` per step from 10
  upwards, most at C3–C5), so the trade-off is real and not an annotation effect.
* The low noise factors also detect more in the *other* cocktail at the standards' m/z / RT
  (13% at 5, 8% at 10, 4% at 25): extra detections there are background, not standards.

**Two options for the noise level.**

1. **No gap filling → MS1 noise factor 10.** Each sample's value comes only from peaks
   detected in that sample. Almost no standard detections lost vs 5, 38% fewer features.
   Missing samples stay missing (zeros), which leaves gaps in the low-concentration end of the
   response curves.
2. **Gap filling → MS1 noise factor 25 or 50.** A higher noise factor gives a much cleaner
   feature list (16k / 9k features vs 34k), and gap filling (Feature finder) goes back into
   every sample and integrates the peak wherever the aligned feature was missed. That can fill
   in the weak samples, but only for features that were detected in at least one sample; ions
   that vanish completely at a given noise level cannot be recovered. Risk: in samples where the
   compound is really absent, gap filling integrates baseline noise, which adds low values that
   can affect feature correlation (correlation grouping, ion identity networking, compound
   grouping) and any later correlation analysis. Keep it conservative (tight m/z and RT).

**Decision.** See r1b: gap filling changes the answer.

## Round 1b: MS1 noise with gap filling (`sweeps/r1b_ms1_noise_gap`)

**Question.** With gap filling, does noise 25 or 50 recover as many samples per concentration
(`[M+H]+` / main adduct) as noise 5–10 without it, while keeping the cleaner feature list?

**Setup.** Template `config/base_template_gap.mzbatch` = base template + two steps after
"Feature list blank subtraction" and before "Correlation grouping":

* **Feature finder (multithreaded)** (gap filling): m/z tolerance 0.001 / 5 ppm, intensity
  tolerance 0.2, RT tolerance 0.1 min, minimum scans 4 (= chromatogram builder minimum
  consecutive scans, so a filled peak needs the same shape as a detected one).
* **Duplicate peak filter**: NEW AVERAGE mode, m/z 0.001 / 5 ppm, RT tolerance 0.1 min
  (below the 0.28 min gap between the 3- / p-coumaric acid isomers).

The RT tolerances were empty and min scans was 1 in the template as saved from the GUI; set
as above (original kept as `config/base_template_gap.mzbatch.bak`). Otherwise mzmine
defaults. Grid: `ms1_noise_factor` = 25, 50.

**Compare against r1** (noise 10, no gap filling): `mh_pct_C1`–`C5` / `main_pct_C1`–`C5`,
total features, and whether gap-filled values show up in samples / at concentrations where the
standard should be absent (`pct_other_any`, the other cocktail, is the built-in check: gap
filling must not raise it).

**Status.** Done (2 runs, 1.0–1.6 min each). Tables: `sweeps/r1b_ms1_noise_gap/results/`.

**Results.** Same columns as r1; "other %" = `pct_other_any` (presence in the cocktail the
standard is *not* in).

| Run | Total features | Best ion % | C1 | C2 | C3 | C4 | C5 | `[M+H]+` % | Other % |
|---|---|---|---|---|---|---|---|---|---|
| noise 10, no gap (r1) | 33,736 | 74 | 84 | 82 | 76 | 70 | 59 | 58 | 4 |
| noise 25, no gap (r1) | 16,344 | 71 | 82 | 80 | 72 | 66 | 53 | 55 | 4 |
| noise 50, no gap (r1) | 9,128 | 64 | 78 | 73 | 64 | 60 | 46 | 51 | 4 |
| **noise 25 + gap filling** | 13,964 | **84** | 94 | 93 | 88 | 76 | 67 | 71 | 11 |
| **noise 50 + gap filling** | **7,792** | 79 | 93 | 91 | 79 | 70 | 63 | 67 | 7 |

* **Gap filling solves the missing-sample problem.** With gap filling, both noise 25 and 50
  find the standards in more samples, at every concentration, than any setting without it
  (C1: 93–94% vs ≤ 84%).
* **Gap filling does not add features; it removes ~15%** (25: 16,344 → 13,964; 50: 9,128 →
  7,792). Feature finder fills values into existing rows, and the Duplicate peak filter then
  merges duplicate rows.
* **Noise 50 + gap filling** has the fewest features of any useful setting: 77% fewer than
  noise 10 without gap filling (7,792 vs 33,736), while finding standards in more samples
  (79% vs 74%; C1 93 vs 84, C5 63 vs 59).
* **Noise 25 + gap filling** finds the most (84%; C3 88 vs 79, C4 76 vs 70) but with 1.8× the
  features of 50 + gap, and more filling in the wrong cocktail (11% vs 7%; 4% without gap
  filling). Values filled into a cocktail that does not contain the standard are baseline /
  noise integrations, so this is the cost of gap filling that matters for feature correlation;
  it is lower at noise 50.
* Peak splitting: with gap filling at noise 50, 15 of the 16 detected standards are a
  `single feature` (no gap filling, noise 10: 11).
* Detection-based comparison (m/z+RT): gap filling does not change detection (gap-filled values
  are not detections), so 25 vs 50 is the r1 comparison: noise 25 detects `[M+H]+` in 62.3%
  vs 56.8% of own samples (C3 62.4 vs 52.8, C5 44.1 vs 40.9) and the main adduct in 78.1 vs
  74.7% (C5 65.7 vs 60.2), with 4.4 vs 3.8% in the other cocktail. The gap-filled values
  then build on these detections: more detected rows at 25 means more rows that can be filled.
* Gap filling cannot restore what is not in the samples: citric acid (41–44%), gallic acid,
  salicylic acid and emodin stay limited (degradation / detection limit, see above).
  Gibberellic acid `[M+H]+` is the main loss going from 25 to 50 (64% → 31%), and the
  3- / p-coumaric acids drop by 12 points each.

Per standard (best ion, % own-cocktail samples):

| Standard | 10 no gap | 25 no gap | 50 no gap | 25 + gap | 50 + gap |
|---|---|---|---|---|---|
| 3-Coumaric acid | 7 | 7 | 4 | 75 | 63 |
| 7-Methoxycoumarin | 81 | 83 | 79 | 100 | 100 |
| Emodin | 63 | 55 | 45 | 68 | 62 |
| Formononetin | 90 | 93 | 94 | 100 | 100 |
| Indole-3-acetic acid | 100 | 100 | 99 | 100 | 100 |
| L-Tryptophan | 85 | 86 | 85 | 98 | 96 |
| Lariciresinol | 100 | 100 | 100 | 100 | 100 |
| Methionine | 100 | 96 | 90 | 100 | 100 |
| Raffinose | 94 | 86 | 82 | 100 | 100 |
| Sparteine | 0 | 0 | 0 | 0 | 0 |
| p-Coumaric acid | 93 | 85 | 75 | 97 | 85 |
| Abscisic acid | 81 | 89 | 82 | 99 | 97 |
| Caffeine | 86 | 79 | 81 | 90 | 99 |
| Citric acid | 44 | 39 | 33 | 44 | 41 |
| Dihydroxycoumarin | 70 | 79 | 63 | 97 | 88 |
| Gallic acid | 67 | 52 | 34 | 67 | 61 |
| Gibberellic acid | 71 | 43 | 4 | 64 | 31 |
| Nerolidol | 94 | 94 | 89 | 99 | 99 |
| Phenylalanine | 91 | 93 | 93 | 98 | 98 |
| Piperine | 75 | 80 | 83 | 99 | 98 |
| Rosmarinic acid | 84 | 76 | 72 | 83 | 81 |
| Salicylic acid | 52 | 39 | 27 | 60 | 43 |

**Gap filling caveat: possible noise in the wrong cocktail.**

`pct_other_any` is the share of samples from the cocktail a standard was *not* spiked into in
which one of its annotated features has an area > 0. It should be ~0. Averaged over the
standards it is 4% without gap filling, 7% at noise 50 + gap filling and 11% at noise 25 + gap
filling. The increase is concentrated in a few standards (caffeine 1% → 17–33%,
dihydroxycoumarin 0–1% → 8–28%, piperine, formononetin); 7-methoxycoumarin is already 41–64%
without gap filling (a real peak at its m/z / RT in S2); 10 standards stay at 0.

Gap filling goes back into every sample where a feature was not detected and integrates
whatever signal is at that m/z / RT (carry-over, background, an ion of the same mass, or
noise). It does not check identity. So a gap-filled value can make a compound look present in
a sample that does not contain it. **What we do not know yet is how low these filled values
are**: the scorer only records presence / absence (area > 0), not size, and the same
uncertainty applies to some of the extra own-cocktail samples gained by gap filling, especially
at C4/C5.

**How low are the wrong-cocktail values? (answer to the point above)**

To check, the scorer now saves the `[M+H]+` area of every standard in every sample
(`*_MH_area.csv`, several `[M+H]+` features of one standard summed), with whether it was
detected or gap-filled, and plots own vs other cocktail per concentration
(`*_MH_area_boxplot.pdf` / `.png`). Noise 25 + gap filling (the worse case):

![MH area by cocktail, noise 25 + gap filling](../sweeps/r1b_ms1_noise_gap/results/r1b_ms1_noise_gap_ms1nf25_MH_area_boxplot.png)

The wrong-cocktail values are technically "present" but far below the real signal. Ratio
of median own-cocktail area to median (non-zero) other-cocktail area, per standard and
concentration, over the standards that have any wrong-cocktail value:

| Concentration | noise 25 + gap: median ratio (min) | noise 50 + gap: median ratio (min) |
|---|---|---|
| C1 | 3,500× (40×) | 810× (83×) |
| C2 | 1,900× (33×) | 600× (190×) |
| C3 | 1,100× (81×) | 830× (320×) |
| C4 | 310× (95×) | 320× (82×) |
| C5 | 51× (34×) | 22× (12×) |

* At C1–C4 the real signal is typically several hundred to several thousand times the
  wrong-cocktail value. No standard × concentration is below 10× on the medians.
* The gap closes only at the **lowest concentration (C5)** (12–98×), and for the
  **weak standards** where the real signal is itself near the floor: 3- and p-coumaric acid
  (33–290×), and at C5 caffeine, phenylalanine, piperine and dihydroxycoumarin (12–77×).
  The single closest wrong-cocktail point is 7-methoxycoumarin at C5 (2.4×), which is the
  real S2 peak at its m/z / RT (mostly `detected`, not gap-filled).
* Not all wrong-cocktail values come from gap filling: at noise 25, 83 of 214 are
  `detected` (131 gap-filled); at noise 50, 80 of 135. Most of the detected ones are
  7-methoxycoumarin.
* The same floor (~1e4) applies inside the own cocktail: for the weakest standards
  (3-coumaric acid, salicylic acid, raffinose, emodin at C4/C5) many gap-filled own-cocktail
  values sit at the same level as the wrong-cocktail fills, so those particular gains should
  not be trusted as real detections.
* This plot is `[M+H]+` only; `pct_other_any` counts any annotated adduct.

**Conclusion.** Gap filling adds low-level values to samples that should be empty, but for
almost all standards and concentrations they are orders of magnitude below the real signal,
so they barely affect quantities or correlations (and presence / absence should come from
`feature_state` or a minimum area anyway, see the note below). The benefit, finding each
compound in nearly every sample it is in (C1 93–94% vs ≤ 84% without gap filling),
outweighs this cost. Care is needed only at C5 and for the weakest standards.

**Note:** with gap filling, do not use presence / absence (area > 0) from the quant table.
Many ions are filled in at very low values, so every feature looks "present" in more samples
than it really is. Presence / absence must come from detected values only (per-sample
`feature_state` in the feature table) or from a minimum area.

Options in the mzmine gap-filling settings (for a later test):

* **Feature finder (multithreaded)** (current): tighter m/z tolerance (now 5 ppm) and RT
  tolerance (now 0.1 min); minimum scans (now 4, = chromatogram builder); intensity tolerance
  (now 0.2; the allowed deviation from the expected peak shape, lower is stricter; check the
  mzmine docs for the exact definition).
* **Same RT and m/z range gap filler**: no tolerance; only integrates within the m/z and RT
  range the feature already covers in the samples where it was detected. Usually stricter.
* **Feature list rows filter before gap filling**: only rows detected in at least N samples are
  kept, so features that came from noise in one or two samples are never filled into the rest.

**Decision.** Final decision still needs to be made. However, to continue the sweep,
**noise 25 + gap filling** will be used in the next rounds. The options: noise 50 + gap filling (fewest features, least filling in the wrong
cocktail, better than any no-gap setting) vs noise 25 + gap filling (most complete response
curves, especially C3–C4 and the weaker standards, at 1.8× the features). The detection-based
numbers favour 25: ~5.5 points more `[M+H]+` detected (~10 at C3) for a small increase in
other-cocktail detections (3.8 → 4.4%).

## Round 2: Chromatogram builder

**Starting point.** `config/base_template_gap.mzbatch` with MS1 noise factor 25 + gap filling
(fixed in the template). Its baseline run is r1b `ms1nf25` (the batch is identical to the
template), so it is not rerun.

**What the step does.** It links centroids of the same m/z across consecutive scans into ion
traces and keeps only those that look like a peak. Whatever it drops is gone for good; later
steps can only split, align or gap-fill what it keeps.

**Why the baseline values are justified.** Measured on the r1b noise 25 + gap run, on the
standards' quantifiable ions (`[M+H]+` / main adduct), own-cocktail samples, *detected* values
only. The MS1 scan interval is 0.74 s.

| Parameter | Baseline | Justification |
|---|---|---|
| Minimum absolute height | 5e4 | ~½ of the lowest detected C5 apex (1.1e5, p-coumaric acid `[M+H]+`; median 3.0e5). The C5 peaks mzmine *missed* (gap-filled later) are 1e5–4e5 high, also above 5e4; of ~248,000 detected peaks in the run none is below 5e4 and < 1% below 2e5. So this threshold is not what loses weak standards. |
| Minimum intensity for consecutive scans | 1e4 | below the lowest point inside any detected C5 peak (6e4–4.5e5) |
| Minimum consecutive scans | 4 (~3 s) | ~½ of the narrowest detected C5 peak (8 scans; median 21, FWHM ~2.5–6 s) |
| m/z tolerance (scan-to-scan) | 15 ppm / 0.003 Da | ≥ the largest m/z spread within one peak (median 1.4 ppm, 99% 9.1, max 14.6 ppm). Mass accuracy vs theoretical: median 0.9 ppm, max 4.9 ppm. mzmine uses the **larger** of ppm and absolute, so 0.003 Da actually gives 22 ppm at m/z 139 (and 15 ppm above m/z 200). |

The two intensity thresholds are kept as they are (not binding). Note that the local minimum
resolver has its own *Minimum absolute height* (5e4) and *Minimum scans* (4), which also cap
what gets through; the weak C5 standards are probably lost in the resolver (r3).

**r2a: m/z tolerance, 5 / 10 / 15 ppm** (`sweeps/r2a_chrom_mz_ppm/`). The absolute tolerance
is set to 0.0001 Da (0.7 ppm at m/z 139) so the ppm value is the one that applies across the
whole m/z range of the standards (139–527). Expected: too tight splits one compound into
several traces (more features, `within-sample split`, lost scans at the peak edges where m/z
is noisiest); too wide merges nearby ions.

**r2b: minimum consecutive scans, 2 / 4 (baseline) / 6 / 8 (conservative)**
(`sweeps/r2b_chrom_min_scans/`). The resolver's *Minimum scans* is set to the same value in
each run, otherwise it would cap the effect (with 2 in the builder and 4 in the resolver the
result would equal 4). The gap filler's minimum scans stays at 4. Expected: 2 adds short
noise traces (more features); 8 drops narrow / weak peaks (C5 peaks are as short as 8 scans).

**How the runs are scored.** Per run, compare:

1. `run_n_features`: total features (fewer is better at equal recovery).
2. `mzrt_mh_pct_C1`–`C5` / `mzrt_main_pct_C1`–`C5` (detection at the ion's m/z and RT,
   independent of annotation; added after r3, all rounds re-scored), next to the
   annotation-based `mh_pct_det_*` / `main_pct_det_*`, especially C4–C5. The `pct_*` columns
   (area > 0) are reported too but include gap-filled values, which hide differences between
   settings.
3. `split_type` and `n_features` per standard: how often one standard ends up on 2+ features
   (mainly r2a).
4. `pct_other_any` and `_MH_area.csv`: wrong-cocktail values.

Run (from the project root):

```bash
python3 scripts/run_sweep.py sweeps/r2a_chrom_mz_ppm
python3 scripts/run_sweep.py sweeps/r2b_chrom_min_scans
```

**Results r2a (m/z tolerance).** Baseline = r1b noise 25 (15 ppm / 0.003 Da). `det` = detected-only
`[M+H]+` recovery (`mh_pct_det_*`, mean over standards).

| Run | Features | Annotated | det own % | C1 | C2 | C3 | C4 | C5 | main det own % | Other % | `[M+H]+` single feature |
|---|---|---|---|---|---|---|---|---|---|---|---|
| baseline 15 ppm / 0.003 Da | 13,964 | 21 | 52.6 | 62 | 60 | 52 | 49 | 40.5 | 59.0 | 11.1 | 14 |
| 5 ppm | 13,937 | 20 | 53.0 | 63 | 60 | 52 | 49 | 41.8 | 59.6 | 11.2 | 15 |
| 10 ppm | 13,972 | 20 | 52.8 | 63 | 60 | 52 | 49 | 41.1 | 59.5 | 10.9 | 14 |
| 15 ppm | 13,891 | 20 | 52.7 | 63 | 60 | 52 | 49 | 40.7 | 59.5 | 10.9 | 14 |

* **5, 10 and 15 ppm give practically the same result**: feature count within 0.6%, recovery
  within ~1 point at every concentration. This fits the measured m/z spread within one peak
  (median 1.4 ppm): even 5 ppm holds almost every trace together. 5 ppm is marginally best
  (C5 41.8%; abscisic acid and p-coumaric acid `[M+H]+` become a single feature instead of a
  within-sample split).
* The differences from the baseline come from dropping the **absolute tolerance** (0.003 →
  0.0001 Da), not from the ppm value, because they are the same in all three runs:
  L-tryptophan 86 → 98%, and 3-coumaric acid is lost (7% → not annotated; it was only ever
  detected in a few samples, see r1b). `mh_pct_own` (incl. gap-filled) drops 67 → 64% mainly
  because 3-coumaric acid no longer exists to be gap-filled.
* Detection-based (m/z+RT), the baseline is slightly *better*: `[M+H]+` 62.3% vs 61.5–61.8%
  for 5–15 ppm with 0.0001 Da (C3 62.4 vs 60.9), main adduct 78.1 vs 76.8–77.0%. The
  absolute tolerance of 0.003 Da (22 ppm at m/z 139) holds a few more low-m/z traces together.

**Results r2b (minimum consecutive scans, builder and resolver set to the same value).**
Baseline = r1b noise 25 (4 scans). `all` = incl. gap-filled values (`mh_pct_*`).

| Run | Features | Annotated | det own % | C1 | C2 | C3 | C4 | C5 | all own % | main det own % | Other % | `[M+H]+` single feature |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 scans | 13,965 | 21 | 52.6 | 62 | 60 | 52 | 49 | 40.5 | 67.3 | 59.0 | 11.1 | 14 |
| **4 scans (baseline)** | 13,964 | 21 | 52.6 | 62 | 60 | 52 | 49 | 40.5 | 67.3 | 59.0 | 11.1 | 14 |
| 6 scans | 13,656 | 20 | 52.8 | 63 | 60 | 52 | 49 | 41.1 | 63.9 | 59.5 | 10.9 | 14 |
| 8 scans | 12,130 | 20 | 49.5 | 60 | 56 | 48 | 46 | 38.6 | 62.0 | 56.1 | 10.5 | 12 |

* **2 scans = 4 scans**, run for run (one feature difference). There are no 2–3 scan traces
  left to add: noise 25 in mass detection has already removed them, and the standards' peaks
  are ≥ 8 scans wide.
* **6 scans**: 2% fewer features, recovery unchanged (C5 slightly up). The per-standard
  changes are the same as in r2a: L-tryptophan 86 → 98% and 3-coumaric acid lost (it was
  only detected in 7% of its samples).
* **8 scans** (conservative): 13% fewer features; annotation-based recovery drops ~3 points at
  every concentration. Detection-based (m/z+RT) the loss is smaller: `[M+H]+` 62.3 → 61.1%,
  main 78.1 → 76.6%, C5 unchanged (44.1 → 44.3), the loss sits at C3 (62.4 → 58.9). 6 scans:
  61.6% (C3 60.9). So most of the 8-scan drop in the table was annotation.
* Part of the 8-scan drop is an **annotation flip, not lost detection**: dihydroxycoumarin
  falls from 79% to 7% detected, but its main peak (RT 5.73) is still detected in 80 samples.
  The library match moved to its minor peak (RT 5.94, mostly gap-filled). Caffeine went the
  other way (79 → 95%).

**Round 2 summary.**

* **The chromatogram builder is not a strong lever for this data.** The m/z tolerance
  (5–15 ppm) and the minimum scans (2–6) change the feature count by ≤ 2% and recovery by
  ≤ 1 point. The conservative extreme (8 scans) removes 13% of the features for ~1 point of
  detection (C3 −3.5, C5 unchanged; −3 points by annotation).
* **The baseline values hold up:** 15 ppm is wider than needed (5 ppm gives the same
  result), and 4 scans is the lower end of a flat range (2–6).
* **The single-standard changes come from which feature the library match lands on.**
  L-tryptophan, 3-coumaric acid, dihydroxycoumarin and caffeine flip between runs while
  the peaks themselves are still detected. Small differences in per-standard recovery
  between settings should be checked against the feature table before being read as a
  real effect.
* **Weak C5 standards are not lost here.** No setting changes C5 recovery of the weak
  standards: 3-coumaric and gallic acid stay at 0%, and citric acid, salicylic acid, emodin and
  gibberellic acid `[M+H]+` at 5% detected. Next suspect is the resolver (round 3).

**Decision.** Keep the baseline: m/z tolerance 15 ppm / 0.003 Da, minimum consecutive scans 4
(builder and resolver), minimum height 5e4, minimum consecutive-scan intensity 1e4. The
alternatives (5 ppm / 0.0001 Da, 6 scans) were only marginally different and were tested
separately, not together; by detection the baseline m/z tolerance is slightly better. 8 scans
is cheaper than the annotation numbers suggested (−13% features for ~1 point of detection,
mostly at C3) and remains an option if fewer features becomes the priority. `config/base_template_gap.mzbatch` already
holds these values (MS1 noise 25 + gap filling), so it is the starting point for round 3.

## Round 3: Local minimum feature resolver

**Starting point.** `config/base_template_gap.mzbatch` (MS1 noise 25 + gap filling, round 2
baseline kept). As in round 2, one parameter is swept at a time; the baseline value is
included in each sweep (that batch is identical to the template, i.e. to r1b `ms1nf25`).

**What the step does.** It splits each ion trace from the chromatogram builder into separate
peaks at local minima, then removes peaks that are too flat, too small or too short.

**Current values.**

| Parameter | Baseline | Meaning |
|---|---|---|
| Min ratio of peak top/edge | 2.5 | the apex must be ≥ this × the intensity at the peak's edges |
| Chromatographic threshold | 0.9 | only the top 10% most intense points of a trace are considered for peaks |
| Minimum search range RT | 0.2 min | a local minimum must be the lowest point within this RT range to split two peaks |
| Minimum absolute height | 5e4 | same as the chromatogram builder |
| Minimum scans | 4 | same as the chromatogram builder (tested in r2b) |
| Minimum relative height | 0 (off) | |
| Peak duration range | 0–1.51 min | longer peaks are removed |

**Where the weak C5 peaks are lost.** Measured on the r1b noise 25 + gap run, standard ions,
own-cocktail samples. Top/edge = apex height / lowest intensity within the peak
(`height / intensity_range:min`; for gap-filled values the edge is the integration window,
so approximate).

| | Detected peaks | Missed C5 peaks (gap-filled) |
|---|---|---|
| top/edge, minimum | **2.58** | 1.06 |
| top/edge, median | 208 (C5: 39) | 3.75 |
| share with top/edge < 2.5 | 0% | **38%** |

* The lowest detected top/edge (2.58) sits just above the 2.5 cut, so the cut is binding.
* The missed C5 peaks of the weak standards are at or below it (median): p-coumaric acid 1.4,
  gallic acid 1.8, 3-coumaric acid 2.0, abscisic acid 2.5. These are low, flat peaks.
* The other 62% of missed peaks are sharp (dihydroxycoumarin 66, lariciresinol 33,
  raffinose 14). They are not removed by the top/edge cut; in those samples the peak sits on a
  neighbouring feature row (e.g. dihydroxycoumarin has two `[M+H]+` rows 0.21 min apart), which
  is a splitting / alignment question.
* Minimum absolute height is not binding (all missed peaks ≥ 1e5) and is not swept.
* **Peak duration (not swept, to keep in mind):** 66 of 1,485 detected standard peaks (4%)
  are ≥ 1.4 min long, close to the 1.51 min limit. All are at C1–C3 (piperine,
  7-methoxycoumarin, caffeine, L-tryptophan, nerolidol, formononetin): broad peaks at high
  concentration. If the top of the response curves is missing points, raise the maximum.

**r3a: min ratio of peak top/edge, 1.5 / 2 / 2.5 (baseline) / 3**
(`sweeps/r3a_res_top_edge/`). Main suspect for the weak C5 standards. Expected: lower values
recover flat, weak peaks (p- and 3-coumaric acid, gallic acid, abscisic acid at C5) but also
let through flat noise humps (more features, more wrong-cocktail values).

**r3b: chromatographic threshold, 0.5 / 0.7 / 0.8 / 0.9 (baseline)**
(`sweeps/r3b_res_chrom_thresh/`). With 0.9, a weak peak on a trace that also carries larger
peaks may fall outside the top 10% of points and never be considered. Expected: lower values
recover more weak peaks and add noise features.

**r3c: minimum search range RT, 0.05 / 0.1 / 0.2 (baseline) / 0.3 min**
(`sweeps/r3c_res_search_range/`). Controls splitting. Peaks are ~0.5 min long (median; FWHM
~5 s). Expected: smaller values split more (more features, more `within-sample split`);
larger values merge neighbouring peaks. At 0.3 min, p-coumaric acid (5.80) and 3-coumaric
acid (6.08), which are 0.28 min apart, may merge into one feature; the two dihydroxycoumarin
rows (0.21 min apart) are the case to watch.

**How the runs are scored.** As in round 2: `run_n_features`, detected-only recovery
(`mh_pct_det_C1`–`C5`, `main_pct_det_*`, especially C5), `split_type` / `n_features` per
standard, `pct_other_any`. For r3a / r3b, also check whether the extra features are noise
with the own vs other cocktail area ratio (`_MH_area.csv`, see r1b). Before reading a
per-standard change as real, check the feature table: in round 2 several jumps were the
library match moving to a different feature.

Run (from the project root):

```bash
python3 scripts/run_sweep.py sweeps/r3a_res_top_edge
python3 scripts/run_sweep.py sweeps/r3b_res_chrom_thresh
python3 scripts/run_sweep.py sweeps/r3c_res_search_range
```

**Results.** The baseline batch of each sweep (2.5 / 0.9 / 0.2) reproduces r1b `ms1nf25`
exactly. `det` = detected-only `[M+H]+` recovery (`mh_pct_det_*`, mean over standards);
`main det` = same for the main adduct; own/other = median ratio of own- to wrong-cocktail
`[M+H]+` area (as in r1b; higher = wrong-cocktail values further below the real signal).

| Run | Features | det own % | C1 | C2 | C3 | C4 | C5 | main det own % | main det C5 % | Other % | within-sample splits | own/other |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **baseline** (2.5 / 0.9 / 0.2) | 13,964 | 52.6 | 62 | 60 | 52 | 49 | 40.5 | 59.0 | 49.1 | 11.1 | 4 | 586× |
| top/edge 1.5 | 35,915 | **58.2** | 66 | 64 | 60 | 55 | **47.5** | 62.8 | **53.9** | 11.1 | 3 | 507× |
| top/edge 2 | 17,998 | 55.1 | 65 | 61 | 55 | 50 | 43.9 | 61.2 | 52.5 | 10.9 | 3 | 591× |
| top/edge 3 | 11,553 | 51.5 | 63 | 57 | 49 | 49 | 39.8 | 58.1 | 48.2 | 10.6 | 2 | 613× |
| chrom. threshold 0.5 | 14,830 | 38.1 | 41 | 41 | 36 | 39 | 34.3 | 45.0 | 43.0 | 8.1 | 2 | 357× |
| chrom. threshold 0.7 | 14,554 | 38.3 | 41 | 41 | 36 | 40 | 34.8 | 45.1 | 43.4 | 8.0 | 3 | 355× |
| chrom. threshold 0.8 | 14,338 | 39.2 | 41 | 42 | 37 | 41 | 34.8 | 45.7 | 43.4 | 9.4 | 3 | 401× |
| search range 0.05 | 14,143 | **56.5** | **71** | **68** | 55 | 49 | 40.7 | **70.0** | **55.5** | 12.5 | 7 | 420× |
| search range 0.1 | 14,047 | 56.0 | 68 | 67 | 55 | 50 | 40.7 | 64.9 | 53.0 | 10.2 | 6 | 571× |
| search range 0.3 | 13,962 | 51.0 | 60 | 56 | 50 | 48 | 40.5 | 58.6 | 49.8 | 11.5 | 3 | 715× |

**r3a, top/edge ratio: the lever for weak, low-concentration peaks** (as predicted).

* Lowering it recovers flat peaks at the low end. C5 `[M+H]+` detected (2.5 → 2 → 1.5):
  p-coumaric acid 30 → 35 → 65%, abscisic acid 55 → 70 → 95%, caffeine 65 → 95 → 95%,
  dihydroxycoumarin 60 → 85 → 90%, methionine 80 → 85 → 100%. Main adducts improve too
  (salicylic acid 39 → 44 → 59%, raffinose 88 → 94 → 98%, emodin 55 → 59 → 65%).
* The cost is features: **2: +29% (17,998); 1.5: ×2.6 (35,915)**. For the standards the
  wrong-cocktail values do not increase (11%, own/other ratio unchanged), but the ~22,000
  extra features at 1.5 cannot be judged from the standards; most are probably low, flat humps.
* Detection-based (m/z+RT) the gain is smaller but real: `[M+H]+` 62.3 → 64.3 (2) → 67.2%
  (1.5), C3 +4.5 / +9.6, C5 +2.3 / +6.1; main adduct 78.1 → 80.5 → 82.4%. Other-cocktail
  detections rise with it (4.4 → 5.4 → 7.6%).
* 3 removes 17% of the features for a ~1 point loss (by detection −2.1, C3 −4.7), and
  3-coumaric acid disappears.
* Not recovered at any value: 3-coumaric acid and gallic acid `[M+H]+` (C5 0–5%), citric,
  salicylic and gibberellic acid `[M+H]+`, emodin at C5 (5%).

**r3b, chromatographic threshold: lowering it is clearly worse; keep 0.9.**

* 0.5–0.8 lose ~14 points of detected recovery, mostly at high concentration (C1 62 → 41%),
  for 3–6% more features.
* Two different effects: (1) annotation loss: caffeine's peak is still detected (83 samples at
  0.5 vs 81 at 0.9) but no longer gets the library match (0%); (2) real changes in the peaks:
  phenylalanine detected in 48 instead of 97 samples, L-tryptophan main 86 → 44%,
  7-methoxycoumarin 83 → 53%, and the dihydroxycoumarin peak at 5.76 min is replaced by
  features at other RTs. With a lower threshold more of each trace is kept, so peaks get wider
  and are cut differently (detected peaks ≥ 1.4 min: 606 at 0.9 → 1,019 at 0.5, near the
  1.51 min duration limit).
* The lower "other %" at 0.5–0.8 is not an improvement: those standards are simply no
  longer annotated.
* Detection-based (m/z+RT) the loss is confirmed, though smaller: `[M+H]+` 62.3 → 52.8%,
  C1 78.5 → 58.3%, main adduct 78.1 → 68.2%; C5 unchanged (44.1 → 43.9).

**r3c, search range: smaller splits better, especially the coumaric acids; 0.3 merges them.**

* 0.1 and 0.05 raise annotation-based recovery at C1–C2 by 6–9 points and the main adduct by
  6–11 points, without many more features (+1%). By detection (m/z+RT) the gain is about a
  third of that: `[M+H]+` 62.3 → 64.5 / 65.1%, C1 78.5 → 81.3 / 82.1, main 78.1 → 81.5 /
  82.1%. Much of the annotation gain is ions that were already detected but only got annotated
  once split off (e.g. p-coumaric acid `[M-H2O+H]+`, detected in 88% at baseline). The biggest gains are the in-source fragments of
  the coumaric acids, which overlap in RT: p-coumaric acid main adduct (`[M-H2O+H]+`) 0 →
  94–96%, 3-coumaric acid main adduct 0 → 69% (at 0.05 only). Also piperine main 80 → 92–97%,
  7-methoxycoumarin 83 → 98–100%.
* At 0.05 the cost shows: within-sample splits 4 → 7, wrong-cocktail values 11.1 → 12.5%
  (own/other 586× → 420×), nerolidol `[M+H]+` shows up in the other cocktail, and abscisic acid
  C5 drops 55 → 25%. **0.1 has most of the gain without these** (other 10.2%, own/other 571×,
  6 splits).
* **0.3 merges p- and 3-coumaric acid** (0.28 min apart) as predicted: 3-coumaric acid
  `[M+H]+` is no longer detected and p-coumaric acid becomes a single feature.
* C5 is unchanged by the search range: splitting matters for the strong, overlapping peaks,
  the top/edge ratio for the weak ones.
* To check: at 0.05 / 0.1 a second 3-coumaric acid `[M+H]+` feature appears at 6.27 min,
  later than its expected RT (6.08).

**Oversplitting check.** Standard ions (m/z ±5 ppm, RT ±0.3 min) with 2+ features: baseline
13, top/edge 2: 14, top/edge 1.5: 19, search range 0.1: 20 (part of it correctly separated
isomers). Ions with 2+ features *annotated* as that ion do not increase (4 / 4 / 1 / 5). Across
the run, features with a same-m/z feature within 0.3 min: 16% baseline, 19% top/edge 2, 36%
top/edge 1.5. The features added by a lower top/edge are mostly sporadic (top/edge 2: 55%
detected in a single sample, 3× lower than the rest, 41% with MS2); those added by search range
0.1 are few (404) but tall re-cuts of existing peaks (383 at the same m/z within 1 min).

**Re-scored with the annotation-independent check** (`summary.csv`, mean over standards,
detected only; `annot` = on an annotated row, `mzrt` = m/z + RT on any row):

| Run | Features | annot `[M+H]+` | mzrt `[M+H]+` | annot `[M+H]+` C5 | mzrt `[M+H]+` C5 | annot main | mzrt main | annot main C1 | mzrt main C1 |
|---|---|---|---|---|---|---|---|---|---|
| baseline | 13,964 | 52.6 | 62.3 | 40.5 | 44.1 | 59.0 | 78.1 | 64.6 | 86.1 |
| top/edge 2 | 17,998 | 55.1 | 64.3 | 43.9 | 46.4 | 61.2 | 80.5 | 67.3 | 87.4 |
| top/edge 1.5 | 35,915 | 58.2 | 67.2 | 47.5 | 50.2 | 62.8 | 82.4 | 66.7 | 87.1 |
| chrom. threshold 0.5 | 14,830 | 38.1 | 52.8 | 34.3 | 43.9 | 45.0 | 68.2 | 43.0 | 65.3 |
| search range 0.1 | 14,047 | 56.0 | 64.5 | 40.7 | 44.5 | 64.9 | 81.5 | 71.2 | 89.7 |
| search range 0.05 | 14,143 | 56.5 | 65.1 | 40.7 | 44.8 | 70.0 | 82.1 | 77.3 | 91.0 |

* **Part of the round 3 "gains" was annotation, not detection.** Search range 0.1 raised the
  annotated main adduct by 6 points (59 → 65) but the m/z+RT main adduct by only 3
  (78 → 81.5): e.g. p-coumaric acid `[M-H2O+H]+` was already detected in 88% of its samples at
  baseline, it just was never annotated. Top/edge 2 adds ~2 points by m/z+RT (C5 +2.3),
  somewhat less than its annotation-based gain.
* The chromatographic-threshold loss is also partly annotation (C5 by m/z+RT unchanged), but the
  loss at C1 is real (main adduct 86 → 65% by m/z+RT).

**Round 3 summary: how each parameter moves the result.** Detection-based (m/z+RT,
`[M+H]+`, mean % of own-cocktail samples; baseline 62.3%, C1 78.5, C3 62.4, C5 44.1;
13,964 features; 4.4% detected in the other cocktail).

* **Min ratio of peak top/edge** decides how *flat* a peak may be. It acts at the **low
  end** of the curves.
  * Lower (2 → 1.5) accepts flatter, weaker peaks: detection 64.3 → 67.2%, C3 66.9 → 72.0,
    C5 46.4 → 50.2. But features grow fast (+29% → ×2.6), mostly sporadic ones found in a
    single sample; other-cocktail detections 5.4 → 7.6%; more peaks with a same-m/z
    neighbour within 0.3 min (16 → 19 → 36%).
  * Higher (3) is stricter: −17% features, detection 60.2% (C3 −4.7), 3-coumaric acid lost.
* **Chromatographic threshold** decides how much of each ion trace is considered (0.9 = only
  the top 10% most intense points). It acts at the **high end**.
  * Lower (0.8 / 0.7 / 0.5, all about the same) keeps more of each trace, so peaks become
    wider and are cut differently: detection drops to ~53% (C1 78.5 → 58), C5 unchanged,
    +3–6% features. Values above 0.9 were not tested.
* **Minimum search range RT** decides how close two local minima may be and still split a
  trace into two peaks. It acts on **co-eluting / overlapping peaks** (mostly C1–C2).
  * Lower (0.1 / 0.05) splits more: separates neighbouring peaks such as the coumaric acid
    isomers, but also cuts single peaks into pieces. Detection 64.5 / 65.1% (C1 +3–4,
    C5 unchanged), features +0.6 / +1.3%, within-sample splits 4 → 6 → 7, standard ions on
    2+ features 13 → 20.
  * Higher (0.3) merges neighbours: p- and 3-coumaric acid (0.28 min apart) become one
    feature and 3-coumaric acid is lost; detection 60.8%.

**Final decision.** Keep the template values: **min ratio of peak top/edge 2.5,
chromatographic threshold 0.9, minimum search range 0.2 min**. None of the alternatives gives
a clear detection gain without a cost: lowering top/edge brings in mostly noise features (the
weak low-concentration peaks are left to gap filling instead), lowering the chromatographic
threshold loses peaks, and a smaller search range gains a little at C1–C2 only while splitting
more real peaks. A minimum-samples (rows) filter is deliberately **not** used: the same
settings go on real samples, where a compound present in only a few samples can be real.
`config/base_template_gap.mzbatch` is unchanged and is the starting point for round 4.

## Round 4: Retention time correction

**Order.** Rounds follow the batch. "Retention time correction on scans" runs after the
resolver / isotope steps and **before** the Join aligner, so alignment works on corrected RTs.

**Default.** The default is **no RT correction**; the step had been added to the template
(with all S1 samples as references). So "off" is the default here, and the question is whether
switching it on is worth it.

**What the step does.** It looks for reference peaks ("standards" in mzmine) that occur in
**all** reference samples (here: sample type `standard_cocktail_1`, the 100 S1 injections),
within 1 min RT and above the minimum standard intensity (1e6). From their RT shifts it builds
a multi-linear correction per reference sample; other samples are corrected from the reference
runs before and after them by run date. Only this one method ships with mzmine 4.10.

**Why it matters here.**

* In the baseline run it found **only 6 reference peaks, all between 7.2 and 11.8 min** (mzmine
  log). Everything eluting before 7.2 min is corrected by extrapolation. At MS1 noise 50 it
  found only 2.
* The early standards are the ones with the widest RT spread and row splits: L-tryptophan
  (2.9 min, RT SD 0.20 min across samples), caffeine (5.25 min, split over two rows 0.11 min
  apart, 83% of samples on the main row), dihydroxycoumarin (5.9 min, 67%). Late standards
  (piperine, formononetin, emodin, nerolidol) have RT SD ≤ 0.04 min and 100% on one row.

**Why so few reference peaks: the reference set, not the intensity.** A reference peak must
be in *every* reference sample. The template uses all 100 S1 injections, C1 to C5, so a peak
must also be present in the dilute C5 samples and across two years. Checked on a diagnostic
run without blank subtraction (`sweeps/diag_no_blanksub/`, so background ions stay in the
table), counting aligned rows detected in every sample of a set with height ≥ 1e6:

| Reference set | Injections | Candidates | Largest RT gap without a candidate |
|---|---|---|---|
| S1 C1 | 19 | **233** | 3.1 min |
| S1 C1 + C2 | 39 | 95 | 3.6 min |
| S1 C1–C3 | 60 | 42 | 3.6 min |
| S1 C1–C5 (template) | 100 | 10 | 6.1 min (all between 6.6 and 11.8 min) |
| S2 C1 | 19 | **204** | 3.2 min |
| S2 C1 + C2 | 40 | 105 | 3.8 min |
| S2 C1–C3 | 60 | 14 | 8.3 min |
| S1 C1 + S2 C1 | 38 | 17 | (8–14 min only; the cocktails share few peaks) |

* Lowering the intensity threshold does not help: the all-S1 set has the same 10–12
  candidates from 1e4 to 3e5.
* Background ions do not rescue it either: of 368 features detected in ≥ 4 of the 5 blanks,
  10 are detected in all 100 S1 samples (14 after merging rows at the same m/z within
  0.5 min). The background changed over time: background features are detected in a median 71%
  of the 2025 S1 samples but 24% of the 2026 ones, and all 5 blanks were run Apr–Aug 2025.
* The references must come from **one cocktail**: S1 and S2 contain different standards, so
  a combined set keeps only shared (background) peaks.
* **C1 only** gives the most candidates for both cocktails, and the best RT coverage (one gap,
  ~1.2–4.3 min, where nothing is in every injection; L-tryptophan at 2.9 min is interpolated
  there). Adding C2 halves the candidates and does not narrow the gap; it would add reference
  runs over time (35 vs 19 dates), but C1 is already injected in nearly every series.

**Sweep r4** (`sweeps/r4_rtcorr/`, 3 runs), compared with the r1b noise 25 baseline (= on,
all S1 C1–C5 as references, the template):

* **off**: the step is removed from the batch.
* **on, S1 C1 references**: metadata copy `config/All_Semiquant_20261027_refS1C1.csv` in which
  the 21 S1 C1 rows have `mzmine_sample_type = QC` (all else identical); reference samples =
  `qc`. mzmine selects reference samples by sample type, hence the copy.
* **on, S2 C1 references**: the same with S2 C1 (`..._refS2C1.csv`).

All other samples are corrected from the reference runs before and after them by run date.
Check each log for "Found N good standards" (expected ~200 instead of 6). Not swept: minimum
standard intensity (does not change the number of references), RT tolerance (1 min; 99% of
identity-confirmed peaks are within 0.43 min of their expected RT), m/z tolerance,
interpolation bandwidth (only worth testing once the reference set is chosen).

**How the runs are scored.** As before (`run_n_features`, detection-based recovery
`mzrt_*_pct_*`, annotation alongside), plus three columns added for this round:

* `rtcorr_n_standards`, `rtcorr_rt_min` / `rtcorr_rt_max` (run level, from the mzmine log):
  number and RT range of the reference peaks used. In `summary.csv`: `rtcorr_rt_range`.
* `mzrt_*_rt_sd`: RT standard deviation of the ion across its own samples (min). Better RT
  correction → smaller spread, especially for the early standards.
* `mzrt_*_pct_main_row`: % of the samples where the ion is found that sit on a single feature
  row. Better correction → fewer rows per standard (fewer alignment splits).

Run (from the project root):

```bash
python3 scripts/run_sweep.py sweeps/r4_rtcorr
```

**Results.** RT correction found 162 reference peaks with S1 C1 (0.67–14.5 min) and 185 with
S2 C1 (0.87–14.5 min), vs 6 with the template references. Mean over standards; detection =
m/z+RT (`mzrt_*`); RT SD = spread of the main adduct's RT across its own samples; "on one row" =
% of the samples where it is found that sit on a single feature row.

| Run | Features | `[M+H]+` detected % | C1 | C3 | C5 | main detected % | RT SD (min) | on one row % | `[M+H]+` single feature |
|---|---|---|---|---|---|---|---|---|---|
| on, all S1 (as in the template until r4; r1b baseline) | 13,964 | 62.3 | 78.6 | 62.4 | 44.1 | 78.1 | 0.07 | 92.6 | 14 |
| **off (default)** | 14,213 | 62.2 | 77.8 | 62.4 | 44.3 | 78.1 | **0.06** | **98.6** | **17** |
| on, S1 C1 references | 14,076 | 61.6 | 77.6 | 61.1 | 44.6 | 78.0 | 0.08 | 94.1 | 14 |
| on, S2 C1 references | 14,219 | 61.4 | 78.0 | 60.2 | 44.1 | 77.2 | 0.10 | 94.6 | 16 |

* **Detection does not depend on RT correction** (62.2–62.3% `[M+H]+`, 78% main in all runs
  but S2 C1).
* **Alignment is best without it.** Off puts 98.6% of each standard's samples on one feature
  row (template 92.6%), and the row splits seen so far disappear: caffeine 83 → 100%,
  dihydroxycoumarin 67 → 100%, lariciresinol 63 → 100%, gibberellic acid 70 → 100%. These
  splits were caused by the template correction (6 references, all after 7.2 min, so the early
  part of the run was extrapolated).
* **More references do not fix it; they make the early RTs worse.** With C1 references the
  RT spread of the early standards grows (raffinose 0.02 → 0.07, methionine 0.02 → 0.07–0.08,
  citric acid 0.10 → 0.14–0.15 min) and caffeine splits again with S1 C1 (54% on one row).
  Likely cause: correcting C2–C5 and the other cocktail from C1, where peaks are large and
  their apex RT differs from that at low concentration. Only the late standards gain a little
  (piperine, emodin, nerolidol 0.06 → 0.03–0.04 min), and they are already well aligned off.
* Without correction the RT spread is small anyway (mean 0.06 min, L-tryptophan the widest at
  0.20 min), well inside the Join aligner's 0.5 min tolerance.
* Annotation-based recovery is lower with off (`[M+H]+` 52.6 → 49.5%) while detection is the same;
  per the decision rule, annotation is revisited separately.

**RT across the whole run without correction** (`scripts/plot_rt_shift.R`, run `off`): per
standard, the RT of its main adduct in every own-cocktail injection (detected peak at its m/z
closest to the expected RT), as deviation from the standard's median RT. Files:
`sweeps/r4_rtcorr/results/r4_rtcorr_off_rt_shift.png`, `_rt_shift.csv` (per sample),
`_rt_shift_summary.csv` (per standard).

![RT shift per standard across the run, RT correction off](../sweeps/r4_rtcorr/results/r4_rtcorr_off_rt_shift.png)

| Standard (main adduct) | Median RT | Range (min–max) | SD | 95% of peaks within ± |
|---|---|---|---|---|
| Raffinose | 0.68 | 0.65–0.75 | 0.016 | 0.02 |
| Methionine | 0.73 | 0.70–0.80 | 0.015 | 0.03 |
| Citric acid | 0.88 | 0.71–1.05 | 0.095 | 0.16 |
| Gallic acid | 1.15 | 1.06–1.62 | 0.087 | 0.08 |
| Phenylalanine | 1.64 | 1.54–1.83 | 0.073 | 0.15 |
| **L-Tryptophan** | 2.84 | 2.66–3.40 | **0.202** | **0.46** |
| Caffeine | 5.23 | 5.13–5.33 | 0.042 | 0.08 |
| p-Coumaric acid | 5.81 | 5.72–5.90 | 0.034 | 0.07 |
| Dihydroxycoumarin | 5.91 | 5.76–6.03 | 0.045 | 0.08 |
| 3-Coumaric acid | 6.04 | 6.00–6.11 | 0.029 | 0.07 |
| Gibberellic acid | 6.33 | 6.30–6.51 | 0.028 | 0.05 |
| Indole-3-acetic acid | 6.59 | 6.53–7.06 | 0.057 | 0.07 |
| Salicylic acid | 6.73 | 6.66–7.16 | 0.109 | 0.24 |
| Lariciresinol | 7.03 | 6.98–7.16 | 0.024 | 0.03 |
| Rosmarinic acid | 7.04 | 6.89–7.49 | 0.073 | 0.06 |
| 7-Methoxycoumarin | 7.23 | 7.17–7.63 | 0.052 | 0.04 |
| Abscisic acid | 7.59 | 7.56–8.02 | 0.057 | 0.06 |
| Formononetin | 8.73 | 8.59–9.01 | 0.044 | 0.10 |
| Piperine | 9.52 | 9.30–9.83 | 0.064 | 0.16 |
| Emodin | 10.52 | 10.34–10.72 | 0.056 | 0.13 |
| Nerolidol | 11.17 | 10.98–11.40 | 0.059 | 0.14 |

* **The RTs are stable without correction.** Of 1,717 peaks, 92% are within ±0.1 min of their
  standard's median, 97% within ±0.2, 98.5% within ±0.3 and 99.8% within ±0.5 min. There is
  no gradual drift over the two years.
* **What does move is batch-wise, not a trend:**
  * **L-tryptophan** jumps between series: about +0.3 min (Apr–Aug 2025), ~0 (Nov 2025 – Aug
    2026), +0.4 to +0.55 min (Sep–Oct 2026). It is the only standard beyond ±0.3 min in
    several series. Phenylalanine and citric acid (also early, polar) shift in steps of ~0.15 min.
  * **One series, I14 (5–6 Feb 2026)**, is shifted +0.2 to +0.47 min for many standards at
    once (S1_C2, S2_C1, S2_C2 injections): an off series, not drift.
* Concentration does not drive the shift (the colours are mixed in every panel).

**What this means for alignment (round 5).** The Join aligner's RT tolerance (0.5 min) covers
99.8% of the standards' peaks; without L-tryptophan, 98.9% are within ±0.2 and 99.4% within
±0.3 min. A tighter tolerance (0.2–0.3 min) would keep almost every standard on one row and
reduce the chance of merging neighbouring compounds, at the cost of splitting L-tryptophan and
series I14. That is the main trade-off to test in round 5.

**Decision.** **RT correction off** (the default). Same detection as with correction, better
alignment (one row per standard: 92.6 → 98.6%), fewer split standards, ~250 more features
(+1.8%), and the RTs are stable enough without it. More references (C1 of one cocktail) did
not help and made the early RTs noisier. The step is removed from
`config/base_template_gap.mzbatch` (previous version: `config/base_template_gap.pre_r4.mzbatch.bak`).
For real-sample batches with regular pooled QC injections, RT correction could be revisited
with the QCs as references.

## Round 5: Alignment

**Starting point.** `config/base_template_gap.mzbatch` after round 4 (no RT correction).

**What the step does.** It joins each sample's peaks into one feature row across all samples.
The **Join aligner** (template) does not correct RTs: it joins peaks within an m/z tolerance
(0.0015 Da / 5 ppm) and a fixed **RT tolerance (0.5 min)**, scoring candidates with weights
m/z 3 : RT 1. A peak from one sample never goes into a row that already has a peak from that
sample, so co-occurring isomers (p- / 3-coumaric acid, 0.27 min apart) stay separate.

**What is swept, from the round 4 RT data.** Without correction, 97% of standard peaks are
within ±0.2 min of their standard's median RT, 98.5% within ±0.3 and 99.8% within ±0.5 min; what
moves is L-tryptophan (batch-wise, up to +0.55 min) and one off series (I14, +0.2 to +0.47 min).

![RT shift per standard across the run, RT correction off; shaded band = Join RT tolerance ±0.5 min](../sweeps/r4_rtcorr/results/r4_rtcorr_off_rt_shift.png)

Per standard: RT of the main ion in every own-cocktail injection, minus that standard's median
RT, against acquisition date. Shaded band = the template Join RT tolerance (±0.5 min).

* **Join aligner RT tolerance: 0.2 / 0.3 / 0.5 (template) / 0.75 min.** Tighter: fewer
  different compounds joined at the same m/z, but L-tryptophan and series I14 may split off
  into extra rows. Wider: tests whether L-tryptophan comes together on one row.
* **RANSAC aligner** (one run, replacing the Join aligner). For each sample it collects
  candidate peak pairs with the aligned list (same m/z, RT within a wide tolerance), fits a
  curve of "RT in this sample vs RT in the aligned list" (non-linear), ignoring wrong pairs
  (RANSAC: fit on random subsets, keep the curve most pairs agree with), and then joins peaks on
  the corrected RTs with a tight tolerance. It corrects each sample separately from *all* its
  matching peaks, so it could fix a shifted series like I14 without needing peaks present in
  every sample. Also tested: **whether it runs in reasonable time with 205 samples**, since the
  real data sets will be larger. mzmine 4.10 has no defaults for its settings; chosen from the
  round 4 RT data (step: `config/ransac_aligner_step.xml`):

  | Setting | Value | Basis |
  |---|---|---|
  | RT tolerance (pairs for the model) | 1.0 min | wider than the largest observed shift (0.56 min) |
  | RT tolerance after correction | 0.3 min | 98.5% of peaks are within ±0.3 min even uncorrected |
  | Threshold value (a pair fits the model) | 0.1 min | typical RT SD of a standard is ~0.06 min |
  | Minimum number of points | 50% (written as `0.5` in the XML; mzmine stores it as a fraction) | half of the pairs must support the model (a choice) |
  | RANSAC iterations | 0 (automatic) | as described in mzmine |
  | Linear model | false (non-linear) | as in the mzmine config |
  | m/z tolerance | 0.0015 Da / 5 ppm | same as the Join aligner |

* Not swept: Join m/z tolerance (mass error vs theoretical ≤ 4.9 ppm, median 0.9), m/z : RT
  weights (only matter when several candidates fall inside both tolerances; no sign of wrong
  joins).

**How the runs are scored.** Detection (`mzrt_*`), features, `mzrt_*_pct_main_row` (samples on
one row), `mzrt_*_rt_sd`, number of rows per standard ion (`mzrt_*_n_rows`), wrong-cocktail
detections (`mzrt_*_pct_other`, would rise if different compounds were joined), annotation
alongside, and `scripts/plot_rt_shift.R` on the chosen setting. New run-level columns, from the
mzmine log: `align_seconds` (aligner step), `gapfill_seconds` (Feature finder), `batch_minutes`.

**Run time to check.** The round 4 `off` run took 24.7 min instead of ~1.5 min: Join aligner
308 s (vs ~2 s in other runs), gap filling 963 s (vs ~12 s), and the early steps were 3–4× slower
too, which points to the machine being busy or short of memory during that run rather than
to RT correction. `r5_alignment_join0p5` is the same batch, so it is a replicate.

Run (from the project root):

```bash
python3 scripts/run_sweep.py sweeps/r5_alignment
```

**RANSAC result: dropped.** The run (`r5_alignment_ransac`) was stopped during gap filling.
These are the reasons:

* **It did not align.** The output had 277,597 rows, the same as the total number of features
  going in from the 205 samples, so every feature stayed on its own row. Join turns the same
  input into about 9,000 rows. Our settings are probably wrong somewhere (mzmine 4.10 has no
  defaults to start from, and the model's fit settings may be too strict), but we did not tune
  them, because of the next two points.
* **It does not scale.** The RANSAC step took 685 s, compared with about 1 s for Join on the same
  input. RANSAC fits a separate RT model for each sample against the aligned list, so its run
  time grows with the number of samples, which will be several times larger in the real data
  sets. Because nothing was joined, the next steps slowed too: blank subtraction kept about
  208,000 rows, and gap filling was about 15% done after 35 min (about 12 s with Join).
* **It isn't needed here.** Its job is to correct RT drift before joining, but our drift is
  small. Without correction, 97% of standard peaks are within ±0.2 min of their median RT and
  99.8% are within ±0.5 min, which a fixed Join RT tolerance already covers (RT-shift plot at
  the top of this round). The exceptions, L-tryptophan and series I14, are what the Join tolerance sweep
  checks.

**Results (Join RT tolerance).** From `sweeps/r5_alignment/results/summary.csv` and the
per-run tables.

| Join RT tolerance (min) | 0.2 | 0.3 | **0.5 (template)** | 0.75 |
|---|---|---|---|---|
| Features | 17,395 | 15,794 | 14,213 | 13,525 |
| Main ion detected (m/z+RT), own cocktail | 78.0% | 78.0% | 78.0% | 78.0% |
| Main ion detected, C5 | 65.9% | 65.9% | 65.9% | 65.9% |
| Detected samples on one row (main ion) | 93.4% | 97.1% | 98.5% | 98.8% |
| Detected in the wrong cocktail (main ion) | 6.1% | 6.1% | 6.1% | 6.1% |
| Standards recovered by annotation | 19 | 19 | 20 | 20 |
| Batch run time | 1.6 min | 1.5 min | 1.4 min | 1.4 min |

How the per-standard numbers are measured (main ion, own-cocktail samples): a sample counts as
*found* if any row has a DETECTED peak within 10 ppm of the theoretical m/z and ±0.5 min of
the expected RT. *On one row* = the share of found samples on the single row that holds most of
them. The 0.5 min window can also catch a different peak at the same m/z, so the extra rows
listed per standard (`mzrt_main_rows`, `n_rows`) are not all splits.

* **Detection does not change.** Alignment only groups the peaks the earlier steps found,
  so every tolerance finds the same peaks. What changes is how they are grouped into rows.
* **Tighter tolerances split standards.** At 0.2 min: L-tryptophan 62% on one row, citric
  acid 71%, salicylic acid 89%. At 0.3 min, L-tryptophan (69%) and salicylic acid (87%) are
  still split. The extra features at 0.2–0.3 min are mostly split rows, not new compounds.
* **Still not on one row at 0.5 min** (samples found off the main row):

  | Standard | Off the main row | Where they are | At 0.75 min |
  |---|---|---|---|
  | L-tryptophan | 6 of 90 | row at 3.34 min (main 2.92): the batch-shifted samples | merged (90 of 90) |
  | 3-coumaric acid | 6 of 31 | 4 in an unknown m/z 147 row at 6.38 min, 2 in p-coumaric's row | worse, see below |
  | Raffinose | 2 of 88 | row at 0.87 min (main 0.68) | unchanged |
  | Rosmarinic acid | 2 of 78 | row at 6.90 min (main 7.05), a separate peak in 12 samples | unchanged |
  | 7-Methoxycoumarin | 1 of 83 | row at 7.47 min | merged |

  Every other standard has all its found samples on one row at 0.5 min. At 0.75 min,
  lariciresinol has 2 of 100 off its main row (it is 100% at 0.5).
* **0.75 min joins 3-coumaric acid with a different compound.** At 0.5 min its main ion
  `[M-H2O+H]+` has its own row (6.03 min, 25 samples), and an unannotated compound at the same
  m/z elutes at 6.38 min (83 samples). At 0.75 min the two are merged into one row (row RT 6.21
  min): 25 peaks at 6.0–6.1 min (3-coumaric acid) and 29 at 6.3–6.4 min (the other compound).
  The two are 0.35 min apart, so they can join only once the tolerance exceeds that gap. The RT
  plot can't show this: it plots each standard's own peaks, not the other compounds at the same
  m/z.
* **p- and 3-coumaric acid (isomers, 5.80 and 6.03 min) stay as two rows at every tolerance**,
  each annotated as its own compound (`[M+H]+`: 0.87 and 0.84), with no cross-annotation. A Join
  row takes at most one peak per sample, so co-occurring isomers don't merge; only a 3-coumaric
  peak in a sample where p-coumaric's row is empty can land there (1 sample at 0.2 min, 2 at
  0.5).
* **3-coumaric acid is detected in only ~31% of its samples** at every tolerance: a detection
  problem, not an alignment one.
* **Annotation differences** (caffeine is annotated only at ≥ 0.5 min) come from the
  annotation step matching on the row's RT. They don't count toward this decision.
* **Run time:** `join0p5` repeats the round 4 `off` batch and took 1.4 min (aligner 2.7 s,
  gap filling 12 s). The 24.7 min round 4 run was the machine, not the settings.

**Decision: keep 0.5 min (template).** 0.2–0.3 min splits standards. 0.75 min brings
L-tryptophan's 6 batch-shifted samples onto its row, but merges 3-coumaric acid with a
different compound 0.35 min away. Real samples will have many more same-m/z compounds within
a minute of each other, so that is the risk that grows.
