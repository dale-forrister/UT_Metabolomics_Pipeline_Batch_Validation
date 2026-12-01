# mzmine parameter sweep: standard cocktails (2026)

## Contents

1. [Goal](#1-goal)
2. [How every sweep is scored](#2-how-every-sweep-is-scored)
3. [The processing steps](#3-the-processing-steps)
4. [Truth list: what mzmine should find](#4-truth-list-what-mzmine-should-find)
5. [Sweep 1: annotation (spectral library search)](#5-sweep-1-annotation-spectral-library-search)
6. [Sweep 2: mass detection (MS1 noise factor)](#6-sweep-2-mass-detection-ms1-noise-factor)
7. [Sweep 3: chromatogram builder](#7-sweep-3-chromatogram-builder)
8. [Sweep 4: local minimum resolver](#8-sweep-4-local-minimum-resolver)
9. [Sweep 5: alignment (Join aligner)](#9-sweep-5-alignment-join-aligner)
10. [Sweep 6: blank subtraction](#10-sweep-6-blank-subtraction)
11. [Sweep 7: gap filling](#11-sweep-7-gap-filling)
12. [Sweep 8: duplicate peak filter](#12-sweep-8-duplicate-peak-filter)
13. [Sweep 9: which features belong together (correlation grouping, ion identity networking, compound grouping)](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping)
14. [Where the signal goes](#14-where-the-signal-goes)
15. [Final batch: how well it works](#15-final-batch-how-well-it-works)
16. [Which parameters mattered](#16-which-parameters-mattered)
17. [How to run a sweep](#17-how-to-run-a-sweep)
18. [Project layout](#18-project-layout)
19. [Appendix: how the truth list was built](#19-appendix-how-the-truth-list-was-built)

Older material: [first pass, superseded](docs/first_pass.md) ·
[per-run table columns](docs/per_run_tables.md)

## 1. Goal

The goal of this parameter sweep is to use a set of standard mixtures to optimize the mzmine
parameters for our UPLC-MS data (Orbitrap, positive mode). To do so, we identified four analysis
goals for what we expect mzmine to do with the standard mixtures. For each standard, mzmine
should:

1. **Detect it in every injection where it is present.** Because we know exactly which samples contained which compounds we can check the detection and recovery of each sample. If the standard was in injection, we ask if it was detected in initial peak finding or after gap filling. 

2. **Does each standard compound give it one clean feature.** One chromatographic peak should become one m/z–RT row: not
   merged with a co-eluting or isobaric neighbour (p- and 3-coumaric acid have the same m/z and
   elute 0.23 min apart), not put on another compound's row, and not split across rows by
   retention-time drift.
3. **Link its other ions to it.** Its adducts, multimers and in-source fragments should land in
   the same feature group, so the compound is counted once rather than as several features.
4. **Do this without adding noise.** In order to not over parameterize the dataset we must ask how much noise is added given the settings. For example we do not want to introduce many low abundance, or singleton features in order to maximize detection. 

To achieve these goals we built a set of scoring metrics that relate to the four goals, one
group per goal: **Found**, **Clean**, **Grouped** and **Cost**
([section 2](#2-how-every-sweep-is-scored)). We then draw on these scoring metrics at every step
in the sweep. Not all metrics are useful for every analysis step, so we work through each step
deciding which scores are most informative, check the others for side effects, and look at the
EIC plots. The scores inform the decisions; they don't make them. Nothing is optimised
automatically, and a setting that raises one score at the cost of another (e.g. more features
found, but more noise and more mixing) is weighed, not accepted because a number went up.

The dataset: two standard cocktails, S1 and S2, with 22 standards between them, each injected at
five concentrations (C1 highest to C5 lowest), about 20 times per concentration between April
2025 and October 2026, plus 5 blanks: 205 injections. The compounds, their ions and expected
retention times are in the [truth list](#4-truth-list-what-mzmine-should-find) (full table:
[`config/standards_truth_table.csv`](config/standards_truth_table.csv)), and every injection is
listed in [`config/All_Semiquant_20261027.csv`](config/All_Semiquant_20261027.csv). 21 standards
are scored; sparteine is not, because it never gives a peak in the cocktail injections (it does
when injected alone).

**What this produces.** Because we know what every injection contains, the standards are a
ground truth: any mzmine result can be checked against what is actually in the raw data, which
we can't do in plant extracts. We use that to decide the parameters for the much larger
plant-extract data sets. The output is two validated batch files:

* **Normal-sized projects** (fewer than ~1,000 samples), with all processing steps.
* **Large projects** that will hit memory limits given their size, where we drop the molecular
  networking steps because they are too memory intensive, and use a higher MS1 noise factor
  ([section 6](#6-sweep-2-mass-detection-ms1-noise-factor)).

Because the settings are for plant extracts, nothing is tuned that only works for standards
(e.g. no minimum-samples filter).

**How decisions are made.**

* One batch step at a time, in batch order, starting from the real default (mzmine batch
  defaults, RT correction off, gap filling on). The chosen value is saved in a template
  snapshot (`config/templates/`) and the next sweep is built from it.
* Keep the default unless a sweep gives decent evidence for a change.
* Judge by annotation: the goal is that mzmine's annotation of each standard can be used with
  confidence, as data are processed, to build its response-factor curve. The accuracy of the
  annotation is checked against a backup annotation we built from the ions present in the
  feature table (each standard's ions matched by m/z and RT; `scripts/score_sweep.R`).
* In general, fewer features is better, but we examine what percent of the overall signal in the
  data is derived from compounds that can be explained by what each sample contained.
  Specifically, we ask what fraction of the signal comes from the compound groups associated
  with each standard, and what fraction of each compound group is explained by known adduct
  relationships ([section 14](#14-where-the-signal-goes)). Lastly, we ask what fraction of
  detected features are [singletons](docs/appendix/glossary.md#singletons). It should be low,
  given the high number of replicate injections compared to what we will have in the plant
  extract data set.

## 2. How every sweep is scored

**The idea.** In a plant extract we never know what mzmine should have found, so we cannot tell
a good setting from a bad one. In the standard cocktails we do: every injection contains a known
set of standards at a known concentration. So for each setting we run the whole batch on all
205 injections and ask the four questions of [section 1](#1-goal) about the feature table it
produces: is each standard **Found**, is it **Clean** (one peak, one row), are its other ions
**Grouped** with it, and at what **Cost** in extra features. Each question is answered with a few
counts, the same way in every sweep, by one script (`scripts/score_sweep.R`) that reads only
what mzmine writes out: the feature table, the annotation table and the compound groups.

**What the output is compared with.** The [truth list](#4-truth-list-what-mzmine-should-find)
gives, for each of the 21 scored standards:

* its **main ion**: the ion it gives most of, and the one its response curve is built on (for
  caffeine, [M+H]+ at m/z 195.088, 5.23 min);
* its **expected ions** (63 in all): the other adducts, multimers and in-source fragments it
  gives at the same RT (for caffeine, a fragment at m/z 123.045);
* its **secondary peaks** (20): peaks at a standard's main-ion m/z, but at another RT, that we
  identified by hand. They are isomers, impurities or other standards at the same m/z (for
  example 3-coumaric acid at 6.04 min next to p-coumaric acid at 5.81 min). For each candidate
  peak the truth list says whether it should be its own row (`keep` = TRUE: a resolved peak, 20
  of them) or belongs to the main peak (`keep` = FALSE: fronting, a tail or drift, 19 of them,
  e.g. citric acid's [M+Na]+ at 0.77 min and abscisic acid's [M+Na]+ at 7.20 min).

Each of these is an m/z at an RT. We call each one a **truth-list cluster** (100 in all). mzmine
should give each cluster exactly one row.

### Found: is the standard there, under its own name?

For every injection of the cocktail that contains a standard, we look up its main ion in the
feature table and record the best of five outcomes:

1. **Annotated, peak picking:** a row at the ion's m/z and RT (10 ppm, 0.2 min) belongs to a
   compound group that the spectral library search named as this standard, and that row has a
   picked peak in this injection. This is the outcome we want: the value can go straight into the
   standard's response curve.
2. **Annotated, gap filling:** the same row, but its value was gap-filled
   ([section 11](#11-sweep-7-gap-filling)).
3. **Detected, not annotated, peak picking:** no annotated row has a value, but some row at the
   ion's m/z and RT (10 ppm, 0.5 min) has a picked peak. The standard is in the table, but
   mzmine's annotation missed it. This is our backup check of the annotation.
4. **Detected, not annotated, gap filling:** the same, gap-filled.
5. **Missing:** nothing at that m/z and RT.

For caffeine in the final batch: 98% of its injections are outcome 1, 1% outcome 2 and 1% missing.
Each outcome is reported as a % of the standard's injections at each concentration (C1–C5), so
we can see where a standard drops out, and as a count of standards that reach 50%. The same
outcomes are counted for the expected ions.

Two checks catch values that should not be there:

* **Main ion found in the other cocktail:** the % of the other cocktail's injections, which don't
  contain the standard, that have a value at its main ion. These values are carryover,
  background or a same-mass compound. Caffeine has a value in 17% of the S1 injections.
* **False annotations:** rows named as a standard that cannot be it: more than 0.2 min from its
  RT, or detected more often in the other cocktail than in its own. With the RT check of
  [Sweep 1](#5-sweep-1-annotation-spectral-library-search) there are none.

### Clean: one peak, one row

Every row of the feature table at a cluster's m/z is assigned to the nearest cluster within
0.5 min. If another cluster at the same m/z is closer than 1 min, the window is half the distance
to it. Then for each cluster:

* **Duplicate features:** rows beyond the first. One peak is split over two or more rows:
  L-tryptophan's late injections drift onto a second row, or the resolver gives a tail its own row.
  A secondary peak marked `keep` = TRUE is not a duplicate: it is its own cluster, and its row
  counts as its own feature. A peak marked `keep` = FALSE is not a cluster, so a row mzmine gives
  it is assigned to the main peak and counts as a duplicate (in the final batch: citric acid
  [M+Na]+ at 0.78, indole-3-acetic acid at 6.49, lariciresinol's fragment at 6.71 and abscisic
  acid's [M+Na]+ at 7.20 min). A duplicate is an extra row on top of the one a cluster should have.
* **Merged into a neighbour:** the cluster has no row of its own, but its RT falls inside a
  neighbouring row at the same m/z: two peaks became one row (the risk for p- and 3-coumaric
  acid, 0.23 min apart, and for the rosmarinic acid shoulder).
* **No feature:** the cluster has no row at all, mostly weak adducts and secondary peaks.

The alignment and duplicate-filter sweeps also classify every pair of same-m/z rows within
0.5 min in the whole table, not only on the standards: separate peaks, duplicates, drift splits
and swapped peaks ([Sweep 5](#9-sweep-5-alignment-join-aligner), `scripts/classify_pairs.R`).

### Grouped: are the standard's other ions linked to it?

For each of the standards' expected ions that has a row, we check whether that row is in the
same mzmine compound group as the main ion. That is the count in the tables, "in the main ion's
compound group" (of 63). [Sweep 9](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping)
also checks the correlation groups and ion identity labels.

### Cost: what the setting adds

* **Features:** rows in the feature table. Fewer is better, as long as Found, Clean and Grouped
  hold up.
* **Signal explained:** the share of all signal (the summed peak area of every picked peak in
  the cocktail injections) that sits on a truth-list cluster or in a standard's compound group.
  A setting that adds many features but little explained signal is mostly adding noise.
* **Singletons:** rows in no compound group.
* **Run time** of the whole batch, in minutes. Run times are only comparable when the runs went
  one after another on an idle machine.

### How to read the two tables in each sweep section

Every sweep section has the same two tables, one row per run.

* **The run table** (e.g. Table 7.1) has columns grouped under the four questions. "Standards"
  columns count standards (of 21) whose main ion reaches 50% of their injections:
  "Annotated" by outcomes 1–2, "Peak picking" by outcomes 1 and 3, "With gap filling" by outcomes
  1–4. "Expected ions" counts the same for the 63 expected ions. "Truth-list clusters" gives the
  Clean counts. The last column is the main ion found in the other cocktail.
* **The recovery table** (e.g. Table 6.2) shows the main ion's outcomes by concentration,
  added up from left to right: outcome 1, then 1+2, 1+2+3, and 1–4. The last block is the total
  share of injections with a value. Because each injection is counted once, at its best outcome, a
  setting can move injections between blocks without changing the total. Compare runs on the
  first block (annotation) and the last (anything found).

Each step is judged mainly on the questions it can change, and checked on the others for side
effects:

| Step | Judged mainly on | Checked for side effects |
|---|---|---|
| [Spectral library search](#5-sweep-1-annotation-spectral-library-search) | Found (annotation, false annotations) | — |
| [Mass detection (noise factor)](#6-sweep-2-mass-detection-ms1-noise-factor) | Found, Cost | Clean |
| [Chromatogram builder](#7-sweep-3-chromatogram-builder), [resolver](#8-sweep-4-local-minimum-resolver) | Found, Clean | Cost |
| [Alignment](#9-sweep-5-alignment-join-aligner), [duplicate filter](#12-sweep-8-duplicate-peak-filter) | Clean | Found |
| [Blank subtraction](#10-sweep-6-blank-subtraction) | Cost | Found |
| [Gap filling](#11-sweep-7-gap-filling) | Found (and the values in the other cocktail) | Clean |
| [Correlation grouping, ion identity, compound grouping](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping) | Grouped, Cost | Found |
| [Final batch](#15-final-batch-how-well-it-works) | all four | |

The exact rules are written out at the top of `scripts/score_sweep.R`. (The
[glossary](docs/appendix/glossary.md) still describes the earlier scoring scripts and has not
been updated to this one.)

## 3. The processing steps

mzmine turns the raw scans into a feature table in a fixed series of steps. The figure, from
mzmine's [untargeted LC-MS workflow](https://mzmine.github.io/mzmine_documentation/latest/workflows/lcmsworkflow/lcms-workflow.html) page, shows
them in order; the magenta steps are for ion-mobility data and are not used here. Our batch runs
the steps below, in this order. The number in brackets is the step in the figure.

![mzmine LC-MS workflow](docs/figures/mzmine_workflows_1_lc.png)

1. **Import** (1; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/io/data-import.html)). Reads the 205 mzML files and the
   sample metadata. Not swept.
2. **Mass detection** (2; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_mass_detection/mass-detection.html)). In
   each scan, keeps the signals above a noise threshold; run once for MS1 and once for MS/MS
   scans. A signal dropped here never becomes a feature. Swept:
   [section 6](#6-sweep-2-mass-detection-ms1-noise-factor).
3. **Chromatogram builder** (4; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/lc-ms_featdet/featdet_adap_chromatogram_builder/adap-chromatogram-builder.html)).
   Links the same m/z across consecutive scans into extracted ion chromatograms (EICs). Swept:
   [section 7](#7-sweep-3-chromatogram-builder).
4. **Smoothing** (5; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_smoothing/smoothing.html)). Smooths each EIC
   before peaks are cut. Not swept.
5. **Resolver** (6; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_resolver_local_minimum/local-minimum-resolver.html)).
   Cuts each EIC into separate peaks at the valleys between them; this is where two compounds at
   the same m/z are kept apart or merged. Swept: [section 8](#8-sweep-4-local-minimum-resolver).
6. **13C isotope filter** (10; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_isotope_filter/isotope_filter.html)).
   Removes peaks that are the 13C isotopes of a stronger peak. Tested: [section 13](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping).
7. **Isotopic peaks finder** (11; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_isotope_finder/isotope_finder.html)).
   Records each feature's isotope pattern, used for annotation. Not swept.
8. **Join aligner** (12; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/align_join_aligner/join_aligner.html)). Matches the
   peaks of all injections by m/z and RT into one row per feature: this builds the feature
   table. Swept: [section 9](#9-sweep-5-alignment-join-aligner).
9. **Blank subtraction** (not in the figure; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_blanksubtraction/filter_blanksubtraction.html)).
   Removes rows that are not clearly stronger in the samples than in the blanks. Swept:
   [section 10](#10-sweep-6-blank-subtraction).
10. **Gap filling** (13; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/gapfill_peak_finder/gap-filling.html)). For each
    row, goes back to the raw data of the injections where no peak was detected and integrates
    the signal there, if there is a peak. Swept: [section 11](#11-sweep-7-gap-filling).
11. **Duplicate filter** (14; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_duplicate_features/duplicate_feature_filter.html)).
    Merges rows with the same m/z at nearly the same RT. Swept:
    [section 12](#12-sweep-8-duplicate-peak-filter).
12. **Correlation grouping** (15; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_ion_networking/metacorr/metacorr.html)),
    **ion identity networking** (16; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_ion_networking/iin/iin.html)) and
    **compound grouping** (not in the figure; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/group_compound_grouping/compound_grouping.html)).
    Link the rows that come from the same compound (adducts, multimers, fragments). Swept:
    [section 13](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping).
13. **Annotation**: spectral library search (17/18; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_spectral_library_search/spectral_library_search.html))
    against our in-house library of the standards, and lipid annotation (20;
    [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_lipid_annotation/lipid-annotation.html)). Not swept.
14. **Molecular networking** (22; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/group_spectral_net/molecular_networking.html)).
    MS/MS similarity networks (modified cosine, MS2Deepscore, DreaMS). In the batch for
    normal-sized projects only; not swept.
15. **Export** (24; [docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/io/feat-list-export.html)). Writes the feature table,
    annotations, correlation edges and compounds, plus files for
    [SIRIUS](https://mzmine.github.io/mzmine_documentation/latest/module_docs/io/data-exchange-with-other-software.html#sirius-csi-fingerid) and
    [GNPS](https://mzmine.github.io/mzmine_documentation/latest/module_docs/io/data-exchange-with-other-software.html#gnps-fbmniimn-export).

### Settings we chose

All choices were made in the V3 re-run (2026-11-30 to 2026-12-01), one step at a time in batch
order, each sweep starting from the template the previous one saved. "Starting batch" is the value
in `config/templates/sweep0_default.mzbatch`, the batch we started from.

| Step | Parameter | Starting batch | Chosen | Sweep | Template after the sweep |
|---|---|---|---|---|---|
| Spectral library search | merging, RT check, cosine, matched signals | – | summed merging, **RT check 0.2 min**, cosine 0.7, 4 signals | [1](#5-sweep-1-annotation-spectral-library-search) | `after_sweep1.mzbatch` |
| Mass detection | MS1 noise factor | 100 | **50**; **100** for large projects | [2](#6-sweep-2-mass-detection-ms1-noise-factor) | `after_sweep2.mzbatch` |
| Chromatogram builder | m/z tolerance, min consecutive scans, min height | 15 ppm / 0.003 Da, 4, 5×10⁴ | unchanged | [3](#7-sweep-3-chromatogram-builder) | `after_sweep3.mzbatch` |
| Resolver | minimum search range RT | 0.2 min | **0.1 min** | [4](#8-sweep-4-local-minimum-resolver) | `after_sweep4.mzbatch` |
| Resolver | peak duration max | 1.51 min | **2.0 min** | [4](#8-sweep-4-local-minimum-resolver) | `after_sweep4.mzbatch` |
| Resolver | top/edge ratio, chromatographic threshold | 2.5, 0.9 | unchanged | [4](#8-sweep-4-local-minimum-resolver) | `after_sweep4.mzbatch` |
| Join aligner | RT tolerance, MS/MS similarity | 0.5 min, off | unchanged | [5](#9-sweep-5-alignment-join-aligner) | `after_sweep5.mzbatch` |
| Join aligner | m/z tolerance | 5 ppm / 0.0015 Da | **10 ppm / 0.0015 Da** | [5](#9-sweep-5-alignment-join-aligner) | `after_sweep5.mzbatch` |
| Blank subtraction | fold change, check abundance of | 2, maximum feature | **5**, maximum feature | [6](#10-sweep-6-blank-subtraction) | `after_sweep6.mzbatch` |
| Gap filling | RT, m/z, min scans, intensity tolerance | 0.1 min, 5 ppm / 0.001 Da, 4, 0.2 | unchanged | [7](#11-sweep-7-gap-filling) | `after_sweep7.mzbatch` |
| Duplicate peak filter | RT, mode, m/z | 0.1 min, new average, 5 ppm / 0.001 Da | unchanged | [8](#12-sweep-8-duplicate-peak-filter) | `after_sweep8.mzbatch` |
| 13C isotope filter | never remove feature with MS2 | on | **off** | [9](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping) | `after_sweep9.mzbatch` |
| Correlation grouping | shape / height correlation, RT | 0.85 / 0.7, 0.056 min | unchanged | [9](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping) | `after_sweep9.mzbatch` |
| Ion identity networking | ion library | main ions (+/−) | **common 4: [M+H]+, [M+Na]+, [M+NH₄]+, [M+K]+** | [9](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping) | `after_sweep9.mzbatch` |
| Exports | correlation links, compounds CSV | off | on (needed for scoring) | – | all templates |

**Final batches** ([section 15](#15-final-batch-how-well-it-works)):

* **Normal projects: `config/templates/final_normal.mzbatch`** — `after_sweep9.mzbatch` (MS1 noise
  factor 50) plus molecular networking (three "Spectral / Molecular Networking" steps and the
  GNPS/FBMN export).
* **Large projects: `config/templates/final_large.mzbatch`** — `after_sweep9.mzbatch` with MS1
  noise factor 100 and no molecular networking.

## 4. Truth list: what mzmine should find

Every sweep is scored against two reference tables.

1. **Truth table** (`config/standards_truth_table.csv`): per standard, its cocktail, the
   adducts in the spectral library with their theoretical m/z, the main ion, and the expected RT
   in the cocktail. The **main adduct** (column `main_adduct`) is the standard's most abundant
   ion in the cocktails: the adduct with the highest median peak area across its cocktail's
   injections (pilot run, MS1 noise factor 5). It is [M+H]+ for 12 standards, [M+Na]+ for
   abscisic, citric, gibberellic and rosmarinic acid and raffinose, [M−H2O+H]+ for the two
   coumaric acids, gallic acid and nerolidol, and an in-source fragment ([M−C7H10O3+H]+) for
   lariciresinol.
2. **Expected features** (`config/expected_features.csv`): many more data points per standard
   than its main ion alone ([how it was built](#19-appendix-how-the-truth-list-was-built)). Per
   standard, we look at:
   * **the main adduct** at the standard's RT;
   * **[M+H]+**, where it is not the main adduct;
   * **the expected adducts**: the standard's other adducts, with m/z calculated from its
     monoisotopic mass, at the standard's RT;
   * **secondary peaks**, where the main adduct's m/z shows more than one peak: the other peaks,
     at a fixed distance from the standard in the same injection. They must be detected as
     **separate** features; p- and 3-coumaric acid (isomers) must never be mixed.

   Column `keep` marks what is scored; it was proposed by rule and then **reviewed by hand
   against [Figure 4.1](#figure-4-1)** (reason in column `Reasoning`). The CSV is the source of
   truth and is edited by hand. After editing it, redraw Figure 4.1 with
   `Rscript scripts/plot_expected_features.R` and update the table below with
   `python3 scripts/readme_truth_table.py`.

<!-- truth-table start -->
| Standard | Cocktail | Main ion: m/z, RT (% injections, mean height) | [M+H]+ (if not main) | Other adducts in the library (% injections) | Secondary peaks at the main-ion m/z: RT (offset, %) |
|---|---|---|---|---|---|
| Raffinose | S1 | [M+Na]+ 527.1583, 0.70 min (100%, 5.0e7) | 68% | [M+K]+ 92%; [M-H2O+H]+ 55%; [M+Ca]2+ 100%; [M+NH4]+ 93%; [2M+Na]+ 61% | — |
| Methionine | S1 | [M+H]+ 150.0583, 0.74 min (100%, 8.8e7) | (main) | [M+Na]+ 78%; [M-H+2Na]+ 65% | ~~0.84 (+0.10, 20%)~~ |
| Citric acid | S2 | [M+Na]+ 215.0162, 0.86 min (70%, 4.6e7) | 48% | [M+NH4]+ 56%; [2M+Na]+ 29%; [M-H2O+H]+ 63%; [M-3H2O+H]+ 42%; [M-H+2Na]+ 49% | ~~0.77 (-0.13, 25%)~~; ~~0.86 (+0.12, 20%)~~ |
| Gallic acid | S2 | [M-H2O+H]+ 153.0182, 1.15 min (69%, 1.6e6) | 36% | — | ~~0.99 (-0.17, 56%)~~; **1.51 (+0.35, 76%)** |
| Phenylalanine | S2 | [M+H]+ 166.0863, 1.63 min (97%, 2.8e8) | (main) | [M+Na]+ 83%; [M-H+2Na]+ 75%; [M-H2O+H]+ 53%; [2M+H]+ 14% | ~~1.43 (-0.19, 66%)~~ |
| L Tryptophan | S1 | [M+H]+ 205.0971, 2.86 min (95%, 1.4e8) | (main) | [M+Na]+ 90%; [2M+H]+ 40%; [M-H+2Na]+ 84% | ~~2.48 (-0.35, 62%)~~ |
| Caffeine | S2 | [M+H]+ 195.0876, 5.22 min (99%, 4.8e8) | (main) | [M-4H2O+H]+ 25% | — |
| p coumaric acid | S1 | [M-H2O+H]+ 147.0441, 5.81 min (95%, 4.1e7) | 94% | [M-e]+ 44% | **6.04 (+0.23, 67%)** = 3 Coumaric acid (isomer); **6.39 (+0.58, 78%)**; **6.58 (+0.76, 27%)** |
| Dihydroxycoumarin | S2 | [M+H]+ 179.0339, 5.92 min (98%, 5.0e8) | (main) | [2M+Na]+ 82%; [2M+H]+ 42% | **5.22 (-0.72, 29%)**; **6.47 (+0.60, 48%)** |
| 3 Coumaric acid | S1 | [M-H2O+H]+ 147.0441, 6.04 min (84%, 1.3e7) | 60% | — | **5.81 (-0.23, 75%)** = p coumaric acid (isomer); **6.39 (+0.35, 77%)**; **6.58 (+0.54, 28%)** |
| Gibberellic acid | S2 | [M+Na]+ 369.1309, 6.34 min (100%, 1.5e8) | 84% | [M-H2O+H]+ 99%; [2M+Na]+ 70%; [M+NH4]+ 99%; [M-H2O+Na]+ 28% | **5.53 (-0.81, 77%)**; **5.91 (-0.42, 67%)**; **6.77 (+0.43, 42%)**; **6.99 (+0.66, 32%)** |
| Indole 3 acetic acid | S1 | [M+H]+ 176.0706, 6.59 min (100%, 5.2e7) | (main) | [M+Na]+ 100%; [2M+H]+ 44%; [M-H+2Na]+ 96%; [M-e]+ 75% | ~~5.97 (-0.65, 21%)~~; ~~6.46 (-0.17, 15%)~~; **7.44 (+0.85, 34%)** |
| Salicylic acid | S2 | [M+H]+ 139.0390, 6.74 min (71%, 1.7e6) | (main) | [M-H2O+H]+ 50% | **6.90 (+0.17, 52%)**; **7.05 (+0.32, 56%)**; **7.54 (+0.83, 18%)** |
| Lariciresinol | S1 | [M-C7H10O3+H]+ 219.1016, 7.03 min (100%, 3.5e8) | 48% | — | **6.49 (-0.54, 69%)**; ~~6.72 (-0.32, 55%)~~; ~~6.84 (-0.20, 17%)~~; ~~7.97 (+0.94, 15%)~~ |
| Rosmarinic acid | S2 | [M+Na]+ 383.0737, 7.06 min (88%, 7.4e7) | 72% | [2M+Na]+ 63%; [M-H2O+H]+ 45%; [M+2H]2+ 81%; [M+K]+ 67%; [M+NH4]+ 15%; [M-H+Fe]+ 61% | **6.29 (-0.77, 41%)** (added by hand); ~~6.52 (-0.52, 31%)~~; **6.90 (-0.15, 84%)** |
| 7 Methoxycoumarin | S1 | [M+H]+ 177.0546, 7.23 min (100%, 1.4e9) | (main) | [2M+Na]+ 61% | — |
| Abscisic acid | S2 | [M+Na]+ 287.1254, 7.60 min (99%, 3.8e8) | 99% | [M-H2O+H]+ 99%; [2M+H]+ 74%; [2M+Na]+ 88%; [2M-H2O+H]+ 45%; [M-3H2O+H]+ 97%; [M+NH4]+ 74% | ~~7.20 (-0.40, 10%)~~ |
| Formononetin | S1 | [M+H]+ 269.0808, 8.74 min (100%, 7.7e8) | (main) | [M+Na]+ 100%; [2M+Na]+ 100% | — |
| Piperine | S2 | [M+H]+ 286.1438, 9.52 min (99%, 2.1e9) | (main) | [2M+H]+ 95%; [2M+Na]+ 99%; [M+Na]+ 99%; [3M+Na]+ 52% | — |
| Emodin | S1 | [M+H]+ 271.0601, 10.53 min (84%, 3.1e7) | (main) | — | ~~10.83 (+0.31, 13%)~~ |
| Nerolidol | S2 | [M-H2O+H]+ 205.1951, 11.17 min (99%, 1.8e8) | 93% | [2M-H2O+H]+ 64%; [M+Na]+ 85% | ~~10.48 (-0.69, 34%)~~; ~~10.62 (-0.54, 14%)~~; ~~11.08 (-0.09, 12%)~~; ~~11.51 (+0.38, 20%)~~; ~~11.83 (+0.72, 15%)~~ |
<!-- truth-table end -->

% = of own-cocktail injections (secondary peaks: of injections where the standard is present).
Mean height = mean apex intensity where present. Offset = RT minus the standard's RT in the
same injection.

<a id="figure-4-1"></a>
**Figure 4.1.** The truth list drawn on the raw data: one panel per standard (all 22), ordered
by RT, showing the EIC at the standard's main-ion m/z (15 ppm or 0.003 Da, whichever is wider)
in every injection of its cocktail. The panel title names the main ion and the adducts and
[M+H]+ kept for that standard (those are at other m/z and are not drawn). Intensity is % of
each injection's maximum, on a square-root scale so small peaks stay visible.
**Grey lines:** one per injection, at its recorded RT, so the spread between them is drift.
**Dark blue line:** their average after shifting each injection so its own standard peak is at
the same RT. This removes drift, so a hump in the blue line is a peak that occurs in the *same*
injections as the standard; spread in the grey lines without a blue hump is drift.
**Vertical lines** mark the entries of `config/expected_features.csv`: black = the standard;
orange = a secondary peak with `keep` = TRUE, which mzmine should give its own row (bold in the
table above); light grey dashed = a candidate with `keep` = FALSE (fronting, a tail or drift,
which belongs to the standard's own row; struck through in the table). Each label gives the
peak's RT, its offset from the standard in the same injection and the % of injections it
occurs in. Click to enlarge.

<a href="config/eic_groups/expected_features_eics.png"><img src="config/eic_groups/expected_features_eics.png" width="100%" alt="Figure 4.1: the truth list on the raw EICs of each standard's main ion"></a>

## 5. Sweep 1: annotation (spectral library search)

### What the step does

For every row with MS/MS, the spectral library search compares the row's fragment spectrum with
each spectrum in our in-house library of the standards and annotates the row with the library
compound when the precursor m/z, the retention time and the fragment spectrum all agree. Every
[Found](docs/appendix/glossary.md#found) score in this README starts from this annotation
(annotation first, then the m/z + RT backup), so the annotation settings are fixed first: if they
changed later, every earlier sweep's scores would change with them. The aim of this sweep is not
to tune the annotation to the standards but to confirm that the settings find the standards and
do not produce wrong annotations, so that the scores of the later sweeps can be trusted.
mzmine docs:
[spectral library search](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_spectral_library_search/spectral_library_search.html),
[merging and selecting fragment scans](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_scan_merge_select/scan_merge_select.html).

**The library** is `libraries/UT_Austin_in_house_V3_mixRT_20261116.json`: 164 spectra of the 22
standards plus corticosterone, T3, rT3 and T4, recorded from the single-compound injections and
from one C1 injection of each cocktail (HCD 40), with every spectrum's retention time set to where
the compound elutes in the cocktails. How it was built is described in
`Library_Generation/README.md`.

### Settings

| Setting | Value | mzmine default |
|---|---|---|
| How MS/MS scans are merged before matching | across all samples, intensities **summed** | across all samples, maximum intensity |
| Precursor m/z tolerance | 5 ppm (0.001 Da) | same |
| Retention time tolerance | **0.2 min** | off |
| Fragment m/z tolerance | 10 ppm (0.0015 Da) | same |
| Precursor removed before comparing | yes | same |
| Similarity | weighted cosine, MassBank weights | same |
| Minimum cosine | 0.7 | same |
| Minimum matched signals | 4 | same |

**Merging.** A standard at C1 has hundreds of MS/MS scans on its row (412 for dihydroxycoumarin
[M+H]+), and mzmine merges them into one query spectrum before matching. With the default
(maximum intensity), a noise signal seen in a single scan keeps its full intensity in the merged
spectrum and lowers the cosine; summing lets real fragments, present in nearly every scan, outgrow
the noise, and this gets better the more injections are merged. On the earlier library, summing
annotated every row that maximum did plus 8 more, including the main ions of dihydroxycoumarin and
3-coumaric acid, with no wrong annotations (`lib1_fragment_merge`, in the previous repository).
Merging per sample instead of across samples is worth testing on the plant data later, where
different compounds can share a row across species.

**Retention time.** The 0.2 min RT check is our choice; mzmine leaves it off. It is possible
because every library spectrum carries the compound's cocktail RT, and this sweep shows it is the
setting that prevents wrong annotations (below).

### Scale of the sweep

Three runs (`sweeps/sweep1_annotation`) of the batch with every later step at its previous
setting (MS1 noise factor 25), summed merging and the V3 library, on all 205 injections. Only the
library search differs between them, so all three have the same features:

* **current**: the settings above (cosine 0.7, 4 matched signals, RT check 0.2 min);
* **open, RT check on**: cosine 0 and 1 matched signal, so mzmine reports every match within
  0.2 min of the library RT with its cosine and number of matched signals;
* **open, RT check off**: the same with no RT check.

Each match was compared with the truth list (`config/expected_features.csv`) by the row's m/z
(5 ppm) and RT (0.2 min), using only mzmine's feature and annotation tables
(`scripts/annotation_thresholds.py`; results in `sweeps/sweep1_annotation/results/`).

### Results

**Every scored standard is annotated.** With the current settings all 21 standards have at least
one annotated row, and the main ion itself is annotated for 18 of them:

| Cocktail | Standard | Main ion | Rows annotated | Cosine | Matched signals | Annotated at 0.7 and 4 signals | How the standard is annotated |
|---|---|---|---|---|---|---|---|
| S1 | 3-Coumaric acid | [M−H2O+H]+ | 1 | 0.80 | 9 | yes | main ion |
| S1 | 7-Methoxycoumarin | [M+H]+ | 1 | 0.91 | 31 | yes | main ion |
| S1 | Emodin | [M+H]+ | 1 | 0.99 | 41 | yes | main ion |
| S1 | Formononetin | [M+H]+ | 1 | 0.98 | 80 | yes | main ion |
| S1 | Indole-3-acetic acid | [M+H]+ | 2 | 0.97 | 33 | yes | main ion |
| S1 | L-Tryptophan | [M+H]+ | 1 | 0.99 | 31 | yes | main ion |
| S1 | Lariciresinol | [M−C7H10O3+H]+ | 1 | 0.97 | 61 | yes | main ion |
| S1 | Methionine | [M+H]+ | 1 | 0.94 | 59 | yes | main ion |
| S1 | Raffinose | [M+Na]+ | 1 | 0.99 | 8 | yes | main ion |
| S1 | p-Coumaric acid | [M−H2O+H]+ | 1 | 0.96 | 5 | yes | main ion |
| S2 | Abscisic acid | [M+Na]+ | 1 | 0.69 | 26 | **no** (cosine) | other ions: [M+NH4]+, [2M+H]+, [M−HCOOH−H2O+H]+ and [2M+Na]+ 0.99; [M+H]+, [M−3H2O+H]+ and [M−H2O+H]+ 0.98 |
| S2 | Caffeine | [M+H]+ | 1 | 0.93 | 15 | yes | main ion |
| S2 | Citric acid | [M+Na]+ | 1 | 0.40 | 5 | **no** (cosine) | other ions: [M−3H2O+H]+ and [M−HCOOH−H2O+H]+ 0.98; [M−H2O+H]+ 0.97; [M+NH4]+ 0.96; [M+H]+ 0.94; [2M+Na]+ 0.89 |
| S2 | Dihydroxycoumarin | [M+H]+ | 1 | 0.94 | 22 | yes | main ion |
| S2 | Gallic acid | [M−H2O+H]+ | 1 | 0.96 | 57 | yes | main ion |
| S2 | Gibberellic acid | [M+Na]+ | 1 | 0.80 | 2 | **no** (matched signals) | other ions: [2M+Na]+ 1.00; [M+H]+ and [M−HCOOH−H2O+H]+ 0.99; [M+NH4]+ 0.98; [M−H2O+H]+ 0.97 |
| S2 | Nerolidol | [M−H2O+H]+ | 1 | 0.94 | 80 | yes | main ion |
| S2 | Phenylalanine | [M+H]+ | 1 | 0.99 | 39 | yes | main ion |
| S2 | Piperine | [M+H]+ | 1 | 0.99 | 45 | yes | main ion |
| S2 | Rosmarinic acid | [M+Na]+ | 2 | 0.99 | 6 | yes | main ion |
| S2 | Salicylic acid | [M+H]+ | 2 | 0.98 | 35 | yes | main ion |

Cosine and matched signals are from the open run (the best match of the main ion's row to its own
library spectrum); "rows annotated" counts the rows at the main ion's m/z and RT that match it.

The three main ions that are not annotated are all sodium adducts. At HCD 40 a sodium adduct
fragments poorly: once the precursor is removed, little is left to compare. To annotate them the
thresholds would have to drop to a cosine of 0.68 for abscisic acid and 0.39 for citric acid, and
to 2 matched signals for gibberellic acid. That is not needed, because each of these standards is
annotated with high confidence on its other ions: abscisic acid on 7 rows (for example [M+NH4]+,
[2M+H]+ and [2M+Na]+, cosine 0.99), citric acid on 7 rows ([M−3H2O+H]+ 0.98, [M−H2O+H]+ 0.97,
[M+NH4]+ 0.96) and gibberellic acid on 5 rows ([2M+Na]+ 1.00, [M+H]+ 0.99, [M+NH4]+ 0.98). Their
sodium-adduct rows are still found by the m/z + RT backup of the Found score.

**The thresholds cost little.** Of the 94 expected ions with a spectrum in the library, 86 have a
row in the feature table. 72 of those match their own spectrum at some cosine, and 64 pass 0.7 and
4 matched signals. Lowering the cosine to 0.6 would add two ions (abscisic acid [M+Na]+ and
phenylalanine [M−H+2Na]+); lowering the matched signals to 3 would add raffinose [M+K]+ and
[2M+Na]+, and to 2 also gibberellic acid [M+Na]+. Tuning the thresholds to these few ions would fit
the settings to the standards, so they stay at mzmine's defaults.

**The RT check, not the cosine, prevents wrong annotations.** With the RT check on, no match was
wrong at any cosine or number of matched signals, even with both thresholds opened to zero. With
the RT check off, 287 matches on 170 rows were wrong. All but two are the right compound at the
wrong retention time (tails, split peaks and carry-over of the standards, for example tryptophan
at 3.3 and 4.6 min, gibberellic acid at five retention times between 5.5 and 7.5 min). Half of
them (145) score 0.7 or higher and 84 score 0.9 or higher, so no cosine threshold would remove
them. The other two are 3-coumaric and
p-coumaric acid matching each other's spectra. The standards cannot show how often an unrelated
compound in a plant extract matches at the same m/z and RT; that is the case the cosine and
matched-signal thresholds guard against, and a reason not to lower them.

**Features per expected ion.** 64 of the 72 matched expected ions are matched on one row and 8 on
two rows (among them the main ions of indole-3-acetic acid, rosmarinic acid and salicylic acid),
so the annotation names one feature per ion in almost every case.

### What we chose

Summed merging across samples, the 0.2 min RT check, and mzmine's defaults for everything else
(cosine 0.7, 4 matched signals). These settings annotate all 21 standards and give no wrong
annotations, so the annotation-based scores of the later sweeps rest on them. Template:
`config/templates/after_sweep1.mzbatch`.

## 6. Sweep 2: mass detection (MS1 noise factor)

### What the step does

An Orbitrap scan is a list of m/z values, each with an intensity. Mass detection decides, scan by
scan, which of those signals are real enough to keep; the result is a *mass list* per scan, and
every later step (chromatograms, peaks, features) is built only from mass lists. Our batch uses the
**"factor of lowest signal"** detector: in each scan it takes the lowest intensity (the
instrument's own floor, since Orbitrap data are already thresholded) and keeps every signal at
least **noise factor ×** that floor. A noise factor of 50 keeps anything 50× above the floor.

A signal dropped here never becomes a peak. Gap filling can still put a value on a feature later,
because it reads the raw scans, but only on features that exist, i.e. where the ion was kept and
detected in at least one other injection. So the noise factor sets how faint a compound can be
and still get a feature, and it is the main control on the size of the feature table.
mzmine docs: [mass detection](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_mass_detection/mass-detection.html).

### Parameters

The batch runs mass detection twice: once for MS1 scans (features) and once for MS/MS scans
(fragment spectra, used for annotation and networking only).

| Parameter | Our value | mzmine default | Swept? | What it does |
|---|---|---|---|---|
| Mass detector (MS1) | factor of lowest signal | factor of lowest signal | no | the other detectors need one absolute noise level for every scan; the factor adapts to each scan |
| **MS1 noise factor** | **50** (normal projects), **100** (large projects) | 100 | **yes** | the main control on detection and table size |
| Scan filter | MS level 1 | MS level 1 | no | — |
| MS/MS noise factor (second step) | 2.5 | 2.5 | no | fragment spectra only: changes annotation, not features |
| Denormalize fragment scans | true | true | no | fragment spectra only |

The MS/MS noise factor (2.5) is set much lower than the MS1 noise factor on purpose: we want to
keep as many MS/MS fragment signals as possible and pass them to SIRIUS, which uses the low
signals to estimate the noise level of each spectrum.

### Scale of the sweep

* **Values:** MS1 noise factor 5, 10, 25, 50, 100, 125, 150, 175, 200, 400, 800 and 1600 (12 runs).
* **Template:** the mzmine default batch with the annotation settings chosen in
  [Sweep 1](#5-sweep-1-annotation-spectral-library-search) (`config/templates/after_sweep1.mzbatch`),
  with only the noise factor changed. Every later step runs at its default, including gap filling
  and compound grouping, so the scores show what the table would look like at each value before
  the later steps are tuned.
* **Data:** 205 injections: 2 cocktails × 21 standards × 5 concentrations, about 20 injections per
  cocktail and concentration, plus 5 blanks.
* **Sweep:** `sweeps/sweep2_ms1_noise`, scored with `scripts/score_sweep.R`
  (`sweeps/sweep2_ms1_noise/results/score_summary.csv`, one row per run).

### Scores used here

This step is judged on recovery, explained signal and size ([section 2](#2-how-every-sweep-is-scored)),
with false detection as a side effect. In the tables below:

* **Recovery of the main ion** (Table 6.2): in each injection of the cocktail that contains the
  standard, the main ion is counted in the first of these that applies: **annotated, peak
  picking** (a value mzmine found itself, on an annotated feature); **annotated, gap filling** (a
  gap-filled value on an annotated feature); **detected, not annotated, peak picking** or **gap
  filling** (a value on a feature found only by m/z, within 10 ppm, and retention time, within
  0.5 min of the standard's expected retention time). Table 6.2 adds these from left to right, so
  the last group is everything found; the rest of the injections (100% minus the last group) are
  not detected. Each value is the % of injections, averaged over the 21 standards. Every
  injection of the cocktail is counted, including the few where a weak standard is barely in the
  raw data (emodin at C5), so C5 does not reach 100% at any value.
* **Annotated:** a feature is annotated as a standard when the spectral library search named the
  standard on that feature, or on another feature of the same compound group while no feature of
  that group is named as a different compound. This matters for the five standards whose main ion
  is the sodium adduct (abscisic, citric, gibberellic and rosmarinic acid, raffinose): a sodium
  adduct barely fragments, so it rarely matches the library itself and gets its name from the
  [M+H]+ or [M+NH4]+ in its group.
* **Standards annotated / found** (Table 6.1): a standard counts as **annotated** when, in at
  least half of its own-cocktail injections, its main ion has a value on an annotated feature
  (from peak picking or gap filling). It counts as **found by peak picking** when, in at least half
  of the injections, its main ion has a value mzmine found itself (annotated or not), and as
  **found with gap filling** when it has any value. Counted over all concentrations, and at C1
  (highest) and C5 (lowest) separately.
* **Expected ions** (Table 6.1): the 63 other ions of the standards in the truth list ([M+H]+ where
  it is not the main ion, other adducts, multimers, in-source fragments). An ion counts as found
  when it has a value in at least half of its standard's injections, by peak picking or with gap
  filling. *In the main ion's compound group* counts the ions whose feature is in the same compound
  group as the standard's main ion. Grouping itself is tuned in
  [Sweep 9](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping);
  here it only shows whether ions keep their features at all.
* **Features explained / signal explained** (Table 6.1): a feature is explained when it is one of
  the standards' main ions, expected ions or secondary peaks, or another feature in a standard's
  compound group. *Features explained* is their share of all features; *signal explained* is their
  share of the total signal, the summed peak area of all values mzmine detected in the cocktail
  injections. The rest is background, contaminants and noise.
* **Size:** the number of features and the run time of the whole batch (minutes, on the same
  machine, runs one after another).
* **Main ion found in the other cocktail** (Table 6.1, side effect): the main ion has a value
  (peak picking or gap filling, annotated or not) in injections of the other cocktail, which don't
  contain the standard. It is noise, background or carry-over turned into a value; % of the
  other cocktail's injections, averaged over the 21 standards. Most of it comes from gap filling.

### Results

**Table 6.1.** One row per noise factor.

<table>
<tr><th rowspan="2">MS1 noise factor</th><th colspan="4">Table size and explained signal</th><th colspan="2">Standards found, all concentrations (of 21)</th><th colspan="3">Standards found at C1 (of 21)</th><th colspan="3">Standards found at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Features explained</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th></tr>
<tr><td>5</td><td>47,613</td><td>1%</td><td>16%</td><td>9.7</td><td>19</td><td>21</td><td>19</td><td>20</td><td>21</td><td>18</td><td>15</td><td>19</td><td>38</td><td>50</td><td>15</td><td>39%</td></tr>
<tr><td>10</td><td>29,096</td><td>2%</td><td>17%</td><td>4.0</td><td>19</td><td>21</td><td>19</td><td>20</td><td>21</td><td>15</td><td>15</td><td>16</td><td>35</td><td>48</td><td>16</td><td>25%</td></tr>
<tr><td>25</td><td>14,213</td><td>2%</td><td>20%</td><td>1.8</td><td>18</td><td>21</td><td>18</td><td>20</td><td>21</td><td>14</td><td>15</td><td>16</td><td>21</td><td>41</td><td>17</td><td>14%</td></tr>
<tr><td><b>50 (chosen)</b></td><td>7,931</td><td>4%</td><td>23%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>9%</td></tr>
<tr><td><b>100 (large projects; default)</b></td><td>4,128</td><td>5%</td><td>25%</td><td>0.8</td><td>17</td><td>17</td><td>20</td><td>19</td><td>20</td><td>15</td><td>9</td><td>15</td><td>11</td><td>23</td><td>19</td><td>6%</td></tr>
<tr><td>125</td><td>3,388</td><td>5%</td><td>26%</td><td>0.8</td><td>16</td><td>17</td><td>19</td><td>19</td><td>20</td><td>14</td><td>10</td><td>14</td><td>11</td><td>18</td><td>18</td><td>6%</td></tr>
<tr><td>150</td><td>2,895</td><td>6%</td><td>29%</td><td>0.7</td><td>18</td><td>18</td><td>21</td><td>19</td><td>21</td><td>14</td><td>10</td><td>14</td><td>10</td><td>17</td><td>20</td><td>5%</td></tr>
<tr><td>175</td><td>2,504</td><td>6%</td><td>30%</td><td>0.7</td><td>17</td><td>18</td><td>20</td><td>18</td><td>21</td><td>14</td><td>9</td><td>14</td><td>10</td><td>17</td><td>22</td><td>4%</td></tr>
<tr><td>200</td><td>2,154</td><td>6%</td><td>28%</td><td>0.6</td><td>16</td><td>17</td><td>19</td><td>18</td><td>20</td><td>14</td><td>9</td><td>14</td><td>10</td><td>13</td><td>17</td><td>3%</td></tr>
<tr><td>400</td><td>1,115</td><td>8%</td><td>32%</td><td>0.5</td><td>17</td><td>17</td><td>18</td><td>17</td><td>19</td><td>9</td><td>8</td><td>9</td><td>5</td><td>11</td><td>13</td><td>2%</td></tr>
<tr><td>800</td><td>539</td><td>13%</td><td>40%</td><td>0.5</td><td>16</td><td>16</td><td>17</td><td>17</td><td>18</td><td>8</td><td>4</td><td>8</td><td>3</td><td>6</td><td>6</td><td>1%</td></tr>
<tr><td>1600</td><td>259</td><td>17%</td><td>40%</td><td>0.5</td><td>14</td><td>14</td><td>17</td><td>14</td><td>18</td><td>4</td><td>2</td><td>4</td><td>2</td><td>3</td><td>6</td><td>0%</td></tr>
</table>

**Table 6.2.** Main-ion recovery by concentration (C1 highest to C5 lowest), % of the standard's
own-cocktail injections, averaged over the 21 standards. Each group adds to the one before it.

<table>
<tr><th rowspan="2">MS1 noise factor</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td>5</td><td>79%</td><td>78%</td><td>77%</td><td>77%</td><td>67%</td><td>90%</td><td>88%</td><td>88%</td><td>89%</td><td>81%</td><td>100%</td><td>97%</td><td>98%</td><td>96%</td><td>87%</td><td>100%</td><td>97%</td><td>98%</td><td>98%</td><td>88%</td></tr>
<tr><td>10</td><td>79%</td><td>78%</td><td>77%</td><td>76%</td><td>67%</td><td>90%</td><td>89%</td><td>88%</td><td>86%</td><td>77%</td><td>100%</td><td>98%</td><td>98%</td><td>93%</td><td>83%</td><td>100%</td><td>98%</td><td>98%</td><td>93%</td><td>83%</td></tr>
<tr><td>25</td><td>76%</td><td>74%</td><td>70%</td><td>68%</td><td>59%</td><td>85%</td><td>84%</td><td>83%</td><td>76%</td><td>68%</td><td>99%</td><td>98%</td><td>96%</td><td>87%</td><td>78%</td><td>99%</td><td>98%</td><td>97%</td><td>87%</td><td>78%</td></tr>
<tr><td><b>50 (chosen)</b></td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td><b>100 (large projects; default)</b></td><td>85%</td><td>78%</td><td>70%</td><td>64%</td><td>49%</td><td>94%</td><td>91%</td><td>80%</td><td>75%</td><td>71%</td><td>95%</td><td>92%</td><td>81%</td><td>76%</td><td>71%</td><td>95%</td><td>92%</td><td>81%</td><td>76%</td><td>71%</td></tr>
<tr><td>125</td><td>80%</td><td>74%</td><td>71%</td><td>68%</td><td>49%</td><td>88%</td><td>83%</td><td>76%</td><td>73%</td><td>70%</td><td>93%</td><td>88%</td><td>77%</td><td>74%</td><td>70%</td><td>93%</td><td>88%</td><td>79%</td><td>75%</td><td>70%</td></tr>
<tr><td>150</td><td>83%</td><td>77%</td><td>73%</td><td>67%</td><td>46%</td><td>99%</td><td>93%</td><td>83%</td><td>77%</td><td>69%</td><td>99%</td><td>93%</td><td>83%</td><td>77%</td><td>69%</td><td>99%</td><td>93%</td><td>83%</td><td>77%</td><td>69%</td></tr>
<tr><td>175</td><td>79%</td><td>73%</td><td>72%</td><td>66%</td><td>44%</td><td>92%</td><td>86%</td><td>80%</td><td>75%</td><td>66%</td><td>97%</td><td>92%</td><td>81%</td><td>75%</td><td>66%</td><td>97%</td><td>92%</td><td>82%</td><td>76%</td><td>66%</td></tr>
<tr><td>200</td><td>78%</td><td>72%</td><td>71%</td><td>64%</td><td>43%</td><td>87%</td><td>82%</td><td>76%</td><td>73%</td><td>64%</td><td>92%</td><td>87%</td><td>77%</td><td>74%</td><td>64%</td><td>92%</td><td>87%</td><td>78%</td><td>74%</td><td>64%</td></tr>
<tr><td>400</td><td>73%</td><td>72%</td><td>67%</td><td>53%</td><td>35%</td><td>83%</td><td>83%</td><td>76%</td><td>69%</td><td>48%</td><td>89%</td><td>87%</td><td>77%</td><td>69%</td><td>48%</td><td>89%</td><td>88%</td><td>78%</td><td>69%</td><td>49%</td></tr>
<tr><td>800</td><td>70%</td><td>73%</td><td>63%</td><td>43%</td><td>22%</td><td>82%</td><td>80%</td><td>74%</td><td>61%</td><td>37%</td><td>86%</td><td>84%</td><td>74%</td><td>61%</td><td>38%</td><td>86%</td><td>85%</td><td>74%</td><td>61%</td><td>38%</td></tr>
<tr><td>1600</td><td>60%</td><td>59%</td><td>46%</td><td>32%</td><td>12%</td><td>79%</td><td>76%</td><td>67%</td><td>46%</td><td>25%</td><td>84%</td><td>77%</td><td>68%</td><td>46%</td><td>25%</td><td>84%</td><td>80%</td><td>68%</td><td>47%</td><td>25%</td></tr>
</table>

**Figure 6.1.** Raw EICs of each standard's main ion (grey: one line per injection; blue: average) with
the features mzmine made at that m/z (boxes: feature id, compound group G.., % of injections
detected, annotation). Panel titles give the standard's scores in that run. Click to enlarge.

<table>
<tr><th>Noise factor 50 (chosen)</th><th>Noise factor 25</th></tr>
<tr><td width="50%"><a href="sweeps/sweep2_ms1_noise/results/sweep2_ms1_noise_ms1nf50_eic_features.png"><img src="sweeps/sweep2_ms1_noise/results/sweep2_ms1_noise_ms1nf50_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep2_ms1_noise/results/sweep2_ms1_noise_ms1nf25_eic_features.png"><img src="sweeps/sweep2_ms1_noise/results/sweep2_ms1_noise_ms1nf25_eic_features.png" width="100%"></a></td></tr>
</table>

### Conclusions

* **5 and 10 make the table too large.** They give 47,613 and 29,096 features against 14,213 at
  25, only 1–2% of them explained, and the run takes 9.7 min at 5 against 1.8 min at 25; on the
  large plant datasets they would not run.
* **Peak picking alone cannot give a value in every sample.** To build a standard curve and
  compare a feature across all samples, every sample needs a value. Even at 5, peak picking finds
  the main ion in 72% of the C5 injections, against 88% once gap filling is counted, so gap
  filling is part of the design, not a fallback.
* **Gap filling fills the low end of the curves, on annotated features.** It adds 10–13 points
  of main-ion recovery on average at noise factors 5–100, almost all of it on annotated features;
  at 50 it takes annotated recovery at C5 from 60% to 76%. This is what lets a higher noise factor
  keep the curves.
* **Missing annotation is not why values are lost.** The values found but not annotated come from
  one to three standards whose main ion is the sodium adduct (citric acid at 50; also gibberellic
  acid at 5 and abscisic acid at 25), each one all or nothing: every injection is found, none is
  annotated, because the compound group lost the ion that carries the library match. Each such
  standard costs about 5 points of the average. This is a grouping problem, handled in
  [Sweep 9](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping).
* **Gap filling also rescues strong peaks at C1.** Peak picking made no peak for piperine,
  7-methoxycoumarin and dihydroxycoumarin in 4–5 of their 19 C1 injections, and gap filling
  recovered them at about full size (piperine: median area 6.3×10⁸ filled vs 6.6×10⁸ picked). The
  misses fall in the same injections (S2_C1_I22, I23, I30; S1_C1_I5–I8), so the cause is
  something about those runs or the resolver's handling of very wide peaks, not the noise factor.
  It is examined in [Sweep 4](#8-sweep-4-local-minimum-resolver).
* **Gap filling also puts values where the standard is absent.** At 50 the main ion has a value
  in 9% of the other cocktail's injections, 5 points from peak picking and 4 from gap filling (at
  5: 39%, 29 of them from gap filling). These are probably small background values; they are
  checked in the [gap-filling sweep](#11-sweep-7-gap-filling) and are not used to choose the
  noise factor.
* **With gap filling, 50 recovers nearly as much as 25 with half the features.** Main-ion recovery is
  within 5 points at every concentration (the largest gap is at C3, 92% vs 97%), 19 standards are
  annotated (18 at 25), and the table has 44% fewer features (7,931 vs 14,213) with more of its
  signal explained (23% vs 20%).
* **For large datasets, 100 cuts the features without compromising recovery too much.** It
  halves the table again (4,128 features vs 7,931 at 50). Recovery drops a little at every
  concentration (C1 95% vs 99% at 50, C5 71% vs 76%), 17 standards are annotated (19 at 50), and
  only 9 standards are found at C5 by peak picking (12 at 50), so more curves depend on gap
  filling at the low end.
* **Above 100 there is little left to gain.** The run already takes under a minute at 100, while
  recovery at C5 keeps falling: 71% at 100, 64% at 200, 25% at 1600.

### What we chose

* **Normal-sized projects: MS1 noise factor 50.** It keeps every standard at C1 and nearly all of
  the recovery of 25 at C2–C5 once gap filling is counted, with half the features and more of
  the signal explained. Saved in `config/templates/after_sweep2.mzbatch`, the template for the
  next sweep.
* **Large projects (memory-limited): MS1 noise factor 100, the mzmine default.** It halves the
  number of features again compared with 50, at the cost of 2 annotated standards and more
  reliance on gap filling at C3–C5.

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R"); make_sweep("config/templates/after_sweep1.mzbatch", "sweep2_ms1_noise", data.frame(ms1_noise_factor = c(5, 10, 25, 50, 100, 125, 150, 175, 200, 400, 800, 1600)))'
python3 scripts/run_sweep.py sweeps/sweep2_ms1_noise --no-score
Rscript scripts/score_sweep.R sweeps/sweep2_ms1_noise
```

## 7. Sweep 3: chromatogram builder

### What the step does

The chromatogram builder turns the mass lists from mass detection into ion traces (EICs). It
walks through the MS1 scans in order; each signal in a scan is added to an existing trace if its
m/z is within the **scan-to-scan m/z tolerance** of that trace, and otherwise starts a new trace.
A trace is kept if it has at least the **minimum consecutive scans** above the **minimum
intensity for consecutive scans**, and its apex reaches the **minimum absolute height**.

It does **not** separate peaks in time: a standard and a secondary peak at the same m/z end up
in the same trace, and the resolver ([Sweep 4](#8-sweep-4-local-minimum-resolver)) cuts it into
peaks. What the builder can get wrong is the m/z dimension, in two ways:

* **Splitting:** if the tolerance is narrower than the scan-to-scan jitter of an ion's m/z, the
  ion's scans do not all fit in one trace. It breaks into two traces at almost the same m/z,
  which become duplicate features, or into short pieces that fail the minimum-scans rule.
* **Merging:** if the tolerance is wide enough to take in a different ion that elutes at the same
  time, the two ions are joined into one trace and their signal is added together.

The minimum scans and minimum height decide which traces are too short or too small to keep, so
they act on detection and on the size of the table.
mzmine docs: [chromatogram builder](https://mzmine.github.io/mzmine_documentation/latest/module_docs/lc-ms_featdet/featdet_adap_chromatogram_builder/adap-chromatogram-builder.html).

### Parameters

| Parameter | Our value | mzmine default | Swept? | What it does |
|---|---|---|---|---|
| **m/z tolerance (scan-to-scan)** | 15 ppm or 0.003 Da | 15 ppm or 0.003 Da | **yes** | how far the m/z may move between scans and still be the same trace; mzmine uses the larger of the two, so at our main ions (m/z 139–527) it is 15–22 ppm |
| **Minimum consecutive scans** | 4 | 4 | **yes** | how many scans in a row a trace needs |
| Minimum intensity for consecutive scans | 1×10⁴ | 1×10⁴ | no | the intensity those consecutive scans must reach |
| **Minimum absolute height** | 5×10⁴ | 5×10⁴ | **yes** | the lowest apex a trace may have |

Minimum scans and minimum height exist in both the builder and the resolver. They are changed in
both together; otherwise the resolver's value would still apply.

### What the default run shows

We measured the 21 main ions in the noise-50 run of Sweep 2 (= this sweep's default), using the
per-injection m/z range, RT range and height that mzmine records for each picked peak (1,673
peaks). One MS1 scan every 0.74 s.

| What the builder acts on | Median | 95% of peaks within | Extreme | Tested range |
|---|---|---|---|---|
| m/z spread across the scans of one peak | 1.2 ppm | 2.1 ppm | 13.5 ppm (3 peaks > 5 ppm) | 5–15 ppm |
| Nearest co-eluting expected ion of another m/z | — | — | 0.93 Da | 5–15 ppm |
| Scans per peak | 50 (C1), 17 (C5) | ≥ 9 scans (C5) | 7 scans (10 peaks < 8) | 2–8 scans |
| Peak height | 4.9×10⁶ (C5) | ≥ 7.1×10⁵ (C5) | 2.5×10⁵ | 1×10⁴–1×10⁵ |
| Mass error vs theoretical (for later steps) | −0.8 ppm | ±3.7 ppm | −4.9 to +3.3 ppm | — |

![Mass error and scan-to-scan m/z spread of the 21 main ions](docs/chrom_builder/main_ion_ppm.png)

* The few peaks spreading > 5 ppm are lariciresinol's fragment (m/z 219.1) at C4–C5.
* At noise 50 almost nothing below 1×10⁵ survives mass detection (10 of 135,839 picked peaks).
* The −4 ppm points are injections I20–I21 in both cocktails (a calibration offset in that
  block), not particular compounds. The builder only compares scans within one injection, so
  this matters for alignment and gap filling, not here.

### Predictions

From these numbers, before running the sweep:

* **m/z tolerance:** 10 and 15 ppm same as the default; 5 ppm splits at most a few
  low-concentration lariciresinol traces. No tolerance tested can merge two of our ions (the
  closest co-eluting pair is 0.93 Da apart).
* **Minimum consecutive scans:** 2–6 lose no main ion; 8 puts the 10 peaks that span 7 scans at
  risk (rosmarinic acid and raffinose at C5, emodin).
* **Minimum height:** no effect between 1×10⁴ and 1×10⁵ (about 2 features).

### Scale of the sweep

* **Values:** one default run, then each setting changed on its own: m/z tolerance 5, 10 and
  15 ppm with the Da floor set to 0.0001 so that ppm decides; minimum consecutive scans 2, 6 and 8;
  minimum absolute height 1×10⁴, 2.5×10⁴ and 1×10⁵ (10 runs).
* **Template:** `config/templates/after_sweep2.mzbatch` (noise factor 50), everything else at its
  default.
* **Sweep:** `sweeps/sweep3_chromatogram_builder`, scored with `scripts/score_sweep.R`.

### Scores used here

The same recovery, size and explained-signal scores as [Sweep 2](#6-sweep-2-mass-detection-ms1-noise-factor),
plus the first use of duplicate features, because splitting and merging are what the builder can
get wrong:

* **Truth-list clusters** (Table 7.1): the truth list's main ions, expected ions and secondary
  peaks, merged where they share an m/z and retention time (100 clusters). Every feature at a
  cluster's m/z is assigned to the nearest cluster in retention time. **Duplicate features**: the
  extra features beyond one per cluster. **Merged into a neighbour**: the cluster has no feature of
  its own and lies inside the retention-time range of a feature assigned to a neighbouring
  cluster at the same m/z. **No feature**: the cluster has no feature at all (merged ones
  included).

### Results

**Table 7.1.** One row per run; the default is the noise-50 run of Sweep 2.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td><b>Default (15 ppm / 0.003 Da, 4 scans, 5×10⁴)</b></td><td>7,931</td><td>23%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>m/z 10 ppm</td><td>7,945</td><td>23%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>19</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>m/z 15 ppm (no Da floor)</td><td>7,935</td><td>23%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>m/z 5 ppm</td><td>7,848</td><td>21%</td><td>1.3</td><td>18</td><td>19</td><td>19</td><td>20</td><td>20</td><td>15</td><td>12</td><td>15</td><td>15</td><td>30</td><td>17</td><td>17</td><td>7</td><td>23</td><td>9%</td></tr>
<tr><td>Min scans 2</td><td>7,930</td><td>23%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Min scans 6</td><td>7,703</td><td>21%</td><td>1.2</td><td>18</td><td>19</td><td>19</td><td>20</td><td>20</td><td>15</td><td>12</td><td>15</td><td>14</td><td>30</td><td>16</td><td>17</td><td>7</td><td>23</td><td>9%</td></tr>
<tr><td>Min scans 8</td><td>6,775</td><td>23%</td><td>1</td><td>18</td><td>19</td><td>19</td><td>20</td><td>20</td><td>15</td><td>13</td><td>15</td><td>15</td><td>31</td><td>19</td><td>17</td><td>7</td><td>23</td><td>9%</td></tr>
<tr><td>Min height 1×10⁴</td><td>7,931</td><td>23%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Min height 2.5×10⁴</td><td>7,931</td><td>23%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Min height 1×10⁵</td><td>7,929</td><td>23%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
</table>

**Table 7.2.** Main-ion recovery by concentration, % of the standard's own-cocktail injections,
averaged over the 21 standards; cumulative from left to right, as Table 6.2.

<table>
<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td><b>Default (15 ppm / 0.003 Da, 4 scans, 5×10⁴)</b></td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>m/z 10 ppm</td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>m/z 15 ppm (no Da floor)</td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>m/z 5 ppm</td><td>83%</td><td>80%</td><td>73%</td><td>71%</td><td>60%</td><td>90%</td><td>89%</td><td>83%</td><td>78%</td><td>73%</td><td>95%</td><td>95%</td><td>86%</td><td>80%</td><td>74%</td><td>95%</td><td>95%</td><td>88%</td><td>80%</td><td>74%</td></tr>
<tr><td>Min scans 2</td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Min scans 6</td><td>83%</td><td>80%</td><td>73%</td><td>72%</td><td>60%</td><td>90%</td><td>89%</td><td>83%</td><td>78%</td><td>73%</td><td>95%</td><td>95%</td><td>86%</td><td>80%</td><td>74%</td><td>95%</td><td>95%</td><td>88%</td><td>80%</td><td>74%</td></tr>
<tr><td>Min scans 8</td><td>83%</td><td>79%</td><td>72%</td><td>71%</td><td>60%</td><td>89%</td><td>88%</td><td>82%</td><td>78%</td><td>73%</td><td>94%</td><td>94%</td><td>85%</td><td>80%</td><td>74%</td><td>94%</td><td>94%</td><td>88%</td><td>80%</td><td>74%</td></tr>
<tr><td>Min height 1×10⁴</td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Min height 2.5×10⁴</td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Min height 1×10⁵</td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
</table>

**Figure 7.1.** As Figure 6.1, for the default and the 5 ppm run. In the 5 ppm run 3-coumaric acid
(6.04 min) has no feature of its own: p-coumaric acid's feature covers it. Click to enlarge.

<table>
<tr><th>Default (15 ppm / 0.003 Da)</th><th>5 ppm</th></tr>
<tr><td width="50%"><a href="sweeps/sweep3_chromatogram_builder/results/sweep3_chromatogram_builder_default_eic_features.png"><img src="sweeps/sweep3_chromatogram_builder/results/sweep3_chromatogram_builder_default_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep3_chromatogram_builder/results/sweep3_chromatogram_builder_ppm5_eic_features.png"><img src="sweeps/sweep3_chromatogram_builder/results/sweep3_chromatogram_builder_ppm5_eic_features.png" width="100%"></a></td></tr>
</table>

### Conclusions

* **Minimum height does nothing at noise 50, as predicted.** 1×10⁴ to 1×10⁵ give the same table
  within 2 features and the same scores: mass detection has already removed everything that low.
* **10 and 15 ppm give the default result, as predicted.** Features differ by 14 at most and every
  score is the same.
* **No setting merges two different ions.** Every merged cluster in every run is a peak at the same
  m/z next to it in time (gallic, gibberellic, salicylic, coumaric and rosmarinic acid), which is
  the resolver's job, not the builder's.
* **5 ppm splits lariciresinol's weak traces, as predicted.** Its main ion is picked in 85% of the
  C5 injections instead of 100%; gap filling recovers the rest.
* **Minimum scans 8 cuts the narrowest peaks, as predicted, and 15% of the features.** Raffinose
  at C5 is picked in 30% of injections instead of 45%, and caffeine and emodin lose one injection
  each at C1–C2. The table loses 1,156 features (7,931 → 6,775) with the same share of the signal
  explained (23%), so they are short background traces.
* **The surprise: 5 ppm, minimum scans 6 and minimum scans 8 all lose 3-coumaric acid.** It elutes
  0.23 min after p-coumaric acid at the same m/z, and even in the default run the resolver gives it
  its own peak in only 23 of 80 injections at C1–C4; in the rest p-coumaric acid's peak runs
  through it (Figure 7.1). Any small change to the trace tips that split, and the separate feature
  disappears. This costs 4 points of recovery at C1–C4 (C1 99% → 95%) and 3 more merged clusters,
  and it is a resolver problem, examined in [Sweep 4](#8-sweep-4-local-minimum-resolver).

### What we chose

**Keep all builder defaults** (15 ppm / 0.003 Da, minimum consecutive scans 4, minimum height
5×10⁴). No setting improved recovery, and the ones that changed the table did so through the
fragile 3-coumaric split. Minimum scans 8 removes 15% of the features at little cost apart from
3-coumaric acid; it is worth testing again once the resolver separates the coumaric acids
reliably. Template: `config/templates/after_sweep3.mzbatch` (the same as `after_sweep2.mzbatch`).

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
d <- data.frame(chrom_mz_tol_ppm = 15, chrom_mz_tol_abs = 0.003, chrom_min_consec_scans = 4,
                resolver_min_scans = 4, chrom_min_height = 5e4, resolver_min_height = 5e4)
g <- d[rep(1, 10), ]
g$chrom_mz_tol_ppm[2:4] <- c(5, 10, 15); g$chrom_mz_tol_abs[2:4] <- 1e-4
g$chrom_min_consec_scans[5:7] <- g$resolver_min_scans[5:7] <- c(2, 6, 8)
g$chrom_min_height[8:10] <- g$resolver_min_height[8:10] <- c(1e4, 2.5e4, 1e5)
make_sweep("config/templates/after_sweep2.mzbatch", "sweep3_chromatogram_builder", g,
           labels = c("default", "ppm5", "ppm10", "ppm15", "minscans2", "minscans6", "minscans8",
                      "height1e4", "height2p5e4", "height1e5"))'
python3 scripts/run_sweep.py sweeps/sweep3_chromatogram_builder --no-score
Rscript scripts/score_sweep.R sweeps/sweep3_chromatogram_builder
Rscript scripts/plot_eic_features.R --run_dir=mzmine_out/sweeps/sweep3_chromatogram_builder/sweep3_chromatogram_builder_default
Rscript scripts/sweep_tables_html.R sweeps/sweep3_chromatogram_builder "default=Default" "ppm5=m/z 5 ppm"   # etc.
```

The data figure and numbers before the sweep: `scripts/chrom_builder_ppm.R`.

## 8. Sweep 4: local minimum resolver

### What the step does

The resolver cuts each ion trace from the chromatogram builder into peaks, at the valleys between
humps; each peak becomes a feature in that injection. This is where a standard and a secondary
peak at the same m/z are kept apart or merged into one peak, and where a broad peak can be lost
altogether. Its errors are easiest to see on the EICs (Figures 8.1–8.2): a box that spans two
humps is a merge, two boxes on one hump a split, and a hump without a box a lost peak.
mzmine docs: [local minimum resolver](https://mzmine.github.io/mzmine_documentation/latest/module_docs/featdet_resolver_local_minimum/local-minimum-resolver.html).

### Parameters

| Parameter | Our value | mzmine default | Swept? | What it does |
|---|---|---|---|---|
| **Minimum search range RT** | 0.2 min | 0.2 min | **yes** | a valley must be the lowest point within this window to be a cut; smaller = closer peaks are kept apart |
| **Min ratio of peak top/edge** | 2.5 | 2.5 | **yes** | how much higher the apex must be than the peak's edges; lower = smaller humps count as peaks |
| **Chromatographic threshold** | 0.9 | 0.9 | **yes** | the share of the trace's lowest points treated as baseline before looking for peaks |
| **Peak duration range (max)** | 1.51 min | 1.51 min | **yes** | peaks longer than this are dropped, not trimmed |
| Minimum absolute height | 5×10⁴ | 5×10⁴ | no | swept with the builder ([Sweep 3](#7-sweep-3-chromatogram-builder)) |
| Minimum scans | 4 | 4 | no | swept with the builder |
| Minimum relative height | 0 | 0 | no | — |

### What the default run shows

The default run (Sweep 3's default, Figure 7.1 left) has three kinds of resolver errors:

* **Neighbours merged in time.** Five truth-list peaks have no feature of their own because a
  neighbour's feature at the same m/z covers them: 3-coumaric acid (6.04 min), which has its own
  peak in only 23 of 80 injections at C1–C4, gibberellic acid's secondary peaks at 5.91 and 6.99
  min, salicylic acid's neighbour at 6.90 min and gallic acid's at 1.51 min.
* **Broad peaks lost at C1.** The longest main-ion peaks at C1 are piperine, 7-methoxycoumarin
  and L-tryptophan, with a median duration of 1.39–1.42 min and a maximum of 1.50–1.53 min, right
  at the 1.51 min limit. They are also the standards that gap filling rescues at C1 (piperine and
  7-methoxycoumarin in 5 of 19 injections, tryptophan in 2): the injections where the peak ran
  past 1.51 min have no peak at all.
* **Duplicates.** 21 clusters have two features, most of them adducts and multimers of strong
  standards (tryptophan, abscisic acid, rosmarinic acid, gibberellic acid); whether these are
  split peaks or alignment splits is checked on the figures.

### Predictions

* **Search range 0.1 (or 0.05) separates 3-coumaric acid** from p-coumaric acid (0.23 min apart)
  and some of the other merged neighbours; 0.3 merges more.
* **Peak duration 2.0 recovers the broad C1 peaks** of piperine, 7-methoxycoumarin and tryptophan
  by peak picking instead of gap filling; 1.0 loses many more.
* **Top/edge and chromatographic threshold** change how small a hump counts as a peak, so they
  should change the number of features more than the standards.

### Scale of the sweep

* **Values:** one default run, then each setting changed on its own: search range 0.05, 0.1 and
  0.3 min; top/edge 2 and 3; chromatographic threshold 0.8 and 0.95; maximum peak duration 1.0,
  2.0 and 3.0 min; and the old choice, search range 0.1 with maximum duration 2.0 (12 runs).
* **Template:** `config/templates/after_sweep3.mzbatch`, everything else at its default.
* **Sweep:** `sweeps/sweep4_resolver`, scored with `scripts/score_sweep.R`; same scores and table
  layout as [Sweep 3](#7-sweep-3-chromatogram-builder) (truth-list clusters are defined there).

### Results

**Table 8.1.** One row per run; the default is the default of Sweep 3.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td><b>Default (range 0.2, top/edge 2.5, threshold 0.9, max 1.51 min)</b></td><td>7,931</td><td>23%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Search range 0.05</td><td>8,045</td><td>24%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>32</td><td>21</td><td>25</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Search range 0.1</td><td>8,033</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>32</td><td>17</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Search range 0.3</td><td>7,945</td><td>22%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>30</td><td>17</td><td>21</td><td>5</td><td>21</td><td>9%</td></tr>
<tr><td>Top/edge 2</td><td>10,214</td><td>22%</td><td>1.2</td><td>18</td><td>20</td><td>19</td><td>20</td><td>21</td><td>14</td><td>14</td><td>15</td><td>18</td><td>33</td><td>18</td><td>25</td><td>4</td><td>18</td><td>9%</td></tr>
<tr><td>Top/edge 3</td><td>6,552</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>11</td><td>15</td><td>15</td><td>30</td><td>16</td><td>19</td><td>5</td><td>23</td><td>9%</td></tr>
<tr><td>Threshold 0.8</td><td>8,000</td><td>16%</td><td>1.2</td><td>18</td><td>19</td><td>19</td><td>16</td><td>20</td><td>15</td><td>13</td><td>15</td><td>15</td><td>30</td><td>16</td><td>19</td><td>8</td><td>24</td><td>9%</td></tr>
<tr><td>Threshold 0.95</td><td>7,607</td><td>25%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>19</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>18</td><td>19</td><td>3</td><td>20</td><td>9%</td></tr>
<tr><td>Max duration 1.0</td><td>7,937</td><td>14%</td><td>1.2</td><td>19</td><td>20</td><td>21</td><td>14</td><td>21</td><td>15</td><td>12</td><td>15</td><td>14</td><td>31</td><td>17</td><td>20</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Max duration 2.0</td><td>7,929</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>21</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Max duration 3.0</td><td>7,930</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>21</td><td>21</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Search range 0.1 + max duration 2.0</td><td>8,031</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>32</td><td>20</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
</table>

**Table 8.2.** Main-ion recovery by concentration, % of the standard's own-cocktail injections,
averaged over the 21 standards; cumulative from left to right, as Table 6.2.

<table>
<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td><b>Default (range 0.2, top/edge 2.5, threshold 0.9, max 1.51 min)</b></td><td>83%</td><td>81%</td><td>74%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Search range 0.05</td><td>89%</td><td>89%</td><td>79%</td><td>74%</td><td>61%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Search range 0.1</td><td>88%</td><td>87%</td><td>78%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Search range 0.3</td><td>80%</td><td>77%</td><td>72%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Top/edge 2</td><td>80%</td><td>79%</td><td>71%</td><td>71%</td><td>60%</td><td>90%</td><td>88%</td><td>82%</td><td>77%</td><td>71%</td><td>99%</td><td>98%</td><td>91%</td><td>83%</td><td>74%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Top/edge 3</td><td>81%</td><td>79%</td><td>74%</td><td>70%</td><td>56%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Threshold 0.8</td><td>65%</td><td>70%</td><td>68%</td><td>72%</td><td>59%</td><td>87%</td><td>87%</td><td>82%</td><td>78%</td><td>73%</td><td>92%</td><td>92%</td><td>85%</td><td>80%</td><td>74%</td><td>94%</td><td>94%</td><td>87%</td><td>80%</td><td>74%</td></tr>
<tr><td>Threshold 0.95</td><td>84%</td><td>84%</td><td>77%</td><td>73%</td><td>59%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Max duration 1.0</td><td>60%</td><td>64%</td><td>61%</td><td>68%</td><td>59%</td><td>95%</td><td>95%</td><td>90%</td><td>82%</td><td>76%</td><td>96%</td><td>96%</td><td>90%</td><td>83%</td><td>76%</td><td>98%</td><td>98%</td><td>91%</td><td>83%</td><td>76%</td></tr>
<tr><td>Max duration 2.0</td><td>86%</td><td>85%</td><td>77%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Max duration 3.0</td><td>86%</td><td>85%</td><td>77%</td><td>73%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Search range 0.1 + max duration 2.0</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
</table>

**Figure 8.1.** As Figure 6.1, for the default and the chosen settings (search range 0.1, maximum
peak duration 2.0). Compare p- and 3-coumaric acid, rosmarinic acid (the shoulder at 6.9 min),
piperine and 7-methoxycoumarin, and citric acid. Every run's figure is in
`sweeps/sweep4_resolver/results/<run>_eic_features.png`. Click to enlarge.

<table>
<tr><th>Default (search range 0.2, max duration 1.51 min)</th><th>Chosen (search range 0.1, max duration 2.0 min)</th></tr>
<tr><td width="50%"><a href="sweeps/sweep4_resolver/results/sweep4_resolver_default_eic_features.png"><img src="sweeps/sweep4_resolver/results/sweep4_resolver_default_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep4_resolver/results/sweep4_resolver_range0p1_dur2_eic_features.png"><img src="sweeps/sweep4_resolver/results/sweep4_resolver_range0p1_dur2_eic_features.png" width="100%"></a></td></tr>
</table>

### Conclusions

* **Search range 0.1 separates close neighbours, as predicted.** 3-coumaric acid gets its own
  feature in 56% of its injections instead of 23%, the rosmarinic acid shoulder at 6.9 min in 66%
  instead of 12%, and gibberellic acid's secondary peak at 6.99 min is no longer merged.
  Annotated peak picking of the main ion rises at C1–C3 (C1 83% → 88%) for about 100 more features.
* **It also cuts long tails, which helps the broad peaks.** With the tail cut off, more C1 peaks
  stay under the 1.51 min limit: piperine and 7-methoxycoumarin are picked in 90% of their C1
  injections instead of 74%, dihydroxycoumarin in 95% instead of 74%.
* **It splits one peak.** Citric acid's sodium adduct now has two features, and the rosmarinic
  acid adducts gain a third (their shoulder, which the truth list lists only for the main ion), so
  duplicate features rise from 21 to 24.
* **0.05 is no better than 0.1.** It gives the same recovery and one more duplicate; 0.3 merges
  more (annotated peak picking at C1 80%).
* **Maximum duration 2.0 recovers the broad C1 peaks, as predicted.** Piperine and
  7-methoxycoumarin are picked in all 19 C1 injections instead of 14, formononetin, abscisic acid
  and nerolidol in all of theirs; nothing else changes and the table is the same size. 3.0 gives
  exactly the same result. 1.0 loses the broad peaks at every concentration (annotated peak
  picking at C1 60%; caffeine, tryptophan and phenylalanine almost never picked at C1).
* **Together, search range 0.1 and duration 2.0 add up.** Annotated peak picking at C1 is 89%
  (83% at the default), 20 expected ions are in their main ion's compound group instead of 18, and
  the table has 100 more features (8,031).
* **Top/edge and chromatographic threshold should stay at the default.** Top/edge 2 adds 29% more
  features (10,214) and lowers annotated recovery; top/edge 3 removes 17% (6,552) but loses
  peak picking at C5 (60% → 56%). Threshold 0.8 loses the main ion of tryptophan, phenylalanine and
  3-coumaric acid at C1 and explains only 16% of the signal; 0.95 changes little.
* **Still not resolved:** gallic acid's neighbour at 1.51 min, gibberellic acid's secondary peak at
  5.91 min and salicylic acid's neighbour at 6.90 min stay merged at the chosen settings, and 3-coumaric
  acid still lacks its own peak in 44% of its injections, where gap filling supplies the value.

### What we chose

**Search range 0.1 min and maximum peak duration 2.0 min; top/edge 2.5 and chromatographic
threshold 0.9 stay at the default.** Both changes have clear evidence on the standards and cost
about 100 features (1%). Template: `config/templates/after_sweep4.mzbatch`.

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
d <- data.frame(resolver_search_range = 0.2, resolver_top_edge = 2.5, resolver_chrom_threshold = 0.9,
                resolver_max_duration = 1.51)
g <- d[rep(1, 12), ]
g$resolver_search_range[2:4] <- c(0.05, 0.1, 0.3); g$resolver_top_edge[5:6] <- c(2, 3)
g$resolver_chrom_threshold[7:8] <- c(0.8, 0.95); g$resolver_max_duration[9:11] <- c(1, 2, 3)
g$resolver_search_range[12] <- 0.1; g$resolver_max_duration[12] <- 2
make_sweep("config/templates/after_sweep3.mzbatch", "sweep4_resolver", g,
           labels = c("default", "range0p05", "range0p1", "range0p3", "topedge2", "topedge3",
                      "thresh0p8", "thresh0p95", "dur1", "dur2", "dur3", "range0p1_dur2"))'
python3 scripts/run_sweep.py sweeps/sweep4_resolver --no-score
Rscript scripts/score_sweep.R sweeps/sweep4_resolver
for d in mzmine_out/sweeps/sweep4_resolver/sweep4_resolver_*/; do Rscript scripts/plot_eic_features.R --run_dir=${d%/}; done
```

## 9. Sweep 5: alignment (Join aligner)

### What the step does

The Join aligner builds the feature table: it puts the peaks of all injections that belong
together on one row, matching them by m/z and RT. We run it without RT correction, so the **RT
tolerance** has to absorb the drift between injections. Too tight, and a compound whose RT drifts
is split over several rows (early injections on one, late ones on another). Too loose, and two
different peaks at the same m/z share a row, and which row gets which peak can flip between
injections. A split can be repaired afterwards by summing the rows; a mixed row cannot.
mzmine docs: [Join aligner](https://mzmine.github.io/mzmine_documentation/latest/module_docs/align_join_aligner/join_aligner.html).

### Parameters

| Parameter | Our value | mzmine default | Swept? | What it does |
|---|---|---|---|---|
| **RT tolerance** | 0.5 min | 0.5 min | **yes** | how far apart in RT two peaks may be and still share a row |
| **Compare spectra similarity** | off | off | **yes** | also require matching MS/MS spectra (weighted cosine ≥ 0.7) before peaks share a row |
| **m/z tolerance** | **10 ppm / 0.0015 Da** | 5 ppm / 0.0015 Da | **yes** | how far a peak's m/z may be from the row's; mzmine uses the larger of the two values (10 ppm above m/z 150) |
| Weight for m/z / RT | 3 / 1 | 3 / 1 | no | how a peak picks between candidate rows |

### What the default run shows

How far each standard's peak drifts between injections, from the apex of its raw EIC in each
injection (95% of injections within ± this of the standard's median RT):

| Standard | 95% of injections within | Full range |
|---|---|---|
| L-tryptophan | ± 0.47 min | 0.75 min |
| Salicylic acid | ± 0.33 min (inflated by neighbours 0.17 and 0.32 min away) | 0.50 min |
| Gallic acid, citric acid, piperine, phenylalanine | ± 0.15–0.18 min | 0.28–0.54 min |
| The other 15 standards (median of all 21) | ± 0.08 min | — |

L-tryptophan drifts six times more than a typical standard, in blocks of injections (I4–I7 and
I28 elute 0.2–0.4 min late; see [Sweep 1](#5-sweep-1-annotation-spectral-library-search)). At the
default 0.5 min it is the one standard split by alignment: its [M+H]+, [M+Na]+ and [M−H+2Na]+
each sit on two rows (Figure 9.1). The other duplicate features at the default are adducts of
strong standards and the split peaks the resolver introduced (citric acid, the rosmarinic acid
shoulder).

**m/z drift.** The same for m/z: how far each main ion's m/z moves between injections, from the
picked peaks of the noise-50 run (the data behind the Sweep 3 figure). A typical standard moves
± 3 ppm (95% of injections), over a full range of about 6.6 ppm. Almost all of it is a calibration
offset of the whole injection, shared by every ion: after subtracting each injection's offset
(the median mass error of the main ions in it), each standard moves only ± 0.4 ppm (at most
± 0.7). The offset follows the injection number, not the concentration or the cocktail: it
wanders between about −2 and +1 ppm and drops to −2.5 to −4.4 ppm in I19–I21 (Figure 9.0). The
injection number is the run batch (I4 = April 2025 to I30 = October 2026); I19–I21 ran from
18 May to 17 June 2026.

![m/z drift between injections](docs/alignment/mz_drift.png)

**Figure 9.0.** Left: each injection's calibration offset by injection number (grey: I19–I21).
Right: each standard's m/z deviation from its own median across injections, as measured and after
subtracting the injection's offset. `scripts/mz_drift.R`.

### Predictions

* **0.75 or 1.0 put tryptophan on one row** (3 fewer duplicates) but start mixing same-m/z
  neighbours that are 0.2–0.4 min apart: p- and 3-coumaric acid (0.23 min), the coumaric peaks at
  6.39 and 6.58 min, gibberellic acid's secondary peaks, salicylic acid's neighbours.
* **0.2 and 0.3 split more drifting compounds** (more duplicates and more features) and do not
  separate anything the resolver has not already separated.
* **MS/MS similarity** splits rows where a peak has no or a weak MS/MS spectrum in some injections
  (MS/MS is data-dependent), so it adds features rather than fixing mixing.
* **m/z tolerance:** peaks of one ion differ by up to about 7 ppm between injections (the
  offset block against the rest), and by 3–5 ppm from the row's average m/z. At 5 ppm the
  I19–I21 injections sit at the edge, so some of their peaks should start their own rows; 10 ppm
  should hold every injection on one row, and only ions closer than 10 ppm could be mixed.

### Scores used here

The same tables as [Sweep 3](#7-sweep-3-chromatogram-builder) (recovery, size, truth-list
clusters), plus a check that covers all features, not only the standards:

* **Same-mass row pairs** (Table 9.3, `scripts/classify_pairs.R`): every pair of rows with the
  same m/z (5 ppm) within 0.5 min of each other, sorted by where each row's detected peaks sit
  injection by injection. **Separate peaks**: two real peaks, each always on its own row
  (correct). **Drift split**: one compound, early injections on one row and late ones on the
  other (the rows are almost never detected in the same injection). **Duplicate**: one peak on two
  rows at the same RT. **Swapped peaks**: two real peaks, but which row gets which flips between
  injections, so both rows are mixtures. **Unclear**: mostly rows detected in only a few
  injections.

### Scale of the sweep

* **Values:** RT tolerance 0.2, 0.3, 0.5 (default), 0.75 and 1.0 min; and MS/MS similarity on
  (cosine 0.7) at 0.5 min (6 runs). Then the m/z tolerance at RT 0.5: 3, 5, 10 and 20 ppm, the
  default and 10 ppm / 0.0015 Da (6 runs, `sweeps/sweep5b_alignment_mz`).
* **Template:** `config/templates/after_sweep4.mzbatch`, everything else at its default.
* **Sweep:** `sweeps/sweep5_alignment`, scored with `scripts/score_sweep.R`.

### Results

**Table 9.1.** One row per run; the default is the chosen setting of Sweep 4.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td>RT tolerance 0.2</td><td>9,735</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>21</td><td>20</td><td>21</td><td>15</td><td>13</td><td>15</td><td>17</td><td>33</td><td>23</td><td>60</td><td>1</td><td>17</td><td>9%</td></tr>
<tr><td>RT tolerance 0.3</td><td>8,882</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>13</td><td>15</td><td>17</td><td>32</td><td>25</td><td>40</td><td>2</td><td>18</td><td>9%</td></tr>
<tr><td><b>RT tolerance 0.5 (default)</b></td><td>8,031</td><td>24%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>32</td><td>20</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>RT tolerance 0.75</td><td>7,603</td><td>25%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>31</td><td>20</td><td>16</td><td>7</td><td>23</td><td>9%</td></tr>
<tr><td>RT tolerance 1.0</td><td>7,429</td><td>25%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>14</td><td>31</td><td>22</td><td>17</td><td>7</td><td>23</td><td>9%</td></tr>
<tr><td>0.5 + MS/MS similarity</td><td>9,747</td><td>24%</td><td>2.8</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>33</td><td>20</td><td>28</td><td>3</td><td>19</td><td>9%</td></tr>
</table>

**Table 9.2.** Main-ion recovery by concentration, % of the standard's own-cocktail injections,
averaged over the 21 standards; cumulative from left to right, as Table 6.2.

<table>
<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td>RT tolerance 0.2</td><td>89%</td><td>87%</td><td>79%</td><td>73%</td><td>62%</td><td>96%</td><td>96%</td><td>90%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>91%</td><td>83%</td><td>76%</td><td>99%</td><td>99%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>RT tolerance 0.3</td><td>88%</td><td>87%</td><td>79%</td><td>74%</td><td>62%</td><td>94%</td><td>93%</td><td>88%</td><td>82%</td><td>76%</td><td>99%</td><td>99%</td><td>90%</td><td>83%</td><td>76%</td><td>99%</td><td>99%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td><b>RT tolerance 0.5 (default)</b></td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>RT tolerance 0.75</td><td>90%</td><td>90%</td><td>80%</td><td>75%</td><td>60%</td><td>95%</td><td>94%</td><td>88%</td><td>82%</td><td>76%</td><td>100%</td><td>99%</td><td>90%</td><td>83%</td><td>76%</td><td>100%</td><td>99%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>RT tolerance 1.0</td><td>90%</td><td>88%</td><td>78%</td><td>71%</td><td>59%</td><td>95%</td><td>94%</td><td>87%</td><td>81%</td><td>74%</td><td>100%</td><td>99%</td><td>90%</td><td>83%</td><td>76%</td><td>100%</td><td>99%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>0.5 + MS/MS similarity</td><td>89%</td><td>88%</td><td>80%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
</table>

**Table 9.3.** Same-mass row pairs (5 ppm, within 0.5 min), over all features and over the pairs
that include a standard's ion.

<table>
<tr><th rowspan="2">Kind of pair</th><th rowspan="2">What it is</th><th colspan="6">RT tolerance (min): all pairs / pairs on a standard</th></tr>
<tr><th>0.2</th><th>0.3</th><th><b>0.5 (default)</b></th><th>0.75</th><th>1.0</th><th>0.5 + MS/MS</th></tr>
<tr><td>separate peaks</td><td>two real peaks, each always on its own row (correct)</td><td>754 / 25</td><td>711 / 26</td><td>640 / 27</td><td>520 / 17</td><td>482 / 15</td><td>714 / 23</td></tr>
<tr><td>drift split</td><td>one compound, early injections on one row and late ones on the other</td><td>260 / 13</td><td>186 / 10</td><td>64 / 3</td><td>18 / 1</td><td>21 / 0</td><td>253 / 4</td></tr>
<tr><td>duplicate</td><td>one peak on two rows at the same RT</td><td>7 / 0</td><td>20 / 1</td><td>51 / 1</td><td>77 / 6</td><td>89 / 6</td><td>108 / 3</td></tr>
<tr><td>swapped peaks</td><td>two real peaks, which row gets which flips between injections: both rows are mixtures</td><td>3 / 0</td><td>19 / 0</td><td>58 / 1</td><td>108 / 1</td><td>158 / 3</td><td>44 / 1</td></tr>
<tr><td>unclear</td><td>mostly rows detected in only a few injections</td><td>2,652 / 81</td><td>1,533 / 50</td><td>740 / 17</td><td>569 / 9</td><td>511 / 7</td><td>3,074 / 24</td></tr>
</table>

**Figure 9.1.** As Figure 6.1, for RT tolerance 0.5 and 0.75. Compare L-tryptophan (one row at
0.75), rosmarinic acid (the 6.9 min shoulder joins the main row at 0.75), the small coumaric peak
at 6.58 min and salicylic acid's neighbours. Every run's figure is in
`sweeps/sweep5_alignment/results/<run>_eic_features.png`. Click to enlarge.

<table>
<tr><th>RT tolerance 0.5 (default, chosen)</th><th>RT tolerance 0.75</th></tr>
<tr><td width="50%"><a href="sweeps/sweep5_alignment/results/sweep5_alignment_default_eic_features.png"><img src="sweeps/sweep5_alignment/results/sweep5_alignment_default_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep5_alignment/results/sweep5_alignment_rt0p75_eic_features.png"><img src="sweeps/sweep5_alignment/results/sweep5_alignment_rt0p75_eic_features.png" width="100%"></a></td></tr>
</table>

### Conclusions

* **The RT tolerance trades splits for mixing, as predicted.** From 0.2 to 1.0 min, drift splits
  fall from 260 to 21 pairs and swapped peaks rise from 3 to 158 (Table 9.3). Splits can be summed
  afterwards; swapped rows are mixtures that cannot be repaired.
* **0.75 and 1.0 put L-tryptophan on one row** (annotated peak picking 84% → 98–99%, its three
  ions each on one row instead of two), and that is most of their gain in Table 9.2.
* **But 0.75 starts merging neighbours, as predicted.** The rosmarinic acid shoulder at 6.90 min,
  gibberellic acid's secondary peak at 6.99 min, the coumaric peak at 6.58 min and salicylic
  acid's neighbour at 7.05 min lose their own features (merged clusters 3 → 7), and swapped pairs
  double (58 → 108). At 1.0, dihydroxycoumarin's main ion is also mixed with its neighbour
  (annotated peak picking 84% → 53%).
* **0.2 and 0.3 split, as predicted.** They add 21% and 11% more features (9,735 and 8,882),
  duplicate features rise from 24 to 60 and 40, and L-tryptophan is spread over three or four
  rows. They separate nothing the resolver had not already separated.
* **MS/MS similarity adds features and fixes little, as predicted.** It adds 1,716 features
  (21%) and four times as many drift splits (253 vs 64), with the same recovery; it took 2.8 min
  instead of 1.3.
* **The calibration offset of injections I20–I21 does not split rows.** At the 5 ppm m/z
  tolerance, their peaks of the standards' ions above m/z 300 sit on the main row like every
  other injection. The one exception is S2_C3_I21, which is a weak injection (222 detected peaks,
  against a median of 739 at C1–C3), not an alignment problem.

### m/z tolerance

The aligner's m/z tolerance had never been tested: 5 ppm / 0.0015 Da came with our starting
batch, and mzmine's documentation gives no recommended value. It compares each peak's m/z with
the row's, across injections, so it has to absorb the calibration differences between injections:
typical injections sit at −0.8 ppm, the block I20–I21 at about −4 ppm ([Sweep 3](#7-sweep-3-chromatogram-builder)).
Too tight splits a compound over rows by injection; too wide puts two different ions with nearly
the same m/z on one row. We ran 3, 5, 10 and 20 ppm with the Da floor turned off (0.0001 Da, so
ppm decides), the default, and 10 ppm with the 0.0015 Da floor, all at RT tolerance 0.5
(`sweeps/sweep5b_alignment_mz`). Mixing of different ions does not show in the row pairs (they
are within 5 ppm), so the last column of Table 9.5 counts rows whose detected peaks spread more
than 12 ppm in m/z across injections (5th–95th percentile), three times the calibration offset.

**Table 9.4.** As Table 9.1, one row per m/z tolerance.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td>3 ppm</td><td>8,263</td><td>22%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>13</td><td>15</td><td>14</td><td>32</td><td>19</td><td>34</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>5 ppm</td><td>8,069</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>32</td><td>20</td><td>22</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td><b>5 ppm / 0.0015 Da (default)</b></td><td>8,031</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>15</td><td>32</td><td>20</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>10 ppm</td><td>7,908</td><td>23%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td><b>10 ppm / 0.0015 Da (chosen)</b></td><td>7,906</td><td>23%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>20 ppm</td><td>7,853</td><td>23%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>22</td><td>3</td><td>19</td><td>9%</td></tr>
</table>

**Table 9.5.** Same-mass row pairs (as Table 9.3, all features) and rows mixing different ions.

<table>
<tr><th>Aligner m/z tolerance</th><th>Drift split</th><th>Duplicate</th><th>Swapped peaks</th><th>Separate peaks</th><th>Rows whose peaks spread &gt; 12 ppm in m/z</th></tr>
<tr><td>3 ppm</td><td>138</td><td>86</td><td>89</td><td>627</td><td>0</td></tr>
<tr><td>5 ppm</td><td>79</td><td>65</td><td>53</td><td>626</td><td>1</td></tr>
<tr><td><b>5 ppm / 0.0015 Da (default)</b></td><td>64</td><td>51</td><td>58</td><td>640</td><td>4</td></tr>
<tr><td>10 ppm</td><td>52</td><td>18</td><td>46</td><td>632</td><td>7</td></tr>
<tr><td><b>10 ppm / 0.0015 Da (chosen)</b></td><td>52</td><td>18</td><td>46</td><td>631</td><td>9</td></tr>
<tr><td>20 ppm</td><td>52</td><td>19</td><td>41</td><td>635</td><td>56</td></tr>
</table>

* **3 ppm splits, as expected.** It adds 232 features, drift splits double (64 → 138) and
  duplicate pairs rise from 51 to 86.
* **10 ppm removes two-thirds of the duplicate rows.** Duplicate pairs fall from 51 to 18 and
  drift splits from 64 to 52; 3 more expected ions end up in their main ion's compound group
  (20 → 23), and recovery is unchanged. The two rows of a duplicate pair are a fraction of a ppm
  apart; the smaller one is twice as often in the offset injections (I19–I21) as chance predicts.
* **20 ppm starts mixing ions.** Rows whose peaks spread more than 12 ppm rise from 4 to 56, with
  no further gain in duplicates or splits.
* **10 ppm with or without the 0.0015 Da floor gives the same table** (7,906 and 7,908
  features); the floor only matters below m/z 150.

### What we chose

**RT tolerance 0.5 min (default), m/z tolerance 10 ppm / 0.0015 Da, MS/MS similarity off.** 0.5 is the balance: only L-tryptophan
is split (two rows per ion, early and late injections), and its rows can be summed after
processing; a wider tolerance would mix neighbouring peaks in the plant samples, where same-m/z
isomers are far more common than in the cocktails. 10 ppm absorbs the calibration differences
between injections and removes most duplicate rows, while 20 ppm would start mixing ions.
Template: `config/templates/after_sweep5.mzbatch`.

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
g <- data.frame(join_rt_tol = c(0.5, 0.2, 0.3, 0.75, 1.0, 0.5), join_ms2_compare = c(rep("off", 5), "on"))
make_sweep("config/templates/after_sweep4.mzbatch", "sweep5_alignment", g,
           labels = c("default", "rt0p2", "rt0p3", "rt0p75", "rt1p0", "ms2on"))'
python3 scripts/run_sweep.py sweeps/sweep5_alignment --no-score
Rscript scripts/score_sweep.R sweeps/sweep5_alignment
for d in mzmine_out/sweeps/sweep5_alignment/sweep5_alignment_*/; do r=$(basename $d)
  Rscript scripts/plot_eic_features.R --run_dir=${d%/}
  Rscript scripts/classify_pairs.R ${d}${r}_full_feature_table.csv sweeps/sweep5_alignment/results/${r}_pairs.csv
done
# m/z tolerance (then score, plot and classify pairs as above, for sweeps/sweep5b_alignment_mz)
Rscript -e 'source("scripts/make_mzmine_sweep.R")
g <- data.frame(join_mz_tol_ppm = c(5, 3, 5, 10, 20, 10), join_mz_tol_abs = c(0.0015, 1e-4, 1e-4, 1e-4, 1e-4, 0.0015))
make_sweep("config/templates/after_sweep5.mzbatch", "sweep5b_alignment_mz", g,
           labels = c("default", "ppm3", "ppm5", "ppm10", "ppm20", "ppm10_da0p0015"))'
```

## 10. Sweep 6: blank subtraction

### What the step does

Blank subtraction runs after alignment and removes rows that are not clearly stronger in the
samples than in the blanks. With "check abundance of: maximum feature" it keeps a row if its
highest height in any sample is at least the **fold change** × its highest height in the 5 blank
injections; "each feature" instead compares every injection with the blanks. It removes
background that the blanks contain; it cannot remove background that the blanks lack.
mzmine docs: [blank subtraction](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_blanksubtraction/filter_blanksubtraction.html).

### Parameters

| Parameter | Our value | Starting batch | Swept? | What it does |
|---|---|---|---|---|
| **Fold change increase** | **5** | 2 | **yes** | how much stronger than the blanks a row must be in a sample |
| **Check abundance of** | maximum feature | maximum feature | **yes** | the whole row by its highest injection, or each injection separately |
| Blank abundance ratio type | maximum | maximum | no | the blank level is the highest blank |
| Minimum detections in blanks | 1 | 1 | no | a row counts as "in a blank" if any blank has it |

mzmine drops the blank injections from the feature list it writes, so the blanks only appear in
the export of a run without blank subtraction. The analysis below uses that run.

### What the default run shows

Where the signal of the cocktail injections comes from, in the run without blank subtraction
(8,462 rows; signal = summed detected height over the 200 cocktail injections). Every row is put
in the first group that applies (`scripts/blank_diag.R`):

| Group | Rows | Share of signal | Of which in the wash (11–15 min) |
|---|---|---|---|
| Standards: a truth-list cluster or a member of a standard's compound group | 311 | 18% | 0.5% |
| Detected in a blank | 1,134 | 41% | 36% |
| Not in a blank, but in ≥ 5% of the injections of both cocktails | 1,208 | 30% | 28% |
| In ≥ 5% of the injections of one cocktail only | 1,810 | 10% | 1% |
| Rare (< 5% of the injections of either cocktail) | 3,999 | 1% | 1% |

* **Two thirds of the signal (65%) elutes in the column wash at 11–15 min**, and almost none of it
  belongs to the standards. It is common to both cocktails, but each row is detected in only
  25–50% of the injections and varies more than twofold between them (coefficient of variation
  1.1–1.9 for the largest rows).
* **The largest rows are lab contaminants.** m/z 353.266 (11.9 min) and 381.297 (12.3 min) alone
  carry 16% of all signal; m/z 338.341 and 360.323 (12.5 min) match erucamide [M+H]+ and [M+Na]+,
  and 282.279 (11.9 min) oleamide [M+H]+, plastic additives (within the −1.5 ppm calibration
  offset).
* **The 5 blanks miss most batches.** They were run in April–August 2025, with injection batches
  I4–I8; the cocktail injections run until October 2026 (I30). 30% of the signal is background
  that is never seen in a blank.
* **The standards are in the blanks too, by carryover**, but far below their sample level:
  7-methoxycoumarin, piperine, phenylalanine and caffeine are each in one blank at 400–9,000×
  below their highest sample.
* **One cocktail only (10%)** is mostly before 11 min, among the standards: impurities and ions
  of the standards that are not in the truth list.

![Rows detected in a blank: highest sample vs highest blank](docs/blanks/blank_ratio.png)

**Figure 10.1.** Every row detected in a blank: highest height in a cocktail injection against
highest height in a blank (rows at the bottom edge are in a blank but in no cocktail injection).
Red: the standards. Dashed: the fold-change thresholds; a row is kept above its line.

Of the 1,134 non-standard rows in a blank, 569 are below 2×, 257 between 2 and 5×, 130 between 5
and 10×, 148 between 10 and 50×, and 30 above 50×. They form one continuous band, with no gap that
separates background from real compounds. The standards' main ions sit far above it (≥ 395×,
carryover); 2 of the 12 standard rows in a blank (other members of their compound groups) sit
inside it, one below 2× and one between 10 and 50×.

### Predictions

* **Fold change 2 to 10 removes background rows and no standard**: the standards' main ions are
  at least 395× above the blanks.
* **It removes little of the background signal**: rows kept at 2/5/10× still carry 77/68/62% of
  the signal of the rows in a blank, and 30% of all signal is in rows no blank contains.
* **Fold change 50 starts to reach real ions** (one standard row is between 10 and 50×).
* **"Each feature" loses low values**: a standard at C5 can be below blank level in a single
  injection, even if the row is far above it in others.
* **Removing anything seen in a blank deletes standards** with carryover.

### Scale of the sweep

* **Values:** off; maximum feature with fold change 2 (starting batch), 5, 10, 50 and 100,000
  (anything seen in a blank); each feature with fold change 2 and 5 (8 runs).
* **Template:** `config/templates/after_sweep5.mzbatch`, everything else unchanged.
* **Sweep:** `sweeps/sweep6_blank`, scored with `scripts/score_sweep.R`.

### Results

**Table 10.1.** One row per run, as Table 7.1.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td>Off</td><td>8,462</td><td>20%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>25</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Fold change 2, maximum feature (starting batch)</td><td>7,906</td><td>23%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td><b>Fold change 5 (chosen)</b></td><td>7,664</td><td>24%</td><td>1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Fold change 10</td><td>7,548</td><td>25%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Fold change 50</td><td>7,424</td><td>32%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>20</td><td>9%</td></tr>
<tr><td>Each feature, fold change 2</td><td>7,904</td><td>25%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Each feature, fold change 5</td><td>7,665</td><td>25%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>11</td><td>15</td><td>16</td><td>31</td><td>21</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Anything in a blank (fold change 100,000)</td><td>7,390</td><td>19%</td><td>1</td><td>17</td><td>18</td><td>17</td><td>16</td><td>18</td><td>13</td><td>8</td><td>13</td><td>14</td><td>30</td><td>20</td><td>22</td><td>3</td><td>23</td><td>8%</td></tr>
</table>

**Table 10.2.** Main-ion recovery by concentration, cumulative from left to right, as Table 6.2.

<table>
<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td>Off</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Fold change 2, maximum feature (starting batch)</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td><b>Fold change 5 (chosen)</b></td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Fold change 10</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Fold change 50</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Each feature, fold change 2</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>59%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Each feature, fold change 5</td><td>89%</td><td>88%</td><td>79%</td><td>73%</td><td>56%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Anything in a blank (fold change 100,000)</td><td>71%</td><td>70%</td><td>61%</td><td>56%</td><td>42%</td><td>81%</td><td>81%</td><td>76%</td><td>71%</td><td>66%</td><td>86%</td><td>86%</td><td>78%</td><td>72%</td><td>66%</td><td>86%</td><td>86%</td><td>81%</td><td>73%</td><td>66%</td></tr>
</table>

### Conclusions

* **Fold change 2 to 10 removes background rows only, as predicted.** 2 removes 556 rows (7%),
  5 removes 798 and 10 removes 914, with every standard score unchanged and the share of
  explained signal rising from 20% (off) to 23–25%.
* **Fold change 50 reaches real ions, as predicted.** It removes the two largest contaminants
  (m/z 353.27 and 381.30, about 30× above their blank level; explained signal 32%), but also
  abscisic acid's [M+NH4]+.
* **"Each feature" loses low values, as predicted.** At fold change 5, annotated peak picking at
  C5 falls from 60% to 56% and 2 fewer expected ions are in their main ion's compound group.
* **Removing anything seen in a blank deletes the carried-over standards, as predicted.**
  Piperine and phenylalanine disappear (100% missing), caffeine is missing in 44% of its
  injections and 7-methoxycoumarin is no longer annotated; main-ion recovery at C1 falls from 99%
  to 86%.
* **No blank setting removes the background.** At fold change 5, rows in a blank still carry 68%
  of their signal, and the 30% of background never seen in a blank is untouched. With blanks
  from only 5 of 23 batches, blank subtraction cannot follow contaminants that change over 18
  months.

### What we chose

**Fold change 5, maximum feature.** It removes 798 background rows (9%) at no cost to the
standards; 10 removes little more, and 50 starts to remove real ions. Template:
`config/templates/after_sweep6.mzbatch`.

* **Still to address: the common features in the wash.** About two thirds of the signal (65%)
  elutes in the 11–15 min wash: 36% in rows seen in a blank, most of which survive fold change 5,
  and 28% in rows common to both cocktails that no blank contains. Two options, to be addressed
  later: (1) run more recent blanks, in every batch, so blank subtraction can follow contaminants
  that change over time; (2) flag features that appear very frequently across sample groups
  (here, in both cocktails; in the plant data, across species), late in the run, as part of the
  wash, and build them into a library of known contaminants removed after export.

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
g <- data.frame(blank_fold_change = c(2, 2, 5, 10, 50, 2, 5, 1e5),
                blank_check = c(rep("maximum_feature", 5), "each_feature", "each_feature", "maximum_feature"),
                blank_subtraction_step = c("on", "off", rep("on", 6)))
make_sweep("config/templates/after_sweep5.mzbatch", "sweep6_blank", g,
           labels = c("default", "off", "fc5", "fc10", "fc50", "each_fc2", "each_fc5", "fc1e5"))'
python3 scripts/run_sweep.py sweeps/sweep6_blank --no-score
Rscript scripts/score_sweep.R sweeps/sweep6_blank
Rscript scripts/blank_diag.R mzmine_out/sweeps/sweep6_blank/sweep6_blank_off sweeps/sweep6_blank/results
```

## 11. Sweep 7: gap filling

### What the step does

After alignment, gap filling (the multithreaded feature finder) goes back to the raw data for
every injection that has no peak on a row and integrates whatever signal is at the row's m/z and
RT. It adds values, not rows. The search window is the row's average RT ± the RT tolerance, not
the RT range of the row's own peaks, so a peak that drifted far (L-tryptophan, [Sweep 5](#9-sweep-5-alignment-join-aligner))
is filled only at its edge. Gap filling is what gives every injection a value for building a
response curve ([Sweep 2](#6-sweep-2-mass-detection-ms1-noise-factor)), so it is judged on the
values it adds: are they real, and are they the right size?
mzmine docs: [gap filling](https://mzmine.github.io/mzmine_documentation/latest/module_docs/gapfill_peak_finder/gap-filling.html).

### Parameters

| Parameter | Our value | Starting batch | Swept? | What it does |
|---|---|---|---|---|
| **RT tolerance** | 0.1 min | 0.1 min | **yes** | half-width of the search window around the row's average RT |
| **m/z tolerance** | 5 ppm / 0.001 Da | 5 ppm / 0.001 Da | **yes** | how far from the row's m/z a raw signal may be |
| **Minimum scans** | 4 | 4 | **yes** | how many scans the filled peak needs |
| **Intensity tolerance** | 0.2 | 0.2 | **yes** | how far the filled peak's shape may deviate from the expected one |

### What the default run shows

At the default, 63% of all values in the table are gap-filled, and 1,649 rows are mostly
gap-filled (detected in 5 injections or fewer, with a value in 20 or more). On the standards'
main ions, gap filling adds 186 values in their own cocktail. Figure 11.1 shows every main-ion
value by concentration:

* **Filled values continue the dilution curves** where peak picking stops: raffinose, methionine
  and dihydroxycoumarin at C5, gallic, citric and salicylic acid and emodin at C3–C4.
* **The background is real signal, not just noise.** Where a standard has values in the other
  cocktail (where it is absent), they are carryover or a same-mass compound: 7-methoxycoumarin and
  gibberellic acid have a background close to their own C5 level, so their lowest values include
  it. p- and 3-coumaric acid, which share an m/z, fill at their background at C4–C5.
* **Two injections read at C1 levels at C5**: S1_C5_I28 and S2_C5_I28 give 140–185× the median
  C5 area for nearly every standard (the high point at C5 in most panels). The metadata lists two
  raw files for each (runs 11691 and 11692) under the same mzML name, so these are probably
  mislabelled C1 injections. They should be checked before fitting response curves.

### Predictions

* **Off** loses the low end of the curves (C3–C5), and the values in the other cocktail fall.
* **A narrower RT window (0.05)** fills fewer and smaller values (it cuts the peak edges); **0.2**
  fills more, including more background.
* **Minimum scans 8** removes many junk fills on rows that are mostly gap-filled, but also the
  narrow, weak peaks at C4–C5.
* **The m/z tolerance** should matter only for the offset injections (I19–I21, about −4 ppm):
  5 ppm is at the edge for them, 10 ppm is safe.

### Scores used here

The same tables as [Sweep 3](#7-sweep-3-chromatogram-builder), plus the quality of the filled
values on the standards' main ions (`scripts/gapfill_diag.R`, mzmine's feature table only):

* **Above background:** a filled value is above the row's background, the 95th percentile of the
  row's values in the other cocktail's injections, where the standard is absent. At or below it,
  it cannot be told apart from background.
* **Consistent:** a filled value is 0.5–2× the median detected area of the same standard at the
  same concentration; **low** or **high** outside that; "no picked peak" if nothing was detected
  at that concentration.
* **Gap-filled share** of all values, and **rows mostly gap-filled** (detected in ≤ 5
  injections, a value in ≥ 20), over all features: a proxy for junk fills, since there is no
  truth list for them.

### Results

**Table 11.1.** One row per run, as Table 7.1.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td>Off</td><td>7,739</td><td>24%</td><td>1.4</td><td>17</td><td>18</td><td>19</td><td>20</td><td>20</td><td>12</td><td>13</td><td>13</td><td>18</td><td>18</td><td>21</td><td>27</td><td>3</td><td>19</td><td>5%</td></tr>
<tr><td><b>Default (RT 0.1, 5 ppm / 0.001 Da, 4 scans, intensity 0.2)</b></td><td>7,664</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>RT 0.05</td><td>7,726</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>13</td><td>15</td><td>16</td><td>29</td><td>24</td><td>27</td><td>3</td><td>19</td><td>8%</td></tr>
<tr><td>RT 0.2</td><td>7,448</td><td>26%</td><td>1.2</td><td>18</td><td>20</td><td>19</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>33</td><td>22</td><td>20</td><td>5</td><td>22</td><td>9%</td></tr>
<tr><td>Minimum scans 8</td><td>7,685</td><td>25%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>25</td><td>24</td><td>25</td><td>4</td><td>20</td><td>7%</td></tr>
<tr><td>Intensity tolerance 0.1</td><td>7,666</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>30</td><td>23</td><td>25</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>m/z 3 ppm</td><td>7,662</td><td>25%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>13</td><td>15</td><td>16</td><td>31</td><td>25</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>m/z 10 ppm / 0.0015 Da</td><td>7,662</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
</table>

**Table 11.2.** Main-ion recovery by concentration, cumulative from left to right, as Table 6.2.
Compare runs in the last block, which is the total. Each injection is counted once, at its best
outcome, so with gap filling on, injections where the annotated row was filled move out of
"detected, not annotated (peak picking)" into "annotated (gap filling)". That is why the last two
blocks of the default row barely differ. What gap filling adds is the gap between Off and the
default in the last block: 64% → 76% at C5. Put the other way round, the share of injections with
no value at all falls from 36% to 24% at C5, and from 18% to 8% at C3.

<table>
<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td>Off</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>82%</td><td>76%</td><td>64%</td><td>94%</td><td>93%</td><td>82%</td><td>76%</td><td>64%</td></tr>
<tr><td><b>Default (RT 0.1, 5 ppm / 0.001 Da, 4 scans, intensity 0.2)</b></td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>RT 0.05</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>92%</td><td>85%</td><td>81%</td><td>74%</td><td>98%</td><td>97%</td><td>88%</td><td>82%</td><td>75%</td><td>98%</td><td>97%</td><td>90%</td><td>83%</td><td>75%</td></tr>
<tr><td>RT 0.2</td><td>87%</td><td>84%</td><td>75%</td><td>71%</td><td>60%</td><td>90%</td><td>90%</td><td>83%</td><td>78%</td><td>73%</td><td>97%</td><td>98%</td><td>89%</td><td>81%</td><td>74%</td><td>98%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>Minimum scans 8</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>92%</td><td>84%</td><td>79%</td><td>73%</td><td>99%</td><td>98%</td><td>87%</td><td>80%</td><td>73%</td><td>99%</td><td>98%</td><td>89%</td><td>80%</td><td>73%</td></tr>
<tr><td>Intensity tolerance 0.1</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>m/z 3 ppm</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>75%</td><td>98%</td><td>98%</td><td>89%</td><td>83%</td><td>75%</td><td>98%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td>m/z 10 ppm / 0.0015 Da</td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
</table>

**Table 11.3.** The filled values: over all features, and on the standards' main ions in their own
cocktail.

<table>
<tr><th rowspan="2">Run</th><th colspan="2">All features</th><th colspan="6">Filled values on the standards' main ions</th></tr>
<tr><th>Gap-filled share of values</th><th>Rows mostly gap-filled</th><th>Filled</th><th>Above background</th><th>At or below background</th><th>Consistent (0.5–2×)</th><th>Low</th><th>No picked peak</th></tr>
<tr><td>Off</td><td>0%</td><td>0</td><td>0</td><td>0</td><td>0</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td><b>Default</b></td><td>63%</td><td>1,649</td><td>186</td><td>158</td><td>28</td><td>77</td><td>94</td><td>14</td></tr>
<tr><td>RT 0.05</td><td>54%</td><td>1,158</td><td>161</td><td>138</td><td>23</td><td>43</td><td>105</td><td>12</td></tr>
<tr><td>RT 0.2</td><td>66%</td><td>1,814</td><td>199</td><td>169</td><td>30</td><td>89</td><td>91</td><td>14</td></tr>
<tr><td>Minimum scans 8</td><td>43%</td><td>587</td><td>142</td><td>122</td><td>20</td><td>68</td><td>66</td><td>7</td></tr>
<tr><td>Intensity tolerance 0.1</td><td>62%</td><td>1,640</td><td>196</td><td>171</td><td>25</td><td>81</td><td>99</td><td>14</td></tr>
<tr><td>m/z 3 ppm</td><td>60%</td><td>1,501</td><td>179</td><td>152</td><td>27</td><td>72</td><td>93</td><td>14</td></tr>
<tr><td>m/z 10 ppm / 0.0015 Da</td><td>63%</td><td>1,671</td><td>186</td><td>158</td><td>28</td><td>77</td><td>94</td><td>14</td></tr>
</table>

**Table 11.4.** Coverage per standard at the default: % of the standard's own-cocktail injections
detected / detected or filled above background (bold where gap filling adds). Values filled at or
below background are not counted here, so the last row is lower than Table 11.2.

<table>
<tr><th>Standard</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td>7 Methoxycoumarin</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td></tr>
<tr><td>Abscisic acid</td><td>100 / 100</td><td>100 / 100</td><td>95 / 95</td><td>100 / 100</td><td>100 / 100</td></tr>
<tr><td>Formononetin</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td></tr>
<tr><td>Lariciresinol</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td></tr>
<tr><td>Phenylalanine</td><td>95 / 95</td><td>95 / 95</td><td>95 / 95</td><td>100 / 100</td><td>100 / 100</td></tr>
<tr><td>Piperine</td><td>100 / 100</td><td>100 / 100</td><td>95 / 95</td><td>100 / 100</td><td>100 / 100</td></tr>
<tr><td>Caffeine</td><td>100 / 100</td><td>100 / 100</td><td>95 / 95</td><td>100 / 100</td><td>95 / <b>100</b></td></tr>
<tr><td>Indole 3 acetic acid</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>95 / <b>100</b></td></tr>
<tr><td>Gibberellic acid</td><td>100 / 100</td><td>100 / 100</td><td>95 / 95</td><td>100 / 100</td><td>90 / 90</td></tr>
<tr><td>L Tryptophan</td><td>84 / <b>95</b></td><td>80 / <b>85</b></td><td>81 / <b>86</b></td><td>90 / <b>100</b></td><td>85 / <b>100</b></td></tr>
<tr><td>Methionine</td><td>100 / 100</td><td>100 / 100</td><td>100 / 100</td><td>90 / <b>100</b></td><td>60 / <b>100</b></td></tr>
<tr><td>Nerolidol</td><td>100 / 100</td><td>100 / 100</td><td>95 / 95</td><td>95 / <b>100</b></td><td>60 / <b>100</b></td></tr>
<tr><td>Dihydroxycoumarin</td><td>95 / 95</td><td>95 / 95</td><td>95 / 95</td><td>90 / <b>100</b></td><td>45 / <b>100</b></td></tr>
<tr><td>Raffinose</td><td>100 / 100</td><td>75 / <b>100</b></td><td>100 / 100</td><td>90 / <b>100</b></td><td>45 / <b>100</b></td></tr>
<tr><td>p coumaric acid</td><td>95 / 95</td><td>95 / 95</td><td>100 / 100</td><td>100 / 100</td><td>35 / 35</td></tr>
<tr><td>Rosmarinic acid</td><td>100 / 100</td><td>100 / 100</td><td>95 / 95</td><td>45 / <b>85</b></td><td>30 / 30</td></tr>
<tr><td>3 Coumaric acid</td><td>42 / <b>100</b></td><td>80 / <b>95</b></td><td>86 / <b>100</b></td><td>55 / 55</td><td>15 / 15</td></tr>
<tr><td>Citric acid</td><td>100 / 100</td><td>100 / 100</td><td>40 / <b>90</b></td><td>20 / <b>35</b></td><td>5 / <b>10</b></td></tr>
<tr><td>Emodin</td><td>100 / 100</td><td>100 / 100</td><td>24 / <b>86</b></td><td>0 / <b>15</b></td><td>5 / 5</td></tr>
<tr><td>Gallic acid</td><td>79 / <b>100</b></td><td>71 / <b>100</b></td><td>15 / <b>70</b></td><td>0 / <b>30</b></td><td>5 / 5</td></tr>
<tr><td>Salicylic acid</td><td>79 / <b>95</b></td><td>62 / <b>95</b></td><td>0 / <b>25</b></td><td>0 / 0</td><td>5 / 5</td></tr>
<tr><td><b>All 21 standards</b></td><td><b>94 / 99</b></td><td><b>93 / 98</b></td><td><b>81 / 91</b></td><td><b>75 / 82</b></td><td><b>61 / 71</b></td></tr>
</table>

**Figure 11.1.** Main-ion area of each standard by concentration and in the other cocktail
(default run). Blue: detected; green: filled above background; orange: filled at or below
background; grey: the other cocktail. Dashed: the row's background. Click to enlarge.

[![Main-ion values by concentration](sweeps/sweep7_gapfill/results/sweep7_gapfill_default_gapfill.png)](sweeps/sweep7_gapfill/results/sweep7_gapfill_default_gapfill.png)

**Figure 11.2.** As Figure 6.1, with gap filling on (default) and off. The boxes are nearly the
same, because gap filling adds values, not rows, and a box's % counts only detected peaks. What
changes is "found" in the panel titles, which includes the filled values. Off against default:
raffinose 82% → 100%, gallic acid 34% → 61%, citric acid 53% → 67%, emodin 45% → 61%,
salicylic acid 29% → 44%. One row does change: with gap filling off, caffeine keeps a second
row (F1263) over its peak. With gap filling on, the duplicate filter, which runs after gap
filling, merges it. Click to enlarge.

<table>
<tr><th>Default (gap filling on)</th><th>Gap filling off</th></tr>
<tr><td width="50%"><a href="sweeps/sweep7_gapfill/results/sweep7_gapfill_default_eic_features.png"><img src="sweeps/sweep7_gapfill/results/sweep7_gapfill_default_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep7_gapfill/results/sweep7_gapfill_off_eic_features.png"><img src="sweeps/sweep7_gapfill/results/sweep7_gapfill_off_eic_features.png" width="100%"></a></td></tr>
</table>

### Conclusions

* **Gap filling is needed for the low end of the curves, as predicted.** In the totals (the last
  block of Table 11.2), it adds 5 points of main-ion recovery at C1–C2 and 8–12 points at C3–C5
  (C5 64% → 76%). Annotated peak picking is the same with and without it, and 13 more expected
  ions are found (18 → 31).
* **Most of what it adds is real.** 158 of the 186 filled values on the standards are above
  background; the 28 at background are on p- and 3-coumaric acid at C4–C5 and gibberellic acid at
  C5, which sit on the background of a same-mass compound.
* **Filled values are often smaller than the picked ones at the same concentration** (94 of 186
  below half the median). This is expected: at C3–C5 a peak is picked in the injections where it
  happens to be strongest, so the picked median is biased high; and L-tryptophan's 9 low fills are
  edge slices where its peak drifted to its second row. Only 1 filled value is more than twice the
  picked median.
* **The price is values where the standard is absent**: the main ion has a value in 9% of the
  other cocktail's injections with gap filling, against 5% without. Of these 190 values, 102 are
  picked peaks, which come from 7-methoxycoumarin carryover (64) and a same-mass compound at
  gibberellic acid's m/z (20). The other 88 are fills. For most standards they are 0.01–0.3% of the
  C1 area, below the C5 level. The exceptions are gibberellic acid and the two coumaric acids,
  whose background is at or above their own C5 level.
* **RT 0.05 cuts the filled peaks short** (consistent values 77 → 43, C5 76% → 75%); **RT 0.2**
  fills more but changes the table: 216 fewer features, one fewer annotated standard, one fewer
  expected ion in its main ion's group, and more background filled.
* **Minimum scans 8 removes junk fills but also real ones.** Rows mostly gap-filled fall from
  1,649 to 587, but C4–C5 recovery drops (C5 76% → 73%) and 6 expected ions lose their values
  (31 → 25). Junk fills are better removed after export (filled values at or below a row's
  background).
* **The m/z tolerance makes almost no difference**: on the standards' main ions, 10 ppm gives
  exactly the same fills as 5 ppm, so the calibration offset of I19–I21 does not cost gap-filled
  values. Over all features, 10 ppm adds 22 rows that are mostly gap-filled. 3 ppm loses a few of
  the standards' fills.
* **The holes left are detection limits.** Gallic, citric and salicylic acid and emodin have
  values in at most 35% of their C4 injections and 10% at C5 even with gap filling (Table 11.4);
  their response curves should stop at C3. Rosmarinic acid stops at C4.

### Gap filling in sample comparisons

The standards show that gap filling extends the response curves. In the plant data the main use
is different: comparing samples, where a filled value in a sample that lacks the compound is a
false value, and a missing value in a sample that has it is a false absence. The whole feature
table of the default run (7,664 rows, 200 injections; `scripts/gapfill_samples.R`) shows how much
of each gap filling produces.

**Filled values are common but carry little of the signal.** 63% of all values are filled, but
they carry only 17% of the area. A filled value is typically about a third of its row's median
picked peak (median 0.29; 23% of fills are below a tenth, 2% below a hundredth). Most fills are
therefore not empty baseline. They are the same ion sitting just below the noise level.

**Fills rarely put signal where a compound is absent.** The two cocktails act as two sample
groups with different compounds. 1,202 rows are detected in at least 10 injections of one
cocktail and in none of the other. In the cocktail where they are absent, gap filling puts a value
in only 0.4% of the injections. Those few values are about 1% of the area in the cocktail where
the row is present. For the standards
(above) the picture is the same, except where the "absent" cocktail really contains the ion:
carryover or a same-mass compound.

**Most fills are on rows that are rarely detected** (Table 11.5). 4,039 rows (53%) are detected
in 5 injections or fewer, and 88–94% of their values are filled. Their fills are about a third of
the size of their few picked peaks, so the ion is there in most injections, below the detection
threshold. It is probably the wash background of [Sweep 6](#10-sweep-6-blank-subtraction). These
rows hold 8% of the signal. In sample comparisons they make every sample look like it contains
thousands of features it never produced a peak for.

**Table 11.5.** Rows of the default run grouped by how many injections they were detected in
(peak picking, of 200).

| Rows detected in | Rows | Values that are filled | Share of all signal | Filled value / row's median picked peak |
|---|---|---|---|---|
| 1–2 injections | 2,830 | 94% | 5.3% | 0.36 |
| 3–5 | 1,209 | 88% | 2.9% | 0.34 |
| 6–20 | 1,765 | 76% | 9.4% | 0.31 |
| 21–100 | 1,727 | 42% | 49.4% | 0.21 |
| more than 100 | 133 | 21% | 33.0% | 0.19 |

So for sample comparisons the risk of gap filling is less about false values, which are rare and
small. It is that "has a value" stops meaning "the compound was detected". Turning gap filling off
does not solve this. It trades a few false values for false absences: in this run, the C3–C5
main-ion values it recovers (Table 11.2). The better option is to keep gap filling in mzmine and
filter after export. The feature table keeps each value's state (DETECTED or ESTIMATED), so
filters can use it. We tested these options on the default run (groups = cocktail ×
concentration, 20 injections each):

**Table 11.6.** Post-export filters. Rows and signal removed are of 7,664 rows and all signal;
expected ions lost are of the 48 expected ions ([M+H]+ and adducts) that have a row.

| Filter | Rows removed | Signal removed | Expected ions lost (of 48) | Standards' real fills kept (of 158) |
|---|---|---|---|---|
| 1a. Remove rows detected in fewer than 2 injections | 1,944 (25%) | 2.8% | 4 | all |
| 1b. Remove rows detected in fewer than 3 injections | 2,830 (37%) | 5.3% | 4 | all |
| 1c. Remove rows not detected in at least 3 injections of one group | 4,093 (53%) | 10.8% | 6 | all |
| 2a. Remove filled values below area 10,000 | — | — | — | 145 (6% of all fills removed) |
| 2b. Remove filled values below area 50,000 | — | — | — | 99 (32% of all fills removed) |
| 3. Remove rows with more than 90% of values filled | 1,696 (22%) | 8.6% | 4 | all |
| 4. Keep a filled value only if the row is detected in the same group | — | — | — | 172 of 186 own fills (59% of all fills kept) |

What the options show:

* **1. Detection frequency (1a–1c)** removes the most noise for the least signal. Rows detected
  once or twice are a quarter to a third of the table but 3–5% of the signal. The 4 expected ions
  it loses are minor adducts detected in a single injection: methionine [M+Na]+ and [M−H+2Na]+,
  citric acid [2M+Na]+ and nerolidol [M+Na]+. Applying the rule within
  groups (1c) is stricter. It suits designs with several replicates per species, and the minimum
  should be set as a share of the replicates (e.g. half), not as a fixed count.
* **2. A single area floor does not work.** The standards' real low-concentration fills are the
  same size as the junk fills. Removing fills below 10,000 (a third of the 1st percentile of
  picked peaks, 33,400) removes only 6% of fills but already loses 13 real ones; at 50,000, 59 real ones go. A
  floor only works per row, from that row's own background: blanks from the same batch or, in the
  plant data, species where the compound is absent. That is the background used in Table 11.3.
* **3. Mostly-filled rows** overlaps with 1: most rows with more than 90% filled values are the
  rows detected once or twice (1,234 of its 1,696 rows). It removes more signal than 1b for fewer
  rows, and it loses gallic acid's [M+H]+ (detected in 4 injections, 91% filled).
* **4. Group-aware filling** keeps a filled value only where the row has a picked peak in at least
  one replicate of the same group, and sets the rest to zero. It keeps 172 of the standards' 186
  own fills and drops the fills of truly absent compounds (41 of the 88 standard fills in the other
  cocktail; the 47 kept are on rows with carryover peaks there). It removes 41% of all fills. This
  is the rule that matches the question of a between-species comparison: is the compound in this
  species, and if so, how much?
* **Presence and absence should be counted from detections, not values**, whichever filter is
  used: feature counts per sample, richness and presence–absence distances should use DETECTED.
  Filled values are for quantities: response curves, and abundance comparisons of rows that are
  detected in the groups being compared.

When gap filling should be on: always in the mzmine batch, since it adds no noticeable run time
(Table 11.1) and the state column keeps every option open. For response curves, keep all fills
above the row's background. For between-sample comparisons, apply 1 (or 1c with replicates) and 4
after export.

### What we chose

**Gap filling on, all defaults** (RT 0.1 min, 5 ppm / 0.001 Da, minimum scans 4, intensity
tolerance 0.2). No setting improves the filled values without losing real ones. After export,
filter as in [Gap filling in sample comparisons](#gap-filling-in-sample-comparisons): remove rarely
detected rows, keep fills only in groups where the row is detected, and for response curves flag
fills at or below each row's background. Check S1_C5_I28 and S2_C5_I28. Template:
`config/templates/after_sweep7.mzbatch` (the same as `after_sweep6.mzbatch`).

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
d <- data.frame(gapfill_rt_tol = 0.1, gapfill_min_scans = 4, gapfill_int_tol = 0.2, gapfill_mz_ppm = 5,
                gapfill_mz_abs = 0.001, gapfill_step = "on")   # the on/off column last
g <- d[rep(1, 8), ]
g$gapfill_step[2] <- "off"; g$gapfill_rt_tol[3:4] <- c(0.05, 0.2); g$gapfill_min_scans[5] <- 8
g$gapfill_int_tol[6] <- 0.1; g[7, c("gapfill_mz_ppm", "gapfill_mz_abs")] <- c(10, 0.0015)
g[8, c("gapfill_mz_ppm", "gapfill_mz_abs")] <- c(3, 1e-4)
make_sweep("config/templates/after_sweep6.mzbatch", "sweep7_gapfill", g,
           labels = c("default", "off", "rt0p05", "rt0p2", "minscans8", "int0p1", "mz10ppm", "mz3ppm"))'
python3 scripts/run_sweep.py sweeps/sweep7_gapfill --no-score
Rscript scripts/score_sweep.R sweeps/sweep7_gapfill
for r in default off rt0p05 rt0p2 minscans8 int0p1 mz10ppm mz3ppm; do
  Rscript scripts/gapfill_diag.R mzmine_out/sweeps/sweep7_gapfill/sweep7_gapfill_$r --plot; done
Rscript scripts/gapfill_samples.R mzmine_out/sweeps/sweep7_gapfill/sweep7_gapfill_default   # Tables 11.5-11.6
```

## 12. Sweep 8: duplicate peak filter

### What the step does

The duplicate peak filter is the last step before grouping. It merges rows with the same m/z
and an RT within the RT tolerance into one row. The modes differ in what they compare. "New
average" compares the rows' average m/z and RT and makes one consensus row: in each injection it
keeps the detected peak over a filled value. "Single feature" compares the rows injection by
injection. Two rows are duplicates if, in any one injection, their peaks are within the
tolerances, and they are also merged into a consensus row. ("Old average" keeps only the larger
row.) The target is one compound split over two rows at the same RT; the risk is two real peaks
close in RT, such as isomers.
mzmine docs: [duplicate peak filter](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_duplicate_features/duplicate_feature_filter.html).

### Parameters

| Parameter | Our value | Starting batch | Swept? | What it does |
|---|---|---|---|---|
| **RT tolerance** | 0.1 min | 0.1 min | **yes** | how close in RT two rows must be to be merged |
| **Filter mode** | new average | new average | **yes** | compare rows by their average m/z and RT (new average) or injection by injection (single feature) |
| **m/z tolerance** | 5 ppm / 0.001 Da | 5 ppm / 0.001 Da | **yes** | how close in m/z |
| **Step on/off** | on | on | **yes** | run the step or skip it |

### What the default run shows and predictions

At the default (the chosen run of Sweep 7), there are 24 duplicate features on the truth-list
clusters, and the same-mass row-pair check ([Sweep 5](#9-sweep-5-alignment-join-aligner)) finds 18 duplicate
pairs and 52 drift splits. Several real peaks are within 0.1–0.2 min of a same-m/z neighbour:
the rosmarinic acid shoulder (6.90 min, 0.16 min before its main peak), gibberellic acid's
secondary peaks (5.53, 6.99 min) and p- and 3-coumaric acid (0.23 min apart). At the default,
p- and 3-coumaric acid are on separate rows (F1555, F1701) in separate compound groups (G78,
G697), which is right for two isomers. L-tryptophan is still a drift split (Figure 12.1): its
main row F666 holds 94% of its injections (2.2–3.4 min). A second row, F710 (15%, 2.8–4.0 min),
holds the late, drifted injections and sits in a different compound group (G32, against G28).
Their average RTs are 0.43 min apart, so new average at 0.1 min cannot merge them.

* **RT 0.2** should remove most duplicate pairs but merge the rosmarinic acid shoulder and
  gibberellic acid's 6.99 peak into their neighbours.
* **Single feature** should delete the smaller of two close isomers (3-coumaric acid).
* **RT 0.05** and **10 ppm** should change little.
* **Off** should leave the duplicate pairs the step exists for, but should not change the
  standards, whose duplicates are drift splits the step cannot see.
* **Single feature at RT 0.05** (added after the first runs) tests whether comparing injection by
  injection can put L-tryptophan on one row while keeping 3-coumaric acid, which is 0.23 min from
  p-coumaric acid.

### Results

**Table 12.1.** One row per run, as Table 7.1.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td><b>Default (RT 0.1, 5 ppm / 0.001 Da, new average)</b></td><td>7,664</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>RT 0.05</td><td>7,799</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>31</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>RT 0.2</td><td>7,354</td><td>26%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>20</td><td>16</td><td>5</td><td>21</td><td>9%</td></tr>
<tr><td>Single feature</td><td>7,046</td><td>27%</td><td>1.1</td><td>18</td><td>19</td><td>19</td><td>20</td><td>20</td><td>15</td><td>13</td><td>15</td><td>17</td><td>29</td><td>19</td><td>13</td><td>9</td><td>26</td><td>9%</td></tr>
<tr><td>m/z 10 ppm / 0.0015 Da</td><td>7,659</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Single feature, RT 0.05</td><td>7,101</td><td>27%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>13</td><td>15</td><td>17</td><td>29</td><td>21</td><td>13</td><td>7</td><td>24</td><td>9%</td></tr>
<tr><td>Duplicate filter off</td><td>7,963</td><td>24%</td><td>1.4</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>37</td><td>3</td><td>19</td><td>9%</td></tr>
</table>

**Table 12.2.** Same-mass row pairs (as Table 9.3, all features).

<table>
<tr><th>Run</th><th>Drift split</th><th>Duplicate</th><th>Swapped peaks</th><th>Separate peaks</th><th>Unclear</th></tr>
<tr><td><b>Default (RT 0.1, new average)</b></td><td>52</td><td>18</td><td>44</td><td>615</td><td>597</td></tr>
<tr><td>RT 0.05</td><td>62</td><td>38</td><td>70</td><td>667</td><td>692</td></tr>
<tr><td>RT 0.2</td><td>33</td><td>5</td><td>19</td><td>437</td><td>404</td></tr>
<tr><td>Single feature</td><td>8</td><td>2</td><td>12</td><td>231</td><td>299</td></tr>
<tr><td>m/z 10 ppm / 0.0015 Da</td><td>52</td><td>18</td><td>44</td><td>615</td><td>596</td></tr>
<tr><td>Single feature, RT 0.05</td><td>13</td><td>3</td><td>14</td><td>262</td><td>324</td></tr>
<tr><td>Duplicate filter off</td><td>68</td><td>126</td><td>105</td><td>699</td><td>776</td></tr>
</table>

**Figure 12.1.** As Figure 6.1, for the default and each variant. Compare L-tryptophan (F666 and
F710 at the default, one row in both single-feature runs), p- and 3-coumaric acid (two rows at the
default, one at single feature RT 0.1), the rosmarinic acid shoulder at 6.90 min (its own row at
the default, gone at RT 0.2 and in both single-feature runs) and gibberellic acid at 6.99 min.
Click to enlarge.

<table>
<tr><th>Default (RT 0.1, new average)</th><th>Duplicate filter off</th></tr>
<tr><td width="50%"><a href="sweeps/sweep8_duplicates/results/sweep8_duplicates_default_eic_features.png"><img src="sweeps/sweep8_duplicates/results/sweep8_duplicates_default_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep8b_duplicates/results/sweep8b_duplicates_off_eic_features.png"><img src="sweeps/sweep8b_duplicates/results/sweep8b_duplicates_off_eic_features.png" width="100%"></a></td></tr>
<tr><th>RT 0.2</th><th>Single feature, RT 0.1</th></tr>
<tr><td width="50%"><a href="sweeps/sweep8_duplicates/results/sweep8_duplicates_rt0p2_eic_features.png"><img src="sweeps/sweep8_duplicates/results/sweep8_duplicates_rt0p2_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep8_duplicates/results/sweep8_duplicates_single_eic_features.png"><img src="sweeps/sweep8_duplicates/results/sweep8_duplicates_single_eic_features.png" width="100%"></a></td></tr>
<tr><th>Single feature, RT 0.05</th><th></th></tr>
<tr><td width="50%"><a href="sweeps/sweep8b_duplicates/results/sweep8b_duplicates_single_rt0p05_eic_features.png"><img src="sweeps/sweep8b_duplicates/results/sweep8b_duplicates_single_rt0p05_eic_features.png" width="100%"></a></td><td width="50%"></td></tr>
</table>

### Conclusions

* **The step is worth keeping.** Turned off, it leaves 299 more rows (7,963) and seven times as
  many duplicate pairs (18 → 126) and more than twice as many swapped peaks (44 → 105). The
  standards' recovery, annotation and grouping are the same with and without it, but their
  truth-list clusters have more duplicate features (24 → 37). Their remaining splits are drift
  splits the default cannot see.
* **RT 0.2 removes duplicates but merges real peaks, as predicted.** It removes 310 rows and most
  duplicate pairs (18 → 5), but the rosmarinic acid shoulder at 6.90 min and gibberellic acid's
  peak at 6.99 min lose their own rows (merged clusters 3 → 5), and 3 expected ions leave their
  main ion's compound group (23 → 20). In plant extracts, isomers 0.1–0.2 min apart are common.
* **Single feature fixes L-tryptophan but merges isomers.** Comparing injection by injection, it
  sees that the drifted injections of F710 sit on top of F666's peak and merges them: tryptophan
  is on one row (annotated peak picking 84% → 99%). At RT 0.1 the same logic merges 3-coumaric acid into p-coumaric acid's row: its
  main ion is missing in 87% of its injections (13% at the default) and one fewer standard is
  annotated.
* **Single feature at RT 0.05 keeps 3-coumaric acid but still merges real neighbours.**
  Tryptophan is on one row (99%), its [M−H+2Na]+ joins the main ion's compound group, and
  3-coumaric acid's main ion is as at the default (56%). But the
  rosmarinic acid shoulder, gibberellic acid at 6.99 min, dihydroxycoumarin's secondary peak at
  6.47 min and 3-coumaric acid's [M+H]+ lose their rows (merged clusters 3 → 7). Two expected ions
  leave their main ion's group (23 → 21). In a single injection, two peaks 0.1–0.2 min apart can
  come within 0.05 min when one of them drifts.
* **RT 0.05** (new average) leaves more duplicates (31 instead of 24 duplicate features), and
  **10 ppm changes nothing.**
* **Drift splits cannot be safely merged after export either.** In R, a drift split looks like two
  same-m/z rows that are never detected in the same injection. Only 15 of the 52 drift-split pairs
  at the default separate cleanly by run batch; L-tryptophan's two rows share 4 batches. In the
  plant data, two isomers in different species would look exactly like a drift split, and a rule
  that merges one would merge the other.

### What we chose

**All defaults** (on, RT 0.1 min, new average, 5 ppm / 0.001 Da). No mode or tolerance merges
L-tryptophan's drift split without also merging real peaks 0.1–0.2 min apart, and the step
removes about 300 duplicate rows from the rest of the table. L-tryptophan's split is left as it is
and flagged for the response curves: its two rows (F666 and F710 at the default) should be
combined for that standard, taking in each injection the detected value from whichever row has
it. The general fix for drift is upstream, in the alignment
([Sweep 5](#9-sweep-5-alignment-join-aligner)) or an RT correction, not in the duplicate filter
or after export. Template: `config/templates/after_sweep8.mzbatch` (the same as
`after_sweep6.mzbatch`).

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
d <- data.frame(dup_rt_tol = 0.1, dup_mode = "NEW AVERAGE", dup_mz_ppm = 5, dup_mz_abs = 0.001)
g <- d[rep(1, 5), ]
g$dup_rt_tol[2:3] <- c(0.05, 0.2); g$dup_mode[4] <- "SINGLE FEATURE"; g[5, c("dup_mz_ppm", "dup_mz_abs")] <- c(10, 0.0015)
make_sweep("config/templates/after_sweep6.mzbatch", "sweep8_duplicates", g,
           labels = c("default", "rt0p05", "rt0p2", "single", "mz10ppm"))'
python3 scripts/run_sweep.py sweeps/sweep8_duplicates --no-score
Rscript scripts/score_sweep.R sweeps/sweep8_duplicates
# the step off, and single feature at RT 0.05 (the on/off column last)
Rscript -e 'source("scripts/make_mzmine_sweep.R")
g <- data.frame(dup_rt_tol = c(0.1, 0.05), dup_mode = c("NEW AVERAGE", "SINGLE FEATURE"), dup_mz_ppm = 5, dup_mz_abs = 0.001,
                dup_step = c("off", "on"))
make_sweep("config/templates/after_sweep7.mzbatch", "sweep8b_duplicates", g, labels = c("off", "single_rt0p05"))'
python3 scripts/run_sweep.py sweeps/sweep8b_duplicates --no-score
Rscript scripts/score_sweep.R sweeps/sweep8b_duplicates
for s in sweep8_duplicates sweep8b_duplicates; do for d in mzmine_out/sweeps/$s/*/; do r=$(basename $d)
  Rscript scripts/classify_pairs.R $d${r}_full_feature_table.csv sweeps/$s/results/${r}_pairs.csv
  Rscript scripts/plot_eic_features.R --run_dir=$d; done; done
```

## 13. Sweep 9: which features belong together (correlation grouping, ion identity networking, compound grouping)

### What the steps do

One compound gives many features: its main ion, other adducts ([M+H]+, [M+Na]+, [M+NH₄]+, …),
dimers ([2M+Na]+), in-source fragments (water losses, −NH₃, −HCOOH, …) and 13C isotopes. To
quantify a compound, or to count compounds rather than features, these features have to be
linked. Three steps after gap filling do that, each building on the one before; a fourth, the
13C isotope filter, runs earlier (right after the resolver) and removes isotope features.

1. **Correlation grouping** (metaCorrelate): *which features rise and fall together?* Two rows
   are linked when, in each injection, their peaks have the same RT (within 0.056 min) and the
   same peak shape (Pearson r ≥ 0.85), and their heights correlate across injections (r ≥ 0.7). It
   uses no chemistry. A **correlation group** is every row connected by these links, directly or
   through other rows.
   [mzmine docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_ion_networking/metacorr/metacorr.html)
2. **Ion identity networking** (IIN): *what is each feature, chemically?* Inside correlation
   groups it tests whether two rows' m/z difference fits a pair of ions from an ion library (e.g.
   [M+H]+ and [M+Na]+: Δ 21.982). Matching rows get ion labels and a shared neutral mass: an **ion
   network**.
   [mzmine docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/id_ion_networking/iin/iin.html)
3. **Compound grouping** (beta): *which features are one compound?* It starts from the ion
   networks, adds every other correlated row to the network it has most links to, keeps leftover
   correlation clusters that are dense enough, and picks one representative row per **compound**.
   Each row belongs to exactly one compound. Our scores' "compound group" ([section 2](#2-how-every-sweep-is-scored))
   is this.
   [mzmine docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/group_compound_grouping/compound_grouping.html)
4. **13C isotope filter**: deletes features that look like heavier 13C copies of a stronger
   feature (+1.003 or +2.007 m/z at the same RT). With "never remove feature with MS2" on (the
   default) it keeps every isotope that has an MS/MS spectrum; on this instrument most rows have
   one, because the data-dependent acquisition also fragments isotope peaks.
   [mzmine docs](https://mzmine.github.io/mzmine_documentation/latest/module_docs/filter_isotope_filter/isotope_filter.html)

mzmine does not export a correlation group ID: the groups are rebuilt from the exported
correlation links ("Export feature networks to csv"). Compounds come from the second CSV export
(row selection: compounds).

### Parameters

| Step | Parameter | Our value | Starting batch | Swept? |
|---|---|---|---|---|
| Correlation grouping | **min. peak-shape correlation** | 0.85 | 0.85 | **yes** (0.8, 0.9) |
| | **min. height correlation** | 0.7 | 0.7 | **yes** (0.5, 0.9) |
| | **RT tolerance** | 0.056 min | 0.056 min | **yes** (0.03, 0.1) |
| IIN | **ion library** | **common 4: [M+H]+, [M+Na]+, [M+NH₄]+, [M+K]+** | main ions (+/−) | **yes** (+ comprehensive (+), detected 8, off) |
| 13C isotope filter | **never remove feature with MS2** | **off** | on | **yes** (+ filter off) |
| Compound grouping | minimum density | 0.4 | 0.4 | no (no effect in the earlier sweep) |

### How the grouping is scored

The truth list gives each standard's main ion and 63 other expected ions at the same RT; 44 of
them have a row in the table (m/z within 5 ppm, RT within 0.1 min). Each is a link that should
join its standard's main ion (`scripts/score_grouping.R` for correlation groups and IIN,
`scripts/score_compounds.R` for compounds; both read mzmine's exports only):

* **Expected ions in the main ion's group / compound / ion network** (of 44), and for IIN whether
  the ion label is correct.
* **Standards merged**: a standard's group holds another standard.
* **Rows in the standards' groups**, and how many of them are not explained by any m/z difference
  we test (other adducts, 13C isotopes, neutral losses).
* **Neutral mass correct** (compounds) and **main ions labelled correctly** (IIN), of 21.
* A missed correlation link is assigned to the first filter it fails, from the per-injection
  values: RT, co-detection (too few injections with both detected), height correlation, or else
  peak shape.

### What the default run shows and predictions

At the default (`after_sweep8.mzbatch`), correlation groups put 32 of the 44 expected ions with
their main ion and never merge two standards; of the 12 missed, 4 fail the peak-shape test, 3
co-detection, 3 height correlation and 2 the RT window. Compounds keep 24 of the 44 together.
IIN labels 2 links and 4 main ions correctly. The largest members of the standards' groups that
are not expected ions are in-source fragments the truth list does not include: L-tryptophan
188.070 (−NH₃), rosmarinic acid 163.039 (the caffeoyl ion), phenylalanine 120.081 (−HCOOH),
abscisic and gibberellic acid water losses, and 13C isotopes of piperine and 7-methoxycoumarin.

* **Looser correlation (shape 0.8, height 0.5, RT 0.1)** links more ions but chains unrelated
  rows into larger groups, and may merge standards; **tighter (0.9)** splits standards.
* **The IIN library** changes the labels, not the groups; a small library should label more
  correctly (the earlier sweep found "common 4" best).
* **"Never remove feature with MS2" off** removes isotope rows without losing a standard.

### Results

**Table 13.1.** One row per run, as Table 7.1 ("In the main ion's compound group" there counts
of 63).

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td><b>Default</b></td><td>7,664</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Isotope filter: never remove with MS2 off</td><td>7,417</td><td>24%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>24</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Isotope filter off</td><td>8,700</td><td>25%</td><td>1.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>4</td><td>20</td><td>9%</td></tr>
<tr><td>Shape correlation 0.8</td><td>7,664</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>22</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Shape correlation 0.9</td><td>7,664</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>21</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Height correlation 0.5</td><td>7,664</td><td>24%</td><td>1.2</td><td>18</td><td>20</td><td>19</td><td>20</td><td>21</td><td>14</td><td>12</td><td>15</td><td>16</td><td>31</td><td>17</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Height correlation 0.9</td><td>7,664</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>13</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Correlation RT 0.03</td><td>7,664</td><td>24%</td><td>1.2</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>Correlation RT 0.1</td><td>7,664</td><td>26%</td><td>17.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>21</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>IIN library common 4</td><td>7,664</td><td>24%</td><td>1.3</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>IIN library comprehensive (+)</td><td>7,664</td><td>24%</td><td>3.1</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>21</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>IIN library detected 8</td><td>7,664</td><td>25%</td><td>1.8</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>23</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td>IIN off</td><td>7,664</td><td>25%</td><td>1.9</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>21</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
</table>

**Table 13.2.** Grouping, per run.

<table>
<tr><th rowspan="2">Run</th><th rowspan="2">Features</th><th colspan="5">Correlation groups</th><th colspan="3">Compound groups</th><th colspan="2">Ion identity networking</th><th rowspan="2">Main ion annotated, peak picking</th><th rowspan="2">Run time (min)</th></tr>
<tr><th>Expected ions in the main ion&#39;s group (of 44)</th><th>Rows in the standards&#39; groups</th><th>Of which unexplained by m/z</th><th>Largest group</th><th>Standards merged</th><th>Expected ions in the main ion&#39;s compound (of 44)</th><th>Standards in one compound (of 21)</th><th>Neutral mass correct (of 21)</th><th>Expected ions in the main ion&#39;s ion network, correct label (of 44)</th><th>Main ions labelled correctly (of 21)</th></tr>
<tr><td><b>Default</b> (shape 0.85, height 0.7, RT 0.056; IIN main ions (+/−))</td><td>7,664</td><td>32</td><td>408</td><td>74%</td><td>68</td><td>0</td><td>24</td><td>9</td><td>3</td><td>2</td><td>4</td><td>78%</td><td>1.2</td></tr>
<tr><td>Isotope filter: never remove with MS2 off</td><td>7,417</td><td>32</td><td>353</td><td>78%</td><td>58</td><td>0</td><td>25</td><td>10</td><td>3</td><td>2</td><td>4</td><td>78%</td><td>1.1</td></tr>
<tr><td>Isotope filter off</td><td>8,700</td><td>33</td><td>493</td><td>71%</td><td>84</td><td>0</td><td>24</td><td>10</td><td>2</td><td>1</td><td>3</td><td>78%</td><td>1.1</td></tr>
<tr><td>Shape correlation 0.8</td><td>7,664</td><td>32</td><td>459</td><td>76%</td><td>77</td><td>2</td><td>23</td><td>8</td><td>4</td><td>3</td><td>5</td><td>78%</td><td>1.2</td></tr>
<tr><td>Shape correlation 0.9</td><td>7,664</td><td>29</td><td>331</td><td>70%</td><td>68</td><td>0</td><td>22</td><td>9</td><td>3</td><td>2</td><td>4</td><td>78%</td><td>1.2</td></tr>
<tr><td>Height correlation 0.5</td><td>7,664</td><td>38</td><td>544</td><td>78%</td><td>125</td><td>0</td><td>18</td><td>9</td><td>4</td><td>4</td><td>5</td><td>74%</td><td>1.2</td></tr>
<tr><td>Height correlation 0.9</td><td>7,664</td><td>17</td><td>167</td><td>60%</td><td>32</td><td>0</td><td>13</td><td>7</td><td>3</td><td>4</td><td>4</td><td>78%</td><td>1.2</td></tr>
<tr><td>Correlation RT 0.03 min</td><td>7,664</td><td>28</td><td>334</td><td>74%</td><td>51</td><td>0</td><td>24</td><td>9</td><td>2</td><td>2</td><td>3</td><td>78%</td><td>1.2</td></tr>
<tr><td>Correlation RT 0.1 min</td><td>7,664</td><td>33</td><td>438</td><td>75%</td><td>128</td><td>0</td><td>22</td><td>9</td><td>3</td><td>1</td><td>3</td><td>78%</td><td>17.3</td></tr>
<tr><td>IIN library common 4</td><td>7,664</td><td>32</td><td>408</td><td>74%</td><td>68</td><td>0</td><td>24</td><td>9</td><td>6</td><td>5</td><td>7</td><td>78%</td><td>1.3</td></tr>
<tr><td>IIN library comprehensive (+)</td><td>7,664</td><td>32</td><td>408</td><td>74%</td><td>68</td><td>0</td><td>22</td><td>9</td><td>4</td><td>4</td><td>5</td><td>78%</td><td>3.1</td></tr>
<tr><td>IIN library detected 8</td><td>7,664</td><td>32</td><td>408</td><td>74%</td><td>68</td><td>0</td><td>24</td><td>9</td><td>3</td><td>2</td><td>4</td><td>78%</td><td>1.8</td></tr>
<tr><td>IIN off</td><td>7,664</td><td>32</td><td>408</td><td>74%</td><td>68</td><td>0</td><td>22</td><td>9</td><td>0</td><td>0</td><td>0</td><td>78%</td><td>1.9</td></tr>
</table>

### Conclusions

* **The correlation defaults are the balance, as predicted.** Height correlation 0.5 links 6 more
  ions (38) but doubles the largest group (125 rows), puts 6 fewer ions in their main ion's
  compound, and lowers annotated peak picking of the main ion from 78% to 74%. Height 0.9 halves the links (17). Shape 0.8 merges two standards; shape
  0.9 and RT 0.03 lose links. RT 0.1 gains one link and takes 17 min instead of 1.2.
* **Correlation groups are more complete than compounds**: 32 of 44 expected ions with their
  main ion against 24 in the main ion's compound, at every setting. Compounds are tighter (at most
  33 rows) and each row belongs to exactly one. Downstream, the correlation links are the better
  basis for grouping.
* **The IIN library changes labels only, as predicted.** Every library gives the same correlation
  groups. Common 4 labels 5 links and 7 of 21 main ions correctly (2 and 4 with the starting
  library) and gives the right neutral mass for 6 compounds instead of 3; comprehensive (+) labels
  more main ions (11) but fewer correctly (5), puts 2 fewer ions in their compound and takes 3 min.
  Without IIN, compounds keep 2 fewer ions and have no neutral mass.
* **"Never remove feature with MS2" off removes 247 isotope rows (3%) and costs nothing**: every
  standard score is the same or better (one more ion in its compound). Turning the isotope filter
  off adds 1,036 rows.
* **IIN still links few pairs.** Even with the best library only 5 of the 32 correlated links end
  up in the same ion network; IIN apparently searches mzmine's internal correlation groups, which
  are not exported, and does not test most pairs.

### What we chose

**Correlation grouping at its defaults, IIN with the common 4 library, compound grouping at its
defaults, and the 13C isotope filter with "never remove feature with MS2" off** — the same choices
as before the V3 re-run. Template: `config/templates/after_sweep9.mzbatch`.

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
d <- data.frame(isotope_keep_ms2 = "true", corr_shape_min = 0.85, corr_height_min = 0.7, corr_rt_tol = 0.056,
                iin_library = "join", isotope_filter_step = "on", iin_step = "on")   # on/off columns last
lab <- c("default", "iso_ms2false", "iso_off", "shape0p8", "shape0p9", "height0p5", "height0p9",
         "corrrt0p03", "corrrt0p1", "iin_common4", "iin_comprehensive27", "iin_detected8", "iin_off")
g <- d[rep(1, 13), ]
g$isotope_keep_ms2[2] <- "false"; g$isotope_filter_step[3] <- "off"
g$corr_shape_min[4:5] <- c(0.8, 0.9); g$corr_height_min[6:7] <- c(0.5, 0.9); g$corr_rt_tol[8:9] <- c(0.03, 0.1)
g$iin_library[10:12] <- c("common4", "comprehensive27", "detected8"); g$iin_step[13] <- "off"
make_sweep("config/templates/after_sweep8.mzbatch", "sweep9_grouping", g, labels = lab)'
python3 scripts/run_sweep.py sweeps/sweep9_grouping --no-score
Rscript scripts/score_sweep.R sweeps/sweep9_grouping
Rscript scripts/score_grouping.R sweeps/sweep9_grouping
Rscript scripts/score_compounds.R sweeps/sweep9_grouping
```

## 14. Where the signal goes

How much of a run belongs to the standards, and what is the rest? Every row of the final normal
batch, run without blank subtraction so that the blanks are in the export (8,185 rows), is put in
the first group that applies; signal is the summed detected height over the 200 cocktail
injections (`scripts/blank_diag.R`; groups as in [section 10](#10-sweep-6-blank-subtraction)).

| Group | Rows | Share of signal | Of which before 11 min | Of which in the wash (11–15 min) |
|---|---|---|---|---|
| Standards: a truth-list cluster or a member of a standard's compound group | 283 | 18% | 18% | 0.5% |
| Detected in a blank | 1,098 | 41% | 5% | 36% |
| Not in a blank, in ≥ 5% of the injections of both cocktails | 1,184 | 30% | 2% | 28% |
| In ≥ 5% of the injections of one cocktail only | 1,749 | 10% | 9% | 0.6% |
| Rare (< 5% of the injections of either cocktail) | 3,871 | 1% | 0.6% | 0.8% |

* **Few features, most of the signal before the wash.** The standards hold 283 rows (3.5%) but
  18% of all signal, and about half of the signal that elutes before the wash (18 of 34%). Every
  standard elutes before 11.2 min (nerolidol, the last).
* **Two thirds of all signal is background in the column wash**, shared by both cocktails although
  they share no standard. 36% is in rows also seen in a blank and 28% in rows no blank contains;
  the blanks cover only the first 5 of 23 run batches ([section 10](#10-sweep-6-blank-subtraction)).
  Blank subtraction (fold change 5) removes 768 rows but little of this signal.
* **The rest before the wash (10%) is specific to one cocktail but in no standard's group**: real
  compounds in the cocktails (isomers, impurities or degradation products of the standards) and
  standard ions outside their main ion's group (L-tryptophan's drift-split rows).
* **Inside the standards' correlation groups**, 78% of the rows are not explained by any m/z
  difference we test, but they are small and found only in their standard's cocktail: in-source
  fragments and clusters the truth list does not include ([section 13](#13-sweep-9-which-features-belong-together-correlation-grouping-ion-identity-networking-compound-grouping)).

### Singletons

How many features are seen in only one or two injections, and would removing them cost
standards? Detections = injections where the row is detected (not gap-filled), in its stronger
cocktail (100 injections); signal over all injections (`scripts/singletons.R`, final normal
batch, 7,417 rows):

| Detected in (of 100) | Features | % of features | % of signal | In a correlation group | Standard ions (main ions) |
|---|---|---|---|---|---|
| 1 injection | 2,136 | 29% | 4.5% | 32% | 3 (0) |
| 2 | 903 | 12% | 2.2% | 32% | 0 (0) |
| 3–4 | 909 | 12% | 2.2% | 45% | 2 (0) |
| 5–9 | 978 | 13% | 3.5% | 54% | 2 (0) |
| 10–24 | 1,235 | 17% | 10.2% | 67% | 8 (0) |
| 25–49 | 882 | 12% | 23.8% | 80% | 17 (3) |
| 50–100 | 374 | 5% | 53.7% | 82% | 33 (18) |

* **29% of all features are seen in a single injection; they carry 4.5% of the signal.** Features
  seen in 1–2 injections are 41% of all features and 6.7% of the signal and include no main ion;
  the 3 standard ions among them are minor adducts at their detection limit (the sodium adducts
  of methionine and nerolidol, citric acid [2M+Na]+).
* **The most cautious filter, seen in 1–2 injections and without a correlation partner**, removes
  2,055 features (28%) for 4.3% of the signal and 3 minor standard ions.
* **No correlation partner alone is not a sign of noise**: 1,103 well-detected features (5 or more
  injections, 6.7% of the signal) have none, including one main ion.
* For the plant samples (4–5 replicates per species), the equivalent rule is "detected, not
  gap-filled, in at least 2 replicates of at least one species", applied after export where
  species are defined.

## 15. Final batch: how well it works

The two final batches against the batch we started from (`sweep0_default.mzbatch`: mzmine's
defaults, MS1 noise factor 100), all run on the same 205 files and scored the same way (sweep
`sweeps/sweep10_final`).

**What changed** ([section 3](#3-the-processing-steps)): spectral library RT check 0.2 min; MS1
noise factor 100 → 50 (normal projects); resolver search range 0.2 → 0.1 min and peak duration max
1.51 → 2.0 min; aligner m/z tolerance 5 → 10 ppm; blank subtraction fold change 2 → 5; 13C isotope
filter no longer keeps isotopes for their MS/MS; IIN library common 4; exports of the correlation
links and compounds added; molecular networking added in the normal batch. Everything else stayed
at the starting batch's values after testing.

**Table 15.1.** One row per batch, as Table 7.1.

<table>
<tr><th rowspan="2">Run</th><th colspan="3">Size</th><th colspan="2">Standards, all concentrations (of 21)</th><th colspan="3">Standards at C1 (of 21)</th><th colspan="3">Standards at C5 (of 21)</th><th colspan="3">Expected ions (of 63)</th><th colspan="3">Truth-list clusters (of 100)</th><th rowspan="2">Main ion found in the other cocktail</th></tr>
<tr><th>Features</th><th>Signal explained</th><th>Run time (min)</th><th>Annotated</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Annotated</th><th>Peak picking</th><th>With gap filling</th><th>Found, peak picking</th><th>Found, with gap filling</th><th>In the main ion&#39;s compound group</th><th>Duplicate features</th><th>Merged into a neighbour</th><th>No feature</th></tr>
<tr><td>Starting batch (mzmine defaults, noise 100)</td><td>4,128</td><td>25%</td><td>1.6</td><td>16</td><td>17</td><td>19</td><td>19</td><td>20</td><td>14</td><td>9</td><td>15</td><td>11</td><td>23</td><td>19</td><td>13</td><td>6</td><td>32</td><td>6%</td></tr>
<tr><td><b>Final, normal projects (noise 50)</b></td><td>7,417</td><td>25%</td><td>5.9</td><td>19</td><td>20</td><td>20</td><td>20</td><td>21</td><td>15</td><td>12</td><td>15</td><td>16</td><td>31</td><td>22</td><td>24</td><td>3</td><td>19</td><td>9%</td></tr>
<tr><td><b>Final, large projects (noise 100)</b></td><td>3,848</td><td>28%</td><td>1.3</td><td>17</td><td>17</td><td>20</td><td>18</td><td>20</td><td>15</td><td>9</td><td>15</td><td>12</td><td>23</td><td>13</td><td>17</td><td>7</td><td>33</td><td>6%</td></tr>
</table>

**Table 15.2.** Main-ion recovery by concentration, cumulative from left to right, as Table 6.2.

<table>
<tr><th rowspan="2">Run</th><th colspan="5">Annotated (peak picking)</th><th colspan="5">+ Annotated (gap filling)</th><th colspan="5">+ Detected, not annotated (peak picking)</th><th colspan="5">+ Detected, not annotated (gap filling)</th></tr>
<tr><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th><th>C1</th><th>C2</th><th>C3</th><th>C4</th><th>C5</th></tr>
<tr><td>Starting batch (mzmine defaults, noise 100)</td><td>81%</td><td>75%</td><td>67%</td><td>60%</td><td>44%</td><td>89%</td><td>87%</td><td>75%</td><td>70%</td><td>66%</td><td>93%</td><td>90%</td><td>80%</td><td>76%</td><td>71%</td><td>94%</td><td>92%</td><td>81%</td><td>76%</td><td>71%</td></tr>
<tr><td><b>Final, normal projects (noise 50)</b></td><td>89%</td><td>88%</td><td>79%</td><td>74%</td><td>60%</td><td>94%</td><td>93%</td><td>87%</td><td>82%</td><td>76%</td><td>99%</td><td>98%</td><td>89%</td><td>83%</td><td>76%</td><td>99%</td><td>98%</td><td>92%</td><td>84%</td><td>76%</td></tr>
<tr><td><b>Final, large projects (noise 100)</b></td><td>82%</td><td>74%</td><td>65%</td><td>58%</td><td>47%</td><td>93%</td><td>90%</td><td>79%</td><td>75%</td><td>70%</td><td>94%</td><td>92%</td><td>81%</td><td>76%</td><td>70%</td><td>94%</td><td>92%</td><td>81%</td><td>76%</td><td>71%</td></tr>
</table>

**Table 15.3.** Grouping and gap filling.

<table>
<tr><th rowspan="2">Batch</th><th colspan="4">Correlation groups</th><th colspan="2">Compounds</th><th colspan="2">Ion identity networking</th><th colspan="3">Gap-filled values on the standards' main ions</th><th rowspan="2">Rows mostly gap-filled</th></tr>
<tr><th>Expected ions with a row</th><th>In the main ion&#39;s group</th><th>Largest group</th><th>Standards merged</th><th>Expected ions in the main ion&#39;s compound</th><th>Neutral mass correct (of 21)</th><th>Links with correct label</th><th>Main ions labelled correctly (of 21)</th><th>Filled</th><th>Above background</th><th>At or below</th></tr>
<tr><td>Starting batch (noise 100)</td><td>35</td><td>27</td><td>39</td><td>0</td><td>20</td><td>4</td><td>5</td><td>4</td><td>274</td><td>235</td><td>39</td><td>860</td></tr>
<tr><td><b>Final, normal projects (noise 50)</b></td><td>44</td><td>32</td><td>58</td><td>0</td><td>23</td><td>6</td><td>5</td><td>7</td><td>186</td><td>158</td><td>28</td><td>1,549</td></tr>
<tr><td><b>Final, large projects (noise 100)</b></td><td>37</td><td>27</td><td>30</td><td>0</td><td>16</td><td>5</td><td>6</td><td>8</td><td>216</td><td>204</td><td>12</td><td>813</td></tr>
</table>

**Figure 15.1.** As Figure 6.1, for the starting batch and the final normal batch. Click to enlarge.

<table>
<tr><th>Starting batch</th><th>Final, normal projects</th></tr>
<tr><td width="50%"><a href="sweeps/sweep10_final/results/sweep10_final_start_eic_features.png"><img src="sweeps/sweep10_final/results/sweep10_final_start_eic_features.png" width="100%"></a></td><td width="50%"><a href="sweeps/sweep10_final/results/sweep10_final_normal_eic_features.png"><img src="sweeps/sweep10_final/results/sweep10_final_normal_eic_features.png" width="100%"></a></td></tr>
</table>

### How well it works

* **Detection and annotation.** The normal batch annotates 19 of 21 standards (16 at the start)
  and finds all 21 at C1. Annotated peak picking of the main ion rises at every concentration
  (C1 81% → 89%, C5 44% → 60%), and with gap filling the main ion has a value in 99% of the C1 and
  76% of the C5 injections (94% and 71% at the start). 16 expected ions are found by peak picking
  (11) and 31 with gap filling (23).
* **Peak shape and alignment.** Duplicate features on the truth list fall from 32 to 24 and merged
  clusters from 6 to 3 (resolver search range and peak duration, aligner m/z tolerance).
* **Gap filling** gives fewer filled values on the standards than at the start (186 vs 274),
  because peak picking finds more; 85% of them are above background.
* **Grouping.** Correlation groups put 32 of the 44 expected ions that have a row with their main
  ion and never merge two standards. IIN labels 7 main ions correctly (4 at the start).
* **The cost** is a larger table: 7,417 features against 4,128, and 1,549 rows mostly gap-filled.
  Most of the extra rows are small (section 14), and the background in the wash is the same at
  every setting. Molecular networking makes the run 5.9 min instead of 1.4.
* **The large-project batch** (noise factor 100, no networking) has fewer features than the
  starting batch (3,848) and keeps most of the gains in shape and gap filling (C1 94%, C5 71% with
  gap filling), but annotates 17 standards instead of 19, finds 9 instead of 12 at C5 by peak
  picking, and keeps only 13 expected ions in their main ion's compound group (22 in the normal
  batch). It runs in 1.3 min.

### After export (for the plant samples)

1. Check the run batches: the calibration offset of I19–I21 (−4 ppm, [section 9](#9-sweep-5-alignment-join-aligner)),
   the weak injection S2_C3_I21, and S1_C5_I28 / S2_C5_I28, which read at C1 levels
   ([section 11](#11-sweep-7-gap-filling)).
2. Remove features detected (not gap-filled) in fewer than 2 replicates of every species.
3. Remove the wash background: blanks from every batch, and a library of known contaminants
   (features seen late in the run in samples of every species), built up over time
   ([section 10](#10-sweep-6-blank-subtraction)).
4. Keep a gap-filled value only in species where the row is detected in at least one
   replicate, flag filled values at or below each row's background, and count presence and
   absence from detected values only ([section 11](#gap-filling-in-sample-comparisons)).
5. Group features into compounds with the exported correlation links. For the standards'
   response curves, combine L-tryptophan's two rows ([section 12](#12-sweep-8-duplicate-peak-filter))
   and cut the curves at the detection limit (gallic, citric and salicylic acid and emodin at C3).
   Drift splits in the plant data are not merged after export.

**Not swept** (no effect on the feature table): MS2 mass detection, MS1–MS2 pairing, isotopic
peaks finder, lipid annotation, molecular networking and the SIRIUS export.

How to reproduce:

```sh
Rscript -e 'source("scripts/make_mzmine_sweep.R")
m1 <- make_sweep("config/templates/sweep0_default.mzbatch", "sweep10_final", data.frame(ms1_noise_factor = 100), labels = "start")
m2 <- make_sweep("config/templates/final_normal.mzbatch", "sweep10_final", data.frame(ms1_noise_factor = 50), labels = "normal")
m3 <- make_sweep("config/templates/final_large.mzbatch", "sweep10_final", data.frame(ms1_noise_factor = 100), labels = "large")
m4 <- make_sweep("config/templates/final_normal.mzbatch", "sweep10_final", data.frame(blank_subtraction_step = "off"), labels = "normal_noblank")
# make_sweep writes one manifest per call: combine the four
write.csv(do.call(rbind, lapply(list(m1, m2, m3, m4), function(m) m[, c("label", "batch_file", "output_dir")])),
          "sweeps/sweep10_final/manifest.csv", row.names = FALSE)'
python3 scripts/run_sweep.py sweeps/sweep10_final --no-score
Rscript scripts/score_sweep.R sweeps/sweep10_final
Rscript scripts/score_grouping.R sweeps/sweep10_final
Rscript scripts/score_compounds.R sweeps/sweep10_final
Rscript scripts/blank_diag.R mzmine_out/sweeps/sweep10_final/sweep10_final_normal_noblank sweeps/sweep10_final/results
Rscript scripts/singletons.R mzmine_out/sweeps/sweep10_final/sweep10_final_normal/sweep10_final_normal
```

## 16. Which parameters mattered

Across the nine sweeps we made about 80 runs. Most settings changed little: the standards
were found, kept clean and grouped the same way across the whole range we tried. A few settings
change the outcome a lot, and those are the ones to revisit if the instrument, the
chromatography or the sample type changes. Table 16.1 ranks them by how much they moved the
scores in the range we tested. Numbers are the starting value of each sweep against the setting
named.

**Settings that matter most.** The **MS1 noise factor** is by far the strongest. It sets how many
features there are and how far down the dilution series the standards are picked. From 25 to 50
it halves the table (14,213 → 7,931 features) at a cost of 2 points of C5 recovery. From 50 to
100 it halves it again, and C5 recovery falls from 76% to 71%. Every other step works on what mass
detection lets through. The **RT check of the library search** is the setting that makes the
annotation trustworthy: without it, 287 matches on 170 rows name the right compound at the wrong
RT, and no cosine threshold removes them. **Gap filling on or off** decides whether the low end of
the response curves exists (C5 64% → 76%) and whether the correlation grouping has enough values
to work with (singletons 63% without it, 50% with it). The **Join aligner RT tolerance** is the
main control of Clean: at 0.2 min L-tryptophan and other drifting compounds split into many rows
(duplicate features 24 → 60), and at 0.75 min neighbouring peaks are merged (merged clusters
3 → 7). In grouping, the **height correlation** threshold decides how many of a standard's ions end
up with it (23 in the main ion's compound group at 0.7, 17 at 0.5, 13 at 0.9).

**Settings that matter for a few standards.** The resolver's **minimum search range** (0.2 → 0.1)
and **maximum peak duration** (1.51 → 2.0) were changed for specific peaks: the broad C1 peaks
of piperine, 7-methoxycoumarin and L-tryptophan, and the split between p- and 3-coumaric acid.
The aggregate scores barely move (merged clusters 4 → 3, two more expected ions in the main ion's
group), but the EICs show the difference for those standards ([section 8](#8-sweep-4-local-minimum-resolver)).
The **aligner m/z tolerance** (5 → 10 ppm) matters only for the injections with a calibration
offset (I19–I21). The **blank subtraction fold change** (2 → 5) removes about 250 more background
rows without touching the standards; only an extreme value (10⁵) removes standards. The **duplicate
filter mode and RT tolerance** cannot fix L-tryptophan's drift split without merging real
neighbours ([section 12](#12-sweep-8-duplicate-peak-filter)).

**Settings near a cliff.** Several defaults are fine where they are, but small changes in one
direction do damage. In the resolver, a chromatographic threshold of 0.8 merges peaks (merged
clusters 4 → 8, signal explained 23% → 16%). A top/edge ratio of 2 adds 2,283 features and lowers
annotated C5 recovery from 76% to 71%. A maximum peak duration of 1.0 cuts broad peaks (signal
explained 23% → 14%). In the chromatogram builder, 5 ppm or 6–8 minimum scans lose low-
concentration peaks and merge 3 more clusters. In correlation grouping, an RT tolerance of
0.1 min makes the batch take 17 min instead of 1.2.

**Settings that made no difference** in the range we tested: the chromatogram builder's
minimum height (10⁴–10⁵, because the noise factor already sets the floor) and m/z tolerance
above 10 ppm; the gap filling tolerances (RT, m/z, intensity); the m/z tolerance of the
duplicate filter; blank subtraction per sample against the maximum; and the cosine and matched-signal thresholds of the library search, which only matter for
unknown compounds that the standards cannot show. The **IIN library** changes only the ion labels
and neutral masses, not which rows are grouped.

**Table 16.1.** The effect of each parameter, in the range tested. The effect column gives the
largest change in the scores that moved.

| Step | Parameter | Range tested | Largest effect | How much it matters |
|---|---|---|---|---|
| Mass detection | MS1 noise factor | 5–1,600 | 47,613 → 259 features; C5 recovery 88% → 25% | **a lot** |
| Library search | RT check | on / off | 287 wrong matches without it | **a lot** |
| Gap filling | on / off | on / off | C5 recovery 76% → 64%; singletons 50% → 63% | **a lot** |
| Join aligner | RT tolerance | 0.2–1.0 min | duplicate features 24 → 60 (0.2); merged clusters 3 → 7 (0.75) | **a lot** |
| Correlation grouping | height correlation | 0.5–0.9 | expected ions in main group 23 → 13–17 | **a lot** |
| Resolver | chromatographic threshold | 0.8–0.95 | merged clusters 4 → 8; signal explained 23% → 16% (0.8) | near a cliff |
| Resolver | top/edge ratio | 2–3 | +2,283 features; annotated C5 76% → 71% (2) | near a cliff |
| Resolver | peak duration max | 1.0–3.0 min | signal explained 23% → 14% (1.0); broad C1 peaks fixed (2.0) | a few standards |
| Resolver | minimum search range | 0.05–0.3 min | merged clusters 4 → 3; coumaric acids kept apart (0.1) | a few standards |
| Chromatogram builder | m/z tolerance | 5–15 ppm | merged clusters 4 → 7 (5 ppm); none above 10 | near a cliff |
| Chromatogram builder | minimum consecutive scans | 2–8 | merged clusters 4 → 7 (6–8) | near a cliff |
| Chromatogram builder | minimum height | 10⁴–10⁵ | none | little |
| Join aligner | m/z tolerance | 3–20 ppm | duplicate features 24 → 34 (3 ppm); 3 more ions grouped (10 ppm) | some |
| Join aligner | MS/MS similarity | on / off | +1,716 features, 2.8 min | some (cost only) |
| Blank subtraction | fold change | 2–10⁵ | 8,462 → 7,424 features; standards lost only at 10⁵ | some (cost only) |
| Gap filling | RT, m/z, intensity tolerance, min scans | see section 11 | C5 recovery 76% → 73% (min scans 8) | little |
| Duplicate filter | mode, RT tolerance | 0.05–0.2 min, single feature | 3-coumaric acid or rosmarinic shoulder merged | some |
| Duplicate filter | on / off | on / off | +299 features | some (cost only) |
| 13C isotope filter | on / off; never remove with MS2 | on / off | +1,036 features (off); −247 (MS2 rule off) | some (cost only) |
| Correlation grouping | shape correlation | 0.8–0.9 | 1–2 fewer ions grouped; two standards merged (0.8) | some |
| Correlation grouping | RT tolerance | 0.03–0.1 min | 1–2 ions; 17 min run (0.1) | little (run time at 0.1) |
| Ion identity networking | ion library | 5 libraries, off | labels and neutral masses only | little for grouping |
| Library search | cosine, matched signals | 0–0.7, 1–4 | 2–4 ions at lower thresholds | little (here) |

**What this means for other data sets.** Re-check the noise factor first whenever the instrument,
the injection volume or the sample type changes, because it moves everything after it. Re-check
the aligner RT tolerance if the RT drift changes (a new column, a new gradient). The settings in
the "little" rows can be left at the values chosen here.

## 17. How to run a sweep

From the project root:

```r
# 1. make the batches (R), from the template the previous sweep saved
source("scripts/make_mzmine_sweep.R")
read_sweep_params("config/templates/after_sweep4.mzbatch")       # current values
make_sweep("config/templates/after_sweep4.mzbatch", "sweep5_alignment",
           data.frame(join_rt_tol = c(0.5, 0.2, 0.3, 0.75, 1.0)),
           labels = c("default", "rt0p2", "rt0p3", "rt0p75", "rt1p0"))
```

```bash
# 2. run mzmine on every batch, then score and plot (shell)
python3 scripts/run_sweep.py sweeps/sweep5_alignment --dry-run     # check the commands
python3 scripts/run_sweep.py sweeps/sweep5_alignment --no-score    # run (sequentially)
Rscript scripts/score_sweep.R sweeps/sweep5_alignment              # score_summary.csv + per-run CSVs
for d in mzmine_out/sweeps/sweep5_alignment/sweep5_alignment_*/; do
  Rscript scripts/plot_eic_features.R --run_dir=${d%/}; done        # EIC figure per run
Rscript scripts/sweep_tables_html.R sweeps/sweep5_alignment "default=Default" "rt0p2=RT 0.2"   # README tables
```

```r
# 3. after the decision, save the next template snapshot
fix_params("config/templates/after_sweep4.mzbatch", list(join_mz_tol_ppm = 10, join_mz_tol_abs = 0.0015),
           out = "config/templates/after_sweep5.mzbatch")
```

Sweepable parameters are listed in `SWEEP_TARGETS` in `scripts/make_mzmine_sweep.R`; several can
be combined in one grid. A step switched off ("off" in a toggle column such as `gapfill_step`)
is removed from the batch, so put toggle columns last. `make_sweep` writes one manifest per call;
to put batches from several templates in one sweep, combine the manifests (as in
[section 15](#15-final-batch-how-well-it-works)).

`run_sweep.py` runs the batches one after another. A run counts as finished when mzmine exits
cleanly and the annotation export exists; it then writes `<run>.done` and is skipped next time
(`--force` to redo). Each run's mzmine log is in `sweeps/<sweep>/logs/<run>.log`. Run times are
only comparable when runs go one after another on an idle machine.

**Where the scores are written.** Per sweep, in `sweeps/<sweep>/results/`: `score_summary.csv`
(one row per run) and per run `<run>_standards.csv`, `<run>_ions.csv`, `<run>_clusters.csv`,
`<run>_grouping.csv` (`score_sweep.R`), `<run>_eic_features.png`, and where used `<run>_pairs.csv`
(`classify_pairs.R`), `grouping_summary.csv` (`score_grouping.R`), `compound_summary.csv`
(`score_compounds.R`), `<run>_coverage.csv`, `<run>_fills.csv` and `<run>_gapfill.png`
(`gapfill_diag.R`).

**mzmine login.** Headless mzmine needs a user file (`-user <file>.mzuser`); without it the run
stops at the first step with "Requires user login". Log in once in the mzmine GUI, which saves
the file in `~/.mzmine/users/`; `run_sweep.py` finds it (`--user auto`). With several user files:
`--user ~/.mzmine/users/<name>.mzuser`. Close the mzmine GUI while a sweep runs.

## 18. Project layout

```
config/templates/                   sweep0_default.mzbatch (the starting batch), after_sweep1..9.mzbatch
                                    (snapshot after each sweep), final_normal.mzbatch, final_large.mzbatch
config/expected_features.csv        the truth list, curated by hand (source of truth for scoring)
config/expected_features_auto.csv   the automatic proposal it was curated from
config/standards_truth_table.csv    22 standards: cocktail, every adduct, theoretical m/z, main adduct
config/eic_groups/                  raw-EIC cache and apexes (truth list, EIC figures, RT drift; not scores)
config/iin_steps/                   IIN steps with different ion libraries (scripts/make_iin_step.py)
config/All_Semiquant_20261027.csv   sample metadata imported by the batch (cocktail, concentration, run date)
libraries/                          spectral library used for annotation (V3, cocktail RTs)
data/mzML/                          205 raw files: 100 S1 + 100 S2 + 5 blanks   (not in git)
scripts/make_mzmine_sweep.R         one batch per parameter value; save chosen values in a template
scripts/run_sweep.py                run all batches of a sweep in mzmine
scripts/score_sweep.R               the one scorer (section 2): recovery, false positives, duplicates,
                                    compound groups, explained signal, size
scripts/sweep_tables_html.R         the two standard README tables of a sweep (HTML, grouped headers)
scripts/plot_eic_features.R         per run: EICs per standard with mzmine's feature rows as boxes
scripts/classify_pairs.R            same-mass row pairs (separate, drift split, duplicate, swapped)
scripts/score_grouping.R            correlation groups and IIN against the truth list
scripts/score_compounds.R           compounds against the truth list
scripts/gapfill_diag.R              quality of gap-filled values (background, consistency, coverage)
scripts/gapfill_samples.R           gap filling over the whole table: absent-group test, post-export filters
scripts/blank_diag.R                where the signal comes from; rows in the blanks (run without blank subtraction)
scripts/singletons.R                features seen in few injections
scripts/chrom_builder_ppm.R         m/z spread, mass error, scans per peak, heights (section 7)
scripts/mz_drift.R                  m/z drift between injections, calibration offset per batch (section 9)
scripts/eic_groups.R                raw EICs -> centWave peaks -> secondary-peak groups per standard
scripts/build_expected_features.R   the automatic truth-list proposal
scripts/plot_expected_features.R    the truth list on the raw EICs (for validation)
sweeps/<sweep>/                     manifest.csv, batches/, results/, logs/
mzmine_out/sweeps/<sweep>/<run>/    mzmine exports per run   (not in git)
docs/                               figures per section (chrom_builder/, alignment/, blanks/, final/),
                                    noise_sweep/, appendix/, older material
```

## 19. Appendix: how the truth list was built

`scripts/eic_groups.R` (raw data, `config/eic_groups/`):

1. for each standard, the EIC at its main-ion m/z in every own-cocktail injection (m/z tolerance
   max of 15 ppm / 0.003 Da, as the chromatogram builder), expected RT ± 1 min;
2. peaks in each injection's EIC with xcms **centWave** (`peaksWithCentWave`; an established
   peak detector, independent of mzmine), peak width 4–20 s, height ≥ 5×10⁴ (the builder's
   minimum). centWave's S/N threshold is set low (3): on these EICs, which are zero between
   peaks, its S/N is not meaningful, so size is judged by height instead;
3. each injection's standard peak = the highest peak within 0.5 min of the expected RT; every
   other peak gets offset = its RT − the standard's RT in the same injection (drift cancels);
4. offsets grouped across injections (`mclust`); a tight group (MAD ≤ 0.1 min) in ≥ 10% of
   injections is a secondary peak: a different compound at the same m/z, in the same injections
   as the standard.

`scripts/build_expected_features.R` adds the ions (`[M+H]+`, from the neutral mass when the
truth table has none, and every library adduct: present when the raw EIC has an apex ≥ 5×10⁴
at that m/z within 0.1 min of the standard's apex in the same injection) and proposes `keep`
(adducts in ≥ 10% of injections; secondary peaks in ≥ 25% of injections and ≥ 0.5% of the
standard's height). It writes `config/expected_features_auto.csv`; that proposal was curated by
hand into `config/expected_features.csv` (front shoulders and peaks with no hump in the
drift-corrected average set to FALSE; rosmarinic acid 6.29, missed by centWave, added by hand).

## TODO: README clarity (review of 2026-11-06)

**Superseded by [the 2026-11-15 review](docs/readme_review_2026-11-15.md)** (three audiences: yourself, colleagues, students; trust audit of every step; proposed structure; repository clean-up). The list below is kept until that plan is done.

Reviewed from two perspectives: a reviewer checking whether the work can be understood, and a
student learning mzmine's steps and how to choose parameters. Full notes:
[docs/readme_review_2026-11-06.md](docs/readme_review_2026-11-06.md). Target structure for every
step: what the tool does → which parameters could matter → how the evidence is scored → what we
chose → how much the choice changes the output.

- [ ] Short summary at the top: goal, final batch, final-vs-baseline key table.
- [ ] Pipeline map: all batch steps in order, input → output, swept or not.
- [ ] Glossary (feature/row/peak, injection/sample, EIC, adduct, in-source fragment, main /
      expected ion, detected vs gap-filled, own / other cocktail, C1–C5, correlation edge / group,
      ion network, compound, background, singleton).
- [x] One scoring section ([section 2](#2-how-every-sweep-is-scored), 2026-11-15): four questions,
      every score with its definition and denominator, a glossary of table words, and which
      scores each sweep uses. Still to do: remove the duplicate definitions in sections 10, 12
      and 13 and link to section 2 instead.
- [ ] **Re-score sections 6–14 with the four questions (Found, Clean, Grouped, Cost)** (`scripts/ion_coverage.R` runs on any
      sweep whose mzmine outputs are still in `mzmine_out/`), so every
      sweep reports main-ion recovery, standards kept per concentration and expected ions found
      the same way. Then add a "Scores used here" list to each section.
- [x] Section 5 (mass detection) rewritten in the target structure, as the model for the other
      sections (2026-11-10).
- [ ] **Parameters were chosen in sequence, each on top of the earlier choices, and some later
      decisions were made at a noise factor of 25.** If the production noise factor changes
      (e.g. 100 on the compute pod), steps that depend on it (gap filling RT tolerance, Join RT
      tolerance, resolver, correlation grouping) are not re-optimised. Final clean-up: from the
      final parameter set, re-run each swept parameter **one at a time** (all others fixed) at
      the production noise factor, and confirm or update each choice.
- [ ] Harmonise denominators and units, and state them in every table caption.
- [ ] Restructure each step section: tool, parameters, evidence, choice, how much it matters.
- [ ] List all parameters per step, including untested ones (could matter? tested?).
- [ ] Sensitivity summary across steps (effect of each tested range on features, main-ion
      recovery, C5 detection, mixing).
- [ ] State the template in every table; mark what was re-checked on the final template.
- [ ] Move superseded decisions and runs to a history appendix.
- [ ] Key metrics in the text; full tables collapsed in `<details>`.
- [ ] Section 3: final settings vs defaults only, one status vocabulary.
- [ ] Justify the thresholds (50% recovery, ppm and RT windows, 2× background, < 1% of main ion).
- [ ] Truth-list limitations paragraph.
- [ ] Data caveats section (I28 injections, 2025-only blanks, carryover, same-mass compounds in
      the other cocktail, one instrument / positive mode).
- [ ] Reproducibility: mzmine version and user file up front, one command to regenerate all
      tables, run times flagged or dropped, commit the repository.
- [ ] Project layout with every script, plus a script → metric → output file map.
- [ ] Consistent terminology; label single-compound examples as illustrations; annotated
      "how to read an EIC plot" figure; reframe sections 13–14 as "what the final output looks
      like"; consider moving per-step detail to `docs/steps/`.
