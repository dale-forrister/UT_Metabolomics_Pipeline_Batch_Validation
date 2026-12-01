# CLAUDE.md

## What this project is

A parameter sweep that uses two standard cocktails (S1, S2; 22 standards, 21 scored; five
concentrations C1 highest to C5 lowest; 205 injections incl. 5 blanks) to choose mzmine
settings for our UPLC-MS data (Orbitrap, positive mode). Because we know what every injection
contains, the standards are a ground truth: each mzmine result is checked against what the raw
data actually contain. The settings are then used on much larger plant-extract data sets.

**The output is two validated mzmine batch files** that can be applied to samples run in the
lab: one for normal-sized projects (fewer than ~1,000 samples) with all processing steps, and
one for large projects that would hit memory limits, which drops the molecular networking steps
(too memory intensive) and uses a higher MS1 noise factor (100 instead of 50; chosen in Sweep 2, 2026-11-30). The final templates (V3 re-run, 2026-12-01) are
`config/templates/final_normal.mzbatch` (normal projects, with molecular networking) and
`config/templates/final_large.mzbatch` (large projects); `after_sweepN.mzbatch` is the snapshot
after each sweep.

**What we expect mzmine to do**, for each standard (README section 1), and the scoring question
that checks it (README section 2):

1. detect it in every injection where it is present → **Found**
2. give it one clean feature (one peak, one row) → **Clean**
3. link its other ions (adducts, multimers, fragments) to it → **Grouped**
4. do this without adding noise → **Cost**

Scores inform decisions; they don't make them. Nothing is optimised programmatically. Decision
rules: one batch step at a time, in batch order; keep mzmine's default unless there is decent
evidence for a change; judge by annotation (the goal is that mzmine's annotation can be used
with confidence to build each standard's response-factor curve), checked against a backup
annotation built from the ions in the feature table (m/z + RT match, `score_sweep.R`);
in general fewer features is better, judged by how much of the signal is explained (fraction of
signal in the standards' compound groups, fraction of each group explained by known adduct
relationships) and by the fraction of singletons; nothing tuned that only works for standards.

## Scoring rules (decided 2026-11-15)

* **One scoring method**, used the same way in every section and described the same way in the
  README and in `docs/appendix/glossary.md`. Glossary entries describe what the code actually
  calculates.
* **Scores assess mzmine's outputs only**: the feature table (`_full_feature_table.csv`) and the
  annotation table (`_annotations.csv`). Never use our own raw-EIC values (e.g.
  `ion_presence_by_injection.csv`) as a score or a denominator.
* **Annotation first, then backup**: a standard counts as found if a row mzmine annotated as it
  has a value; if not, the backup checks the feature table for a detected row at its m/z and
  expected RT ("found, missed by annotation"); otherwise it is missing.
* Scoring is being rebuilt step by step, starting with the noise section: decide how that step
  is scored, check the code uses that score, and make the README and glossary match.

## Who the README is for

1. **Dale (the owner)**: needs to trust that every needed sweep was run and the settings are right.
2. **Colleagues familiar with UPLC-MS**: should follow the goals, the steps and the conclusions
   without reading the code. Don't explain basic LC-MS to them.
3. **Students**: not the README. A separate, self-contained tutorial will be written later.

The README stays one long document with links between its sections; definitions and details go
in `docs/appendix/` (scores: `docs/appendix/glossary.md`, with fixed `<a id>` anchors). Each step
section opens with a short plain summary of the step's job and links to the mzmine docs pages for
the step and its parameters.

## How to write and edit

* **Dale's text is the base.** When Dale marks up text with `#` comments, change only what each
  comment asks, keep the sentences, tone and paragraph structure, and fix typos elsewhere. Never
  replace Dale's prose with new subsections, bullet lists or tables.
* **Write plain explanatory prose** for colleagues: concrete, specific to our data (name the
  compounds, the m/z, the minutes), not a marketing pitch, no filler, no stacks of bolded
  bullet fragments. Use a table only for numbers that are compared across runs.
* Table headers must be readable on their own (no codes like `ms1nf25`); state denominators
  ("of 21", "of 63").
* Every score name links to its glossary entry; check that every in-document link still
  resolves after an edit.
* Dale may have unsaved edits open in the editor: confirm what is on disk before rewriting a
  section, and say when the editor tab needs a revert to show the change.
* Work section by section, top to bottom, as Dale asks; don't rewrite sections that weren't asked
  for.

## Rules for the repository

* Never overwrite `config/expected_features.csv` (the hand-curated truth list).
  `scripts/build_expected_features.R` writes only `config/expected_features_auto.csv` and
  `config/eic_groups/ion_presence_by_injection.csv`.
* Commit or push only when asked. `mzmine_out/` (~83 GB) and `data/mzML/` stay local and out of
  git; first-pass and test runs go to an archive folder.
* Sweeps: build with `scripts/make_mzmine_sweep.R` from a template snapshot, run with
  `python3 scripts/run_sweep.py sweeps/<sweep>`, score with the scripts listed in the README
  (`score_sweep.R` for every sweep; diagnostics `gapfill_diag.R`, `blank_diag.R`,
  `classify_pairs.R`, `score_grouping.R`, `score_compounds.R`). Run times are only comparable when runs
  go one after another on an idle machine.
* mzmine 4.10.90, headless, needs a user file (`~/.mzmine/users/*.mzuser`); close the GUI while
  a sweep runs.
