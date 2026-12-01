# Review 2: getting the README and repository into final shape (2026-11-15)

Follows [the 2026-11-06 review](readme_review_2026-11-06.md). That review was written for two
readers, a reviewer and a student. This one is written for three:

1. **You.** You need to trust that every sweep we needed was run, and that the settings are right.
2. **Colleagues.** Without looking under the hood, they should follow the goals, the steps and
   the conclusions.
3. **Students.** They may know no mass spectrometry, and should come away understanding what
   each mzmine step does and how a parameter is chosen.

**Verdict.** The first review is still right, but only partly done. It doesn't cover your trust
question (section 1 below) or your students' starting point (section 3). Sections 4 and 5 of the
README now follow the target structure; sections 6–14 don't. The bigger problem is that the
README now gives **two different scorecards**. Section 5 uses the new row-level scores, while
sections 6–14 use the older peak-level ones. A colleague reading section 5 sees "21 of 21
standards found"; the same reader sees "20 / 21" in the final table in section 14. Re-scoring
everything with one scorer comes before any rewriting.

---

## 0. What the 2026-11-06 review asked for, and where it stands

| Item | Status |
|---|---|
| One scoring/metrics section | **Done** (section 4, Q1–Q6) — but sections 10, 12, 13 still define their own scores |
| Glossary | **Partly** (section 4.1 covers table words; no mass-spec glossary for students) |
| Five-part structure per step | **Section 5 only** |
| All parameters per step, tested or not | **Section 5 only** |
| Harmonised denominators | **Section 5 only** (e.g. "40/52" vs "40 of 63" still both appear) |
| Template stated in every table; re-checked on final template | Partly; no "re-checked" marks |
| Superseded decisions to a history appendix | **Open** (Join 0.75, blank fold change 2, first-noise sweep still inline) |
| Key metrics in text, full tables collapsed | Section 5 only; sections 6–11 still show 15-row tables per sweep |
| Summary at the top, pipeline map | **Open** |
| Thresholds justified, truth-list limitations, data caveats section | **Open** |
| Reproducibility (one command, commit) | **Open**; nothing is committed to git |
| Project layout with every script | Partly (updated 2026-11-10) |

---

## 1. For you: can you trust the settings?

### 1.1 What was and wasn't tested, step by step

The final batch has 26 steps. Coverage of each step that affects features:

| # | Step | Parameters swept (sweep) | Not swept | Final template re-check |
|---|---|---|---|---|
| 3 | Mass detection (MS1) | noise factor 5–1600 (`v2_r1`, `v2_r16`, `v2_r16b`) | detector type | ✔ (`v2_r16` runs on r9) |
| 4 | Mass detection (MS2) | — | noise factor 2.5 | — (annotation only) |
| 5 | Chromatogram builder | m/z tol, min scans, min height (`v2_r2a–c`) | — | ✘ (run on r1) |
| 6 | **Smoothing** | **never swept or mentioned in the README** | all | ✘ |
| 7 | Resolver | search range, top/edge, chrom. threshold, peak duration (`v2_r3a–e`) | min scans / min height (changed together with the builder), min relative height | ✘ (run on r2) |
| 8 | 13C isotope filter | on/off, never remove with MS2 (`v2_r5`, `v2_r5b`) | m/z and RT tolerance | ✘ (run on r4, Join 0.75) |
| 9 | Isotopic peaks finder | — | all (annotation only) | — |
| — | **RT correction** | **only in the first pass** (`r4_rtcorr`); off since | — | ✘ — and L-tryptophan's drift is the main alignment problem |
| 10 | Join aligner | RT tolerance, MS/MS similarity (`v2_r4`, `v2_r4b`) | m/z tolerance, m/z vs RT weights | ✘ (run on r3) |
| 11 | Blank subtraction | on/off, fold change, check abundance (`v2_r5`, `v2_r12`, `v2_r12b`) | min detections in blanks | ✔ (`v2_r12` on r7) |
| 12 | Gap filling | on/off, RT tol, min scans, intensity tol (`v2_r6a`, `v2_r7a`, `v2_r17` at noise 100) | m/z tolerance | partly |
| 13 | Duplicate filter | RT tol, mode (`v2_r6b`, `v2_r7b`) | m/z tolerance | ✘ (run on r6) |
| 14 | Correlation grouping | all checkboxes and thresholds (`v2_r10`, `v2_r10b`) | — | ✔ |
| 15 | IIN | library, refinement (`v2_r9`, `v2_r13`) | m/z tolerance | ✔ |
| 16 | Compound grouping | density, with/without IIN (`v2_r14`) | RT tolerance | ✔ |
| 17–26 | Annotation, exports | — | — | annotation not tuned (decision rule) |

**Gaps to close or state as limitations:**

1. **Smoothing.** The step runs in every batch but the README never mentions it. Either sweep it
   (on/off, window), or write one paragraph saying it was left at the default and why.
2. **RT correction.** It was tested only in the first pass, and dropped there. Every alignment
   problem since (L-tryptophan's drift split, Join 0.75 vs 0.5, gap filling slices) is a drift
   problem. At least state why it is off; better, re-test it once on the final template.
3. **Sequential choices** (already in the README TODO). Steps 5–13 were each chosen on top of
   earlier choices, at noise factor 25, and some on Join 0.75. A final **one-at-a-time re-check**
   from the final set, at each production noise factor (25 and 100), would confirm or update
   each choice. Cost: about 25 runs, about an hour of machine time.
4. **Sparteine.** The truth table lists 22 standards; 21 are scored. Sparteine is never
   mentioned. Say why it is excluded.

### 1.2 What the batch files are, and which to use

There are 16 files in `config/templates/` and no file that is *the* production batch.
`r9_iin_common4.mzbatch` is the final one; `r10_networking.mzbatch` is r9 plus molecular
networking (cosine, MS2Deepscore, DreaMS); there is no noise-100 file. Make two (or four)
clearly named files:

* `config/final/batch_nf25.mzbatch` and `config/final/batch_nf100.mzbatch` (r9 at each noise factor),
* with or without molecular networking (r10's three steps add ~3 min per 205 injections),
* input/output paths blanked or marked `CHANGE_ME`, plus a short "how to apply to new data" note.

### 1.3 Numbers that disagree across sections

* "Standards found": 20/21 (sections 6–14, peak-level) vs 21/21 (section 5, row-level).
* Links: "40/52" (sections 12–14) vs "40 of 63" (section 5).
* The final-batch table (section 14) mixes peak-level and row-level scores.
* Section 13 (signal budget) uses `v2_r12_blank_fc5`; its singletons part uses
  `v2_r14_compound_iin_common4_current`; section 14 uses `v2_final`. They are nearly the same
  batch, but a reader can't tell.
* The section 12 paragraph "MS1 noise factor, revisited" (`v2_r11`) repeats section 5 with older
  numbers.

**Fix:** re-score every v2 sweep with the same scripts (`ion_coverage.R` + the existing ones;
the mzmine outputs are all still in `mzmine_out/`, 83 GB), add the Q2 rows to `sweep_table.R`,
and regenerate every table. Use `v2_final` for every "final batch" number.

---

## 2. For colleagues: can they follow it without the details?

**Problems**

1. **It is 1,750 lines, and the conclusions are spread across it.** The answer to "what settings
   do I use and how good are they?" is in sections 2, 5 and 14, 1,500 lines apart.
2. **Every sweep shows a 15-row table** (sections 6–11) whose rows mostly don't change. The
   decision is in the bullets below the table; the table should support them, not lead.
3. **The history is told as it happened**: "we first chose 0.75 … went back", "fold change 2
   (previous)", "first sweep … confirmation sweep". Colleagues need the decision and the
   evidence; the history belongs in an appendix.
4. **Section 2 ("Recommended settings so far")** reads as unfinished: "so far", "decided" vs
   "recommended", and a template column pointing to intermediate snapshots.
5. **No "how to use this on my data" section.** How to take the batch, change paths and the
   metadata file, choose 25 vs 100, and what to do after export (the four post-export steps are
   at the end of section 14).
6. **Caveats are scattered**: I28 injections (section 10), 2025-only blanks (sections 9, 13),
   carryover (section 10), same-mass compounds in the other cocktail (section 10), one instrument
   and positive mode only (nowhere).

---

## 3. For students: can they learn from it?

**Problems**

1. **It assumes LC-MS.** A student who doesn't know what a scan, an m/z, a retention time, an
   EIC, an adduct or an isotope is will be lost from section 3. One page of background, with
   one figure (scan → EIC → peak → aligned feature table), would fix this.
2. **No pipeline map.** The 26 steps in order, what each takes in and gives out
   (scans → mass lists → chromatograms → peaks → aligned rows → filled values → groups →
   exports), and which we swept.
3. **The step sections explain swept parameters only** (except section 5).
4. **"How to choose a parameter" is never stated as a method.** The repository is a worked
   example of a method (truth list from raw data → one step at a time → score against the truth
   → keep the default unless there is evidence → template snapshot), but it is described only
   in section 1, briefly. Students would learn more from that method than from our numbers.
5. **Which parameters matter most is never summarised.** From the sweeps: noise factor ≫
   resolver search range ≈ peak duration > top/edge > Join RT tolerance > gap filling > blank
   fold change, duplicate filter, correlation thresholds, IIN library, builder settings (no
   effect). One table of effect sizes would teach this at a glance.
6. **Figures are all EIC grids of 21 panels.** Useful to us, dense for a first reader. One
   annotated single-standard EIC ("how to read this") would help, and is already a TODO.

---

## 4. Proposed structure

Keep the README as the entry point for all three readers, at about 300–400 lines. Move each step's
detail into its own page, all in the same five-part format as section 5.

```
README.md
  1. Summary: goal, the answer (settings + batch files), headline final-vs-default table
  2. How to use the batch on new data (25 vs 100, paths, after-export steps)
  3. Background for newcomers: LC-MS data in one figure; pipeline map (all 26 steps); glossary
  4. How we chose settings: the method (truth list, one step at a time, decision rules)
  5. How a run is scored: Q1–Q6 in short (full definitions in docs/scoring.md)
  6. Results by step: one table — step, what it does, tested, chosen, how much it matters, link
  7. The final batch: performance (re-scored) and what the output looks like (signal, singletons)
  8. Limitations and open questions (caveats, untested parameters, sequential choices, nf 100)
  9. Reproduce: run a sweep, regenerate every table, project layout
docs/
  scoring.md            Q1–Q6 in full (current README section 4)
  truth_list.md         current sections 3 + 17
  steps/01_mass_detection.md … 10_grouping.md   one per step, five-part format (from sections 5–12)
  output_signal.md      current section 13
  history.md            superseded runs and decisions (first pass, Join 0.75, fold change 2, comprehensive IIN, v2_r1 noise sweep)
```

If you'd rather keep a single file, the same order works as one README with the step sections in
the middle; the main point is the order: answer first, then background, method, evidence.

### 4.1 Section-by-section plan (current README, top to bottom)

| Current section | Where it goes | Changes |
|---|---|---|
| Title, contents | README | add a two-line summary under the title |
| 1. Goal | README 1 + 4 | fix "are are"; 21 scored standards (say why sparteine is out); move the decision rules to "How we chose settings" |
| 2. Recommended settings so far | README 1 | final settings vs defaults only; one status word; final batch files, not snapshots; noise 25 / 100 rule |
| 3. Truth list | docs/truth_list.md, short version in README 4 | add limitations: built from one instrument's raw EICs, 5×10⁴ height floor, ions not on the library list (in-source fragments) can't be scored |
| 4. Scoring | docs/scoring.md, short version in README 5 | remove "Status" paragraph once everything is re-scored; add the per-injection presence rule figure |
| 5. Mass detection | docs/steps/01 | already in format; drop the duplicate paragraph in section 12 |
| 6. Chromatogram builder | docs/steps/02 | re-score; five-part format; one key table (3–5 rows); full table in `<details>`; add smoothing here or as its own step |
| 7. Resolver | docs/steps/03 | same; it is the second most important step, worth a figure of a merged vs split peak |
| 8. Join aligner | docs/steps/04 | same; move the 0.75 story to history; add RT correction decision |
| 9. Blank subtraction | docs/steps/05 | same; fold change 2 → history |
| 10. Gap filling | docs/steps/06 | same; add the blank-vs-zero explanation and the outcome breakdown (detected / filled / blank / no row); move the coverage table into the Q2 format |
| 11. Duplicate filter | docs/steps/07 | same |
| 12. Grouping | docs/steps/08–10 or one page | links out of 63 everywhere; drop the noise paragraph; IIN refinement → history |
| 12. 13C isotope filter | docs/steps (after the resolver, where it runs) | it is in the grouping section only because of the sweep it came from |
| 13. Where the signal goes | docs/output_signal.md, summary in README 7 | one run (`v2_final`) for all numbers |
| 14. Final batch | README 7 | re-score; one scorer; add the nf 100 column next to nf 25 and the default |
| 15–16. Run a sweep, layout | README 9 | add "regenerate everything" command; script → score → output file map |
| 17. Truth list appendix | docs/truth_list.md | — |
| TODO | this file, then delete from README | — |

---

## 5. Repository cleanup

| What | Action |
|---|---|
| `hs_err_pid15507.log` (Java crash log) | delete |
| `*.bak` in `config/`, `config/templates/` | delete (already git-ignored) |
| `config/templates/test_*`, `user_compound_grouping_test*` | delete or move to `archive/` |
| `sweeps/test_*`, `sweeps/diag_no_blanksub` | delete or `archive/` |
| First-pass sweeps (`sweeps/r1_* … r5_*`), `config/base_template*`, `docs/first_pass.md` | `archive/first_pass/` |
| `config/templates/` (13 snapshots) | keep as the audit trail; add `config/final/` with the production files; a one-line description per snapshot in a `config/templates/README.md` |
| `scripts/` (28 files, flat) | group: `sweep/` (make, run), `score/` (score_*, ion_coverage, curve_readiness), `truth/` (eic_groups, build_expected_features, plots), `analysis/` (signal_budget, singletons, delta_mz_list, classify_pairs), `plot/`; archive `plot_eics.R`, `plot_rt_shift.R`, `add_theoretical_mz.py`, `noise_ceiling.R`, `coverage_table.R` |
| One script that re-scores every sweep and rebuilds every table and figure | add (`scripts/rebuild_all.sh`) |
| `mzmine_out/` (83 GB) | keep until re-scoring is done; then keep only the files the scorers read (feature table, network CSVs) or nothing, since every run can be regenerated from the batch files |
| `sweeps/*/results` (767 MB, mostly PNGs) | fine for git if wanted; or git-LFS / ignore PNGs of superseded sweeps |
| git | first commit once cleaned (nothing is committed yet) |

---

## 6. Suggested order of work

1. **Decide the open questions** (section 7 below).
2. **Re-score every v2 sweep with one scorer** and add Q2 rows to `sweep_table.R`.
   This is mechanical and runs unattended; it has to come first so the rewritten sections use
   final numbers.
3. **Make the production batch files** (`config/final/`).
4. **Optionally close the trust gaps** (smoothing, RT correction, one-at-a-time re-check at
   25 and 100). These can run while you edit text.
5. **Rewrite top to bottom**, section by section (section 4.1 table), each step page in the
   section 5 format.
6. **Clean the repository and commit.**

---

## 7. Decisions for you

1. **One file or README + docs pages?** (Recommendation: README + `docs/steps/`.)
2. **Close the trust gaps now, or list them as limitations?** Smoothing, RT correction, the
   one-at-a-time re-check. (Recommendation: run them; they are about 30–40 runs, unattended.)
3. **Production files:** with or without molecular networking by default?
4. **Archive or delete** the first pass and test runs?
5. **What to keep of `mzmine_out/`** (83 GB) once everything is re-scored?
6. **Students:** how much LC-MS background to write here vs link to (e.g. the mzmine
   documentation's own introduction)?
7. **mzmine's own optimizer** (section 8): run it once as a cross-check, and cite it in the
   README as the related tool?

---

## 8. Related tool: mzmine's Optimize wizard and agent connector

mzmine's docs (mzio distribution; [agent-assisted mzmine](https://mzmine.github.io/mzmine_documentation/latest/pro/agent-assisted-mzmine.html),
[Optimize wizard](https://mzmine.github.io/mzmine_documentation/latest/module_docs/wizard_optimizer/wizard_optimize.html))
describe two things:

* **Agent connector (MCP).** A chat agent drives a running mzmine GUI: import, metadata, propose
  and preview a wizard batch, run it after approval, browse feature tables. It needs an
  Academic, Pro or Pro-trial account in the mzio build. It is a way to operate mzmine, not a
  way to evaluate settings; it does not overlap with this repository's purpose.
* **Optimize wizard.** This does overlap. It searches the **wizard's** parameters (FWHM, min
  scans, RT tolerance, RT correction, min height, MS1 noise level, top/edge, chromatographic
  threshold) by running the wizard batch repeatedly on up to 10 files. Each candidate is scored
  with **label-free** metrics: isotope-ratio consistency, an IPO-style isotope score, an
  integration score, fill ratio, double-peak ratio, and optionally a count of benchmark
  features (m/z, RT) found within 0.01 m/z / 0.08 min.

| | Optimize wizard | This repository |
|---|---|---|
| What is scored | internal consistency (isotopes, peak shape, fill ratio) + optional count of known m/z–RT targets | a hand-checked truth list built from the raw data, per injection: recovery, merging, mixing, gap-filled accuracy, adduct grouping, by concentration |
| Steps covered | wizard detection and alignment parameters only; gap filling, grouping, IIN, annotation are skipped | every step, including blank subtraction, gap filling, duplicate filter, correlation grouping, IIN, compound grouping |
| Files used | ≤ 10 representative files | all 205 injections, 5 concentrations |
| Search | automatic (pattern search / MOEA/D), many parameters at once | one step at a time, by hand, with decision rules (keep defaults unless evidence) |
| Explains *why* | no: returns candidate settings | yes: each choice with its evidence |
| Noise guard | shape-rejection factor; docs warn feature-count metrics "can be raised by detecting noise" | wrong-cocktail detections, background, singletons, features per gain |

**What to take from it**

* **Use it as an independent cross-check**, not a replacement: run the Optimize wizard on ~10
  of our cocktail files with the standards' main ions as benchmark features, and see whether it
  lands near our settings (noise level, top/edge, RT tolerance). Agreement strengthens the
  conclusions; disagreement points to a parameter worth one more look. It also searches
  several parameters at once, which partly addresses the sequential-choice concern (1.1, item 3)
  for the detection steps.
* **Cite it in the README** (Limitations / related tools), so colleagues see why a
  truth-list-based sweep was still needed: the optimizer can't score gap filling, grouping or
  per-concentration recovery, and its metrics don't use known compounds beyond a count.
* **Its metric ideas could be added to our scores** where we have no truth: double-peak ratio
  and isotope-ratio consistency over *all* features (not just standards) would be useful Q6
  "is the table clean?" scores for the plant samples, where there is no truth list.
* Note that its batch is the **wizard's** batch, not ours; settings it returns would have to be
  copied into our template by hand.
