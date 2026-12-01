# README review: clarity for a reviewer and for a student (2026-11-06)

The README was written sweep by sweep while decisions were being made, and it shows that. The
work is sound, but someone new to it would have trouble seeing what was measured and why each
setting was chosen. Notes from two readers, then the target structure. The TODO list is also at
the end of the README.

## 1. Reviewer: could what we did be understood and checked?

**What works**

* The approach is clear and defensible: a hand-reviewed truth list, one step at a time in batch
  order, defaults kept unless there is evidence, a template snapshot after each decision.
* Every sweep names its runs, template and table; raw outputs and scripts are in the repository.

**Problems**

1. **The scoring is explained in four places, in four vocabularies.**
   * Section 4 covers the core detection table.
   * Section 10 adds the gap-filling rows.
   * Section 12 adds the grouping rows (links, gates, unexplained members).
   * Section 13 adds signal shares and singletons.

   The score table has grown to about 45 rows. Several names are not self-explanatory ("Misplaced",
   "Merged", "Unexpected peaks / extra rows", "Rows mostly gap-filled", "background",
   "links / direct edge"). There is no single place that gives, for each metric:
   * the exact formula;
   * the denominator;
   * whether gap-filled values count;
   * the tolerances used;
   * the script and output file it comes from.
2. **Denominators and units change from table to table.**
   * Counts appear "of 52", "of 63" and "/21".
   * Percentages are of own-cocktail injections, of rows, or of signal.
   * Signal is sometimes area and sometimes height.
   * Some figures cover all RT and others only ≤ 11.5 min.

   Each table should say which it uses, and the choices should be harmonised where possible.
3. **Results come from different templates.**
   * Sweeps ran on r3, r4 (Join 0.75), r5, r7, r8 and r9.
   * A reader can't tell which numbers still hold for the final batch. For example, the
     duplicate-filter and gap-filling tables come from different Join tolerances.
   * Each table needs its template stated, and there should be a note on which conclusions were
     re-checked on the final template (section 14).
4. **Decisions were revisited, and the history is mixed into the explanation.**
   * Join RT went 0.5 → 0.75 → 0.5.
   * Blank fold change went 2 → 5.
   * The noise factor was revisited.
   * IIN: library and refinement tests.

   The README should give the final decision and its evidence first, and move superseded runs to
   a history appendix.
5. **Terms are used inconsistently.**
   * row / feature / peak;
   * group / network / compound;
   * noise / background;
   * adduct / expected ion / ion;
   * injection / sample / file.
6. **The truth list carries a lot of weight, but its limits are scattered.** The 50% recovery
   threshold, the "kept by hand" decisions, the xcms-based construction and the ions it can't
   contain (fragments not listed) are not discussed together, nor is how these limits bias the
   scores.
7. **Thresholds are used without being justified:** 50% recovery, 5 vs 15 ppm, 0.1 min windows,
   "as strong in both cocktails" = within 2×, "< 1% of main ion".
8. **Status labels are inconsistent.** Section 2 mixes "decided" and "recommended", and its
   template column points to the snapshot where each setting was decided, not to the final one.
9. **Run times aren't comparable** in several sweeps (the machine was busy). This is flagged in
   some places only.
10. **Data caveats are scattered:**
    * the suspect S1/S2_C5_I28 injections;
    * blanks only from 2025;
    * carryover between cocktails;
    * same-mass compounds in the other cocktail (gibberellic acid, 7-methoxycoumarin);
    * one instrument, positive mode only.
11. **Reproducibility details are partial:**
    * the mzmine version (4.10.90) and user-file requirement are mentioned, but not prominently;
    * there's no single command that regenerates every table;
    * the project layout lists only some of the scripts;
    * nothing is committed to git yet.
12. **Single-compound examples carry several arguments** (abscisic acid, L-tryptophan). They
    should be labelled as illustrations next to the aggregate numbers.

## 2. Student: can I learn the mzmine steps and how to choose parameters?

**What works**

* Each step section opens with "What the parameter does" and links to the mzmine docs.
* The EIC plots of default vs recommended settings are concrete.

**Problems**

1. **There's no map of the pipeline.** The README needs, near the top, all batch steps in order:
   * what each one takes in and produces (scans → mass lists → chromatograms → features → aligned
     rows → filled values → groups → exports);
   * which steps we swept and which we left alone.

   A student meets "mass lists", "rows" and "gap-filled" before learning what they are.
2. **Only the swept parameters are explained.** A student wants every parameter of a step,
   its default, whether it matters for this kind of data, and why. Untested parameters are
   invisible.
3. **Jargon goes unexplained:** EIC, adduct, in-source fragment, ESTIMATED (gap-filled), noise
   factor, top/edge ratio, chromatographic threshold, aligner weights, correlation edge, Pearson
   r, IIN, C1–C5, "own cocktail".
4. **The tables are too dense to learn from.** 15–45 metric rows × up to 12 runs. The student
   can't see which 3–4 numbers drove the decision.
5. **There's no big picture of which parameters matter most.**
   * Which knobs change the output a lot, and which hardly at all?
   * From our sweeps: noise factor ≫ resolver duration / search range > Join RT > gap filling >
     blank fold change, duplicate filter, correlation thresholds, IIN library.
   * A summary table of effect sizes (Δ features, Δ main-ion recovery, Δ C5 detection, Δ mixing
     over the tested range) would show this in one place.
6. **The decision rules sit in section 1**, but the step sections don't say which rule decided
   each case.
7. **The EIC plots are explained only in prose** (section 4). One annotated example figure would
   help.
8. **Sections 13 and 14 are analysis of the output, not parameter choice.** They are valuable,
   but they should be framed as "what the final output looks like" so they don't read as more
   sweeps.

## 3. Target structure

* **Top of README:** a one-paragraph summary plus the final-vs-baseline table; the pipeline map;
  a glossary; the decision rules.
* **One "Metrics" reference section:** every metric with its formula, denominator, data used,
  tolerances, script and output file. Step sections link to it rather than redefining metrics.
* **Each step section, with the same five parts:**
  1. **What the tool does** (plain language, one figure).
  2. **Parameters:** all of them, with default, whether they could matter, and whether we tested
     them.
  3. **Evidence:** the template used; 3–6 key metrics in the main text; the full score table
     collapsed (`<details>`).
  4. **What we chose**, and the decision rule that decided it.
  5. **How much it matters:** the change in key outputs over the tested range.
* **A sensitivity summary across steps**, as a table and possibly a figure.
* **"What the final output looks like"** (the current sections 13–14).
* **Data caveats; reproducibility** (mzmine version, how to regenerate everything); **history of
  superseded decisions; project layout with a script → metric → file map.**
* Possibly split the per-step material into `docs/steps/*.md`, keeping the README as overview,
  summary and links.

## 4. TODO

- [ ] Add a short summary at the top: the goal, the final batch and the final-vs-baseline key
      table.
- [ ] Add a pipeline map: all batch steps in order, input → output of each, swept or not.
- [ ] Add a glossary: feature/row/peak, injection/sample/file, EIC, adduct, in-source fragment,
      main ion, expected ion, detected vs gap-filled (ESTIMATED), own/other cocktail, C1–C5,
      correlation edge/group, ion network, compound, background, singleton.
- [ ] Write one Metrics reference section covering every score-table row (core, gap filling,
      grouping, compounds, signal budget, singletons). For each: formula, denominator,
      detected-only or incl. gap-filled, tolerances, script, output file, and what "good" means.
      Remove the duplicated definitions from sections 4, 10, 12 and 13.
- [ ] Harmonise denominators and units, and state them in every table caption (of 21 / 52 / 63;
      % of injections / rows / signal; area vs height; all RT vs ≤ 11.5 min).
- [ ] Restructure every step section into the five parts (tool, parameters, evidence, choice,
      how much it matters).
- [ ] List all parameters per step, including untested ones, with "could matter?" and "tested?".
- [ ] Add a sensitivity summary table (and figure) across steps: effect of each parameter's tested
      range on features, main-ion recovery, C5 detection and mixing.
- [ ] State the template in every table; mark which conclusions were re-checked on the final
      template.
- [ ] Move superseded decisions and runs to a history appendix (Join 0.75 path, blank fold
      change 2, IIN refinement, comprehensive library, first pass).
- [ ] Show 3–6 key metrics per sweep in the main text; collapse the full tables in `<details>`.
- [ ] Section 2: final settings vs defaults only, one status vocabulary, the final template
      everywhere.
- [ ] Justify the thresholds once (50% recovery, ppm windows, RT windows, 2× background, < 1% of
      main ion).
- [ ] Add a truth-list limitations paragraph: how it was built, what it can't contain, how that
      biases the scores.
- [ ] Add a data caveats section: I28 injections, 2025-only blanks, carryover, same-mass
      compounds in the other cocktail, one instrument / positive mode.
- [ ] Reproducibility: mzmine 4.10.90 and the user file up front; one command or script that
      regenerates all tables and plots; run times flagged as unreliable or dropped; commit the
      repository.
- [ ] Update the project layout with every script, plus a script → metric → output-file map.
- [ ] Use terms consistently throughout (one term per concept, as in the glossary).
- [ ] Label single-compound examples as illustrations next to the aggregate numbers.
- [ ] Annotate one EIC plot as a "how to read" figure.
- [ ] Reframe sections 13–14 as "what the final output looks like".
- [ ] Consider splitting the per-step detail into `docs/steps/` and keeping the README as the
      overview.
